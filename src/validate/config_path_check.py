"""Every config key path in the source, checked against config.yaml statically.

The floor bug (§31) was a rule stated in `config.yaml` and read from a path that
does not exist there: `axes.py` reads
`thresholds.negative_assertion_min_concentration`, while the key is defined under
`dramp_activity_terms`. The lookup was a `.get()`, so it returned `{}` and the
clause silently never ran.

`config_audit.py` already sweeps for this, but at **runtime**: it wraps
`load_config()` and records lookups that fail while the modules are imported and
nine producers run end to end. That criterion sees only the code paths those
nine runs exercise. A lookup inside a branch that did not run, or in any of the
other ~50 modules, is invisible to it.

This check is static and therefore complete over the source: it never runs a
producer. For every module it resolves the config key paths reachable through

  * `load_config()["a"]["b"]` and `load_config().get("a")` chains;
  * aliases of those chains, module-level or function-local
    (`_THRESHOLDS = load_config()["thresholds"]`, then `_THRESHOLDS.get("x")` ->
    `thresholds.x`), which is the exact shape the floor bug took;
  * `source_config("dbamp")` -> `sources.dbamp`;

and reports each path as present or missing in `config.yaml`, with whether a miss
would be silent (a `.get`, returning a default) or loud (a subscript, raising
KeyError). A silent miss is the dangerous kind and the check fails on any.

Paths it cannot resolve statically are counted and listed rather than ignored,
so the check never claims more coverage than it has.

    .venv\\Scripts\\python.exe -m src.validate.config_path_check
"""

from __future__ import annotations

import ast
import json
import pathlib

import yaml

from ..utils.atomic import atomic_open
from ..utils.config import CONFIG_PATH, REPO_ROOT, resolve_path
from ..utils.provenance import stamped

OUT = resolve_path("tables")
SRC = REPO_ROOT / "src"


def flatten(node, prefix=()) -> set:
    out = {prefix} if prefix else set()
    if isinstance(node, dict):
        for k, v in node.items():
            out |= flatten(v, prefix + (str(k),))
    return out


def chain(node):
    """Unwind a Subscript/.get chain. -> (root node, [keys]) or None for a dynamic key."""
    keys = []
    cur = node
    while True:
        if isinstance(cur, ast.Subscript):
            s = cur.slice
            if isinstance(s, ast.Constant) and isinstance(s.value, str):
                keys.append(s.value)
                cur = cur.value
                continue
            return cur.value, None            # dynamic subscript: cfg[name]
        if (isinstance(cur, ast.Call) and isinstance(cur.func, ast.Attribute)
                and cur.func.attr == "get" and cur.args):
            a = cur.args[0]
            if isinstance(a, ast.Constant) and isinstance(a.value, str):
                keys.append(a.value)
                cur = cur.func.value
                continue
            return cur.func.value, None
        return cur, list(reversed(keys))


def is_load_config(node) -> bool:
    return (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
            and node.func.id == "load_config")


def is_source_config(node):
    if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
            and node.func.id == "source_config" and node.args
            and isinstance(node.args[0], ast.Constant)):
        return ("sources", str(node.args[0].value))
    return None


def silent(node) -> bool:
    """Would a miss here be silent? True for a `.get` anywhere in the chain."""
    cur = node
    while True:
        if isinstance(cur, ast.Subscript):
            cur = cur.value
        elif (isinstance(cur, ast.Call) and isinstance(cur.func, ast.Attribute)
              and cur.func.attr == "get"):
            return True
        else:
            return False


def module_aliases(tree) -> dict:
    """Names bound to a config sub-tree -> their path prefix.

    Both module-level and function-local bindings, because `cfg = load_config()`
    inside a function is just as able to hide a wrong path as a module-level
    `_THRESHOLDS`. Names are collected per module rather than per scope, so a
    name reused for something unrelated could in principle attribute a path to
    the wrong place; the paths are listed in the artefact with their sites, so
    that is visible rather than silent.
    """
    out = {}
    for n in ast.walk(tree):
        if not isinstance(n, ast.Assign) or len(n.targets) != 1:
            continue
        t = n.targets[0]
        if not isinstance(t, ast.Name):
            continue
        root, keys = chain(n.value)
        if keys is None:
            continue
        if is_load_config(root):
            out[t.id] = tuple(keys)
        elif (sc := is_source_config(root)) is not None:
            out[t.id] = sc + tuple(keys)
    return out


def main() -> None:
    cfg = yaml.safe_load(CONFIG_PATH.read_text(encoding="utf-8"))
    known = flatten(cfg)
    found, unresolved = {}, []
    for p in sorted(SRC.rglob("*.py")):
        text = p.read_text(encoding="utf-8")
        if "load_config" not in text and "source_config" not in text:
            continue
        tree = ast.parse(text)
        alias = module_aliases(tree)
        for node in ast.walk(tree):
            if not isinstance(node, (ast.Subscript, ast.Call)):
                continue
            if isinstance(node, ast.Call) and not (
                    isinstance(node.func, ast.Attribute) and node.func.attr == "get"):
                continue
            root, keys = chain(node)
            if keys is None:
                continue
            if is_load_config(root):
                path = tuple(keys)
            elif (sc := is_source_config(root)) is not None:
                path = sc + tuple(keys)
            elif isinstance(root, ast.Name) and root.id in alias:
                path = alias[root.id] + tuple(keys)
            else:
                continue
            if not path:
                continue
            rel = str(p.relative_to(REPO_ROOT)).replace("\\", "/")
            rec = found.setdefault(".".join(path), {"present": path in known,
                                                    "silent_on_miss": False, "sites": []})
            rec["sites"].append(f"{rel}:{node.lineno}")
            rec["silent_on_miss"] = rec["silent_on_miss"] or silent(node)
        # dynamic lookups: counted, not ignored
        for node in ast.walk(tree):
            if isinstance(node, (ast.Subscript, ast.Call)):
                root, keys = chain(node)
                if keys is None and (is_load_config(root) or (
                        isinstance(root, ast.Name) and root.id in alias)):
                    unresolved.append(f"{str(p.relative_to(REPO_ROOT))}:{node.lineno}")

    # Reverse direction: keys config.yaml defines that no statically resolvable
    # path reads. The mirror image of the floor bug — config asserting behaviour
    # the code never implements. Static resolution covers only part of the
    # lookups, so this over-reports on its own; the high-confidence orphans are
    # those the RUNTIME sweep (config_audit.json) also never saw read.
    read_prefixes = set()
    for k in found:
        parts = tuple(k.split("."))
        for i in range(1, len(parts) + 1):
            read_prefixes.add(parts[:i])
    leaves = {p for p in known if not any(q[:len(p)] == p and len(q) > len(p) for q in known)}
    orphan_static = sorted(".".join(p) for p in leaves
                           if not any(q[:len(p)] == p for q in read_prefixes))
    runtime_unread = []
    ca = OUT / "config_audit.json"
    if ca.exists():
        import json as _json
        runtime_unread = [e["path"] for e in
                          _json.loads(ca.read_text(encoding="utf-8")).get("unread_leaves", [])]
    orphan_both = sorted(set(orphan_static) & set(runtime_unread))

    missing = {k: v for k, v in found.items() if not v["present"]}
    silent_missing = {k: v for k, v in missing.items() if v["silent_on_miss"]}
    loud_missing = {k: v for k, v in missing.items() if not v["silent_on_miss"]}
    summary = {
        "criterion": "static: every statically resolvable config key path in src/, "
                     "checked against config.yaml, whether or not the code runs",
        "what_this_adds_over_config_audit": (
            "config_audit.py is a RUNTIME sweep: it wraps load_config() and records "
            "lookups that fail while the modules import and nine producers run, so it "
            "only sees the paths those runs exercise. This pass needs no run, so it "
            "covers every module and every branch, including the ~50 producers the "
            "runtime sweep never invokes. It also resolves module-level aliases "
            "(_THRESHOLDS = load_config()['thresholds'] then _THRESHOLDS.get('x')), "
            "which is the shape the floor bug took."),
        "config_paths_in_source": len(found),
        "missing_from_config": len(missing),
        "missing_silently": sorted(silent_missing),
        "missing_loudly": sorted(loud_missing),
        "dynamic_lookups_not_resolved_statically": sorted(set(unresolved)),
        "orphan_keys": {
            "note": "keys config.yaml defines that nothing reads. Static resolution is "
                    "partial, so orphan_static over-reports; orphan_static_and_runtime_unread "
                    "is the intersection with config_audit.json's runtime sweep and is the "
                    "list to act on: each is dead config to delete, or a rule we believe we "
                    "apply and do not.",
            "config_leaf_keys": len(leaves),
            "orphan_static": orphan_static,
            "runtime_unread_leaves": len(runtime_unread),
            "orphan_static_and_runtime_unread": orphan_both,
        },
        "paths": {k: v for k, v in sorted(found.items())},
    }
    with atomic_open(OUT / "config_path_check.json") as fh:
        json.dump(stamped(summary), fh, indent=2, ensure_ascii=False)
    print(f"{len(found)} config paths in source; {len(missing)} missing "
          f"({len(silent_missing)} silently, {len(loud_missing)} loudly); "
          f"{len(set(unresolved))} dynamic lookups unresolved")
    for k, v in sorted(missing.items()):
        kind = "SILENT" if v["silent_on_miss"] else "loud"
        print(f"  [{kind}] {k}  <- {', '.join(v['sites'][:3])}")
    print("-> config_path_check.json")
    assert not silent_missing, f"config paths that would silently default: {sorted(silent_missing)}"


if __name__ == "__main__":
    main()
