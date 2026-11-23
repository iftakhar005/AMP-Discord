"""The comparison harnesses are in scope of the pre-freeze sweep, not only the release.

The §32b sweeps cover producers: a producer that depends on something the driver
installs must refuse without it (`require_fixed_map`), and every config key it
reads must exist (`config_path_check`). The floor delta table showed the same
failure class one level up, in the code that RUNS producers to compare them, and
each instance would have produced a plausible wrong table rather than an error:

  1. the harness's own `require_fixed_map` guard fired before the harness had
     installed the map it was about to require;
  2. a fresh empty staging directory per producer broke producers that read
     another producer's output from their own OUT directory
     (`bare_antimicrobial_sensitivity` reads `typed_conflicts.json`);
  3. staging in the system temp directory broke producers that print their
     output path with `relative_to(REPO_ROOT)`.

A fourth hazard is process state. The driver runs every producer in its own
fresh subprocess; a harness that runs several in ONE process inherits whatever an
earlier producer left behind (`importlib.reload(typed_conflicts)` rebinds the
patched `target_axis`, `bounds.STRIP_ERROR_BARS` is module state, and so on).

All four are statically visible, so this check parses `src/` and fails on:

  * an in-process call to another producer's `main()` outside a declared set of
    sites, each with its reason. The harness pattern is to run producers in a
    fresh subprocess, as the driver does;
  * `tempfile.mkdtemp` / `TemporaryDirectory` with no `dir=`, which stages
    outside the repository;
  * a function that calls both `patch()` and `require_fixed_map(...)` with the
    guard first;
  * `importlib.reload` outside a module the driver runs in its own subprocess
    (reported as a hazard list, because the two present uses are driver steps).

    .venv\\Scripts\\python.exe -m src.validate.harness_check
"""

from __future__ import annotations

import ast
import json

from ..utils.atomic import atomic_open
from ..utils.config import REPO_ROOT, resolve_path
from ..utils.provenance import stamped

OUT = resolve_path("tables")
SRC = REPO_ROOT / "src"

# (file, name of the called module variable) -> why an in-process main() is acceptable.
IN_PROCESS_MAIN_ALLOWED = {
    ("src/validate/recompute_orgmap.py", "mod"):
        "run_one / run_plain execute inside a fresh subprocess started by run_step, "
        "one producer per process",
    ("src/validate/intra_record_lead.py", "intra_record"):
        "a driver step, so it already runs in its own subprocess with the map patched; "
        "it calls intra_record.main() in that same process, which the driver also does "
        "for intra_record on its own",
    ("src/validate/config_audit.py", "mod"):
        "the RUNTIME config sweep: it records config lookups, not figures, so state "
        "carried between the nine producers it runs cannot change a published number",
}
# temp staging outside the repo that is known to be harmless, with the reason
TEMP_STAGING_ALLOWED = {
    "src/validate/intra_record_lead.py":
        "intra_record.main() runs with stdout redirected into a TemporaryDirectory; "
        "intra_record prints a literal output path and never calls relative_to(REPO_ROOT) "
        "(verified), so the failure this check exists for cannot occur. Declared rather "
        "than edited, because it is a release producer",
}
# files whose importlib.reload is a driver step (fresh subprocess), so reload is
# contained to that producer
RELOAD_ALLOWED = {"src/validate/activity_term_misspellings.py",
                  "src/validate/bare_antimicrobial_sensitivity.py"}


def rel(p) -> str:
    return str(p.relative_to(REPO_ROOT)).replace("\\", "/")


def call_name(node):
    f = node.func
    if isinstance(f, ast.Attribute):
        base = f.value.id if isinstance(f.value, ast.Name) else None
        return base, f.attr
    if isinstance(f, ast.Name):
        return None, f.id
    return None, None


def main() -> None:
    findings = {"in_process_main": [], "staging_outside_repo": [], "guard_before_patch": [],
                "reload": []}
    for p in sorted(SRC.rglob("*.py")):
        text = p.read_text(encoding="utf-8")
        tree = ast.parse(text)
        path = rel(p)
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call):
                continue
            base, attr = call_name(node)
            if attr == "main" and base and base not in ("sys", "os"):
                # a call to <module>.main(); `main()` on its own is a module's own entry point
                findings["in_process_main"].append(
                    {"file": path, "line": node.lineno, "module_var": base,
                     "allowed": (path, base) in IN_PROCESS_MAIN_ALLOWED,
                     "reason": IN_PROCESS_MAIN_ALLOWED.get((path, base))})
            if attr in ("mkdtemp", "TemporaryDirectory") and base in ("tempfile", None):
                if not any(k.arg == "dir" for k in node.keywords):
                    findings["staging_outside_repo"].append(
                        {"file": path, "line": node.lineno, "allowed": path in TEMP_STAGING_ALLOWED,
                         "reason": TEMP_STAGING_ALLOWED.get(path)})
            if attr == "reload" and base == "importlib":
                findings["reload"].append({"file": path, "line": node.lineno,
                                           "contained_to_driver_step": path in RELOAD_ALLOWED})
        for fn in ast.walk(tree):
            if not isinstance(fn, ast.FunctionDef):
                continue
            lines = {"patch": [], "guard": []}
            for node in ast.walk(fn):
                if isinstance(node, ast.Call):
                    _, attr = call_name(node)
                    if attr == "patch":
                        lines["patch"].append(node.lineno)
                    elif attr == "require_fixed_map":
                        lines["guard"].append(node.lineno)
            if lines["patch"] and lines["guard"] and min(lines["guard"]) < min(lines["patch"]):
                findings["guard_before_patch"].append(
                    {"file": path, "function": fn.name, "patch_line": min(lines["patch"]),
                     "guard_line": min(lines["guard"])})

    bad = {
        "in_process_main_not_declared": [f for f in findings["in_process_main"] if not f["allowed"]],
        "staging_outside_repo": [f for f in findings["staging_outside_repo"] if not f["allowed"]],
        "guard_before_patch": findings["guard_before_patch"],
        "reload_not_contained": [f for f in findings["reload"] if not f["contained_to_driver_step"]],
    }
    failing = {k: v for k, v in bad.items() if v}
    summary = {
        "scope": "the code that runs producers to compare them, not only the producers",
        "hazards_checked": ["in-process producer main() outside a declared site",
                            "staging directory outside the repository",
                            "require_fixed_map ordered before the patch() it depends on",
                            "importlib.reload outside a driver step"],
        "findings": findings, "failing": failing, "passes": not failing,
    }
    with atomic_open(OUT / "harness_check.json") as fh:
        json.dump(stamped(summary), fh, indent=2, ensure_ascii=False)
    print(f"in-process producer main() sites: {len(findings['in_process_main'])} "
          f"({len(bad['in_process_main_not_declared'])} undeclared)")
    for f in findings["in_process_main"]:
        print(f"   {'ok ' if f['allowed'] else 'BAD'} {f['file']}:{f['line']}  {f['module_var']}.main()")
    print(f"staging outside repo: {len(findings['staging_outside_repo'])}")
    print(f"guard before patch:   {len(findings['guard_before_patch'])}")
    print(f"importlib.reload:     {len(findings['reload'])} "
          f"({len(bad['reload_not_contained'])} not contained)")
    print("-> harness_check.json")
    assert not failing, {k: [f"{x['file']}:{x.get('line', '')}" for x in v] for k, v in failing.items()}


if __name__ == "__main__":
    main()
