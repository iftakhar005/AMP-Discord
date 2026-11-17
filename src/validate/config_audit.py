"""Does every rule config.yaml states actually reach the code?

A new bug class: the 4-unit floor was defined under dramp_activity_terms but
read from thresholds, and `.get(...) or {}` turned the miss into an empty
table, so a documented rule never ran. This audit runs the pipeline's entry
points with load_config() returning a tracking wrapper, then reports:

  missing_reads  every lookup of a key that does not exist (a .get() that fell
                 back to its default, an `in` test that failed, or a KeyError)
  unread_leaves  every value config.yaml defines that no exercised code read.
                 Each is also searched for in the source, so a value read only
                 by a non-exercised script (acquisition, sheet drawing) is
                 distinguished from one read by nothing at all

Iterating a mapping (items(), values(), keys(), for k in d) counts as reading
everything under it, which errs towards "read".

Run in a fresh process (the patch must precede every other import):

    .venv\\Scripts\\python.exe -m src.validate.config_audit
"""

from __future__ import annotations

import importlib
import json
import pkgutil
import re
import sys
from pathlib import Path

import src.utils.config as config_module

REPO = config_module.REPO_ROOT
_ORIGINAL = config_module.load_config
READ: set = set()
BULK: set = set()
MISSING: dict = {}


def _site():
    """file:line of the first frame outside this module and the wrapper."""
    f = sys._getframe(2)
    while f and Path(f.f_code.co_filename).name in ("config_audit.py", "config.py"):
        f = f.f_back
    if not f:
        return "?"
    return f"{Path(f.f_code.co_filename).relative_to(REPO).as_posix()}:{f.f_lineno}"


class Tracked(dict):
    def __init__(self, data, path=()):
        super().__init__(data)
        self._path = path

    def _wrap(self, k, v):
        p = self._path + (str(k),)
        if isinstance(v, dict) and not isinstance(v, Tracked):
            return Tracked(v, p)
        return v

    def __getitem__(self, k):
        p = self._path + (str(k),)
        if not dict.__contains__(self, k):
            MISSING.setdefault(".".join(p), set()).add(f"KeyError at {_site()}")
            raise KeyError(k)
        READ.add(p)
        return self._wrap(k, dict.__getitem__(self, k))

    def get(self, k, default=None):
        p = self._path + (str(k),)
        if not dict.__contains__(self, k):
            MISSING.setdefault(".".join(p), set()).add(f"get() default {default!r} at {_site()}")
            return default
        READ.add(p)
        return self._wrap(k, dict.__getitem__(self, k))

    def __contains__(self, k):
        if not dict.__contains__(self, k):
            MISSING.setdefault(".".join(self._path + (str(k),)), set()).add(f"`in` test false at {_site()}")
            return False
        READ.add(self._path + (str(k),))
        return True

    def _bulk(self):
        BULK.add(self._path)

    def items(self):
        self._bulk()
        return [(k, self._wrap(k, v)) for k, v in dict.items(self)]

    def values(self):
        self._bulk()
        return [self._wrap(k, v) for k, v in dict.items(self)]

    def keys(self):
        self._bulk()
        return dict.keys(self)

    def __iter__(self):
        self._bulk()
        return dict.__iter__(self)


def tracked_load_config(path=None):
    return Tracked(_ORIGINAL(path))


def leaves(d, path=()):
    if isinstance(d, dict) and d:
        for k, v in d.items():
            yield from leaves(v, path + (str(k),))
    else:
        yield path


def main() -> None:
    config_module.load_config = tracked_load_config
    # Import everything (import-time reads), then exercise the entry points.
    import src
    for m in pkgutil.walk_packages(src.__path__, "src."):
        if m.name == "src.validate.config_audit":
            continue
        try:
            importlib.import_module(m.name)
        except Exception as e:  # noqa: BLE001 - recorded, not hidden
            MISSING.setdefault("(import failed)", set()).add(f"{m.name}: {type(e).__name__}: {e}")
    scratch = REPO / "outputs" / "tables" / ".config_audit_scratch"
    scratch.mkdir(parents=True, exist_ok=True)
    exercised = []
    for name in ("src.conflict.typed_conflicts", "src.conflict.dbamp_self_contradiction",
                 "src.validate.intra_record", "src.validate.coverage_table",
                 "src.validate.headline_split", "src.validate.activity_term_misspellings",
                 "src.validate.bare_antimicrobial_sensitivity", "src.validate.hemolysis_vs_qmap",
                 "src.validate.silent_resolution"):
        mod = importlib.import_module(name)
        mod.OUT = scratch
        try:
            import contextlib
            import io
            with contextlib.redirect_stdout(io.StringIO()):
                mod.main()
            exercised.append(name)
        except Exception as e:  # noqa: BLE001
            MISSING.setdefault("(run failed)", set()).add(f"{name}: {type(e).__name__}: {e}")

    cfg = _ORIGINAL()
    src_text = {p: p.read_text(encoding="utf-8", errors="replace")
                for p in (REPO / "src").rglob("*.py") if "config_audit" not in p.name}
    unread = []
    for leaf in leaves(cfg):
        if not leaf:
            continue
        read = (leaf in READ or any(leaf[:i] in BULK for i in range(len(leaf)))
                or any(leaf[:i] in READ and not isinstance(_get(cfg, leaf[:i]), dict)
                       for i in range(1, len(leaf))))
        if read:
            continue
        key = leaf[-1]
        hits = sorted({p.relative_to(REPO).as_posix() for p, t in src_text.items()
                       if re.search(r"[\"']" + re.escape(key) + r"[\"']", t)})
        unread.append({"path": ".".join(leaf), "source_mentions": hits})
    report = {"exercised": exercised,
              "missing_reads": {k: sorted(v) for k, v in sorted(MISSING.items())},
              "unread_leaves": unread,
              "unread_with_no_source_mention": [u["path"] for u in unread if not u["source_mentions"]]}
    print(json.dumps(report, indent=1, ensure_ascii=False))
    import shutil
    shutil.rmtree(scratch, ignore_errors=True)
    config_module.load_config = _ORIGINAL
    from src.utils.provenance import stamped
    (REPO / "outputs" / "tables" / "config_audit.json").write_text(
        json.dumps(stamped(report), indent=2, ensure_ascii=False), encoding="utf-8")
    print("-> outputs/tables/config_audit.json")


def _get(d, path):
    for k in path:
        d = d[k]
    return d


if __name__ == "__main__":
    main()
