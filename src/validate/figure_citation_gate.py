"""Every figure the notes cite must come from an artefact built with the fixed map.

`require_fixed_map()` stops an unpatched producer from running, and `stamp()`
records `fixed_organism_map` in every artefact. Neither prevents the remaining
case: a figure cited in the methods whose artefact was built *with* the escape
hatch (`AMP_STOCK_MAP=allow`), or before the flag existed. That escape is correct
for the driver's `run_plain`, which produces the ref-2 columns on purpose — so
something has to check that no cited figure comes from such a run. This is that
check.

For every entry of `recompute_orgmap.FIGURES` — the list mapping each figure in
notes/labelling_methods.md to a file and a path inside it — the artefact is read
and four things are required:

  * the file exists under outputs/tables/ref3_orgmap/;
  * the path inside it resolves (the figure is actually there);
  * its stamp carries `fixed_organism_map`;
  * that flag is true.

A missing flag is a failure, not a pass: artefacts stamped before the flag
existed cannot say which map produced them, and the regeneration at the freeze
is what clears them. The gate therefore fails until the release is regenerated,
which is the intended state.

    .venv\\Scripts\\python.exe -m src.validate.figure_citation_gate
"""

from __future__ import annotations

import json
import sys

from ..utils.atomic import atomic_open
from ..utils.config import resolve_path
from ..utils.provenance import stamped
from .recompute_orgmap import FIGURES, OUT

TABLES = resolve_path("tables")


def dig(obj, path):
    for k in path:
        if isinstance(obj, list):
            if not isinstance(k, int) or k >= len(obj):
                return None
            obj = obj[k]
        elif isinstance(obj, dict):
            if k not in obj:
                return None
            obj = obj[k]
        else:
            return None
    return obj


def main() -> None:
    cache, rows = {}, []
    for label, fname, path in FIGURES:
        f = OUT / fname
        if fname not in cache:
            cache[fname] = json.loads(f.read_text(encoding="utf-8")) if f.exists() else None
        doc = cache[fname]
        if doc is None:
            rows.append({"figure": label, "file": fname, "status": "file_missing"})
            continue
        prov = doc.get("provenance") or {}
        value = dig(doc, path)
        flag = prov.get("fixed_organism_map")
        status = ("path_missing" if value is None else
                  "flag_absent" if flag is None else
                  "stock_map" if flag is False else "ok")
        rows.append({"figure": label, "file": fname, "path": path, "value": value,
                     "status": status, "generated_at": prov.get("generated_at"),
                     "git_commit": (prov.get("git_commit") or "")[:8]})

    by = {}
    for r in rows:
        by.setdefault(r["status"], []).append(r["figure"])
    failures = [r for r in rows if r["status"] != "ok"]
    summary = {
        "checks": "file exists; path resolves; stamp carries fixed_organism_map; flag is true",
        "why": "AMP_STOCK_MAP=allow is a correct escape for the driver's ref-2 columns "
               "(run_plain); this is what stops it becoming the next silent default",
        "figures_checked": len(rows),
        "by_status": {k: len(v) for k, v in sorted(by.items())},
        "failing_figures": [{k: r[k] for k in ("figure", "file", "status")} for r in failures],
        "rows": rows,
    }
    with atomic_open(TABLES / "figure_citation_gate.json") as fh:
        json.dump(stamped(summary), fh, indent=2, ensure_ascii=False)
    print(f"{len(rows)} cited figures; status counts: {summary['by_status']}")
    for status, figs in sorted(by.items()):
        if status != "ok":
            print(f"  {status}: {len(figs)}")
            for g in figs[:6]:
                print(f"    - {g}")
            if len(figs) > 6:
                print(f"    ... and {len(figs) - 6} more")
    print("-> figure_citation_gate.json")
    if failures:
        print("\nGATE FAILS. Regenerate the release through src.validate.recompute_orgmap; "
              "artefacts stamped before fixed_organism_map existed cannot clear it.")
        sys.exit(1)


if __name__ == "__main__":
    main()
