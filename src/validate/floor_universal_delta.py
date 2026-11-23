"""What changes if the 4-unit floor applies everywhere, measured before flipping.

`axes.py` reads the floor from `thresholds.negative_assertion_min_concentration`;
the key is defined under `dramp_activity_terms.`, so the lookup returns `{}` and
the floor is OFF unless a producer sets `axes._NEG_FLOOR` itself (methods §31,
§32b). Moving the key under `thresholds:` — the decision taken for ref-3, since
it is a concentration threshold and the bounds it governs are DBAASP's and
dbAMP's, not DRAMP's — makes it apply to every producer.

That is a change of behaviour, not a migration, so it is measured first. For
each producer behind a figure the methods cite, this runs it twice into staging
directories, once as the tree behaves today and once with the floor installed
before the producer runs, and tabulates every cited figure with its delta. The
release is not touched.

A producer that sets the floor itself is unaffected by construction and is
reported as such rather than silently omitted; `type_a_partition`'s
configurations are an example — C4 onwards already install it, and C1–C3 and
C6_without_floor deliberately do not.

    .venv\\Scripts\\python.exe -m src.validate.floor_universal_delta

Assertion values for the floor-on column are NOT taken from this run: the
figures it reproduces under floor-off must equal the committed artefacts, which
is the check that the harness reproduces the release before its other column is
believed.
"""

from __future__ import annotations

import json
import tempfile
from pathlib import Path

from ..utils.atomic import atomic_open
from ..utils.config import REPO_ROOT, resolve_path
from ..utils.provenance import require_fixed_map, stamped
from .recompute_orgmap import FIGURES, OUT as REF3, PRODUCERS, patch

OUT = resolve_path("tables")

# file -> the producer that writes it (the driver's PRODUCERS list, inverted)
WRITER = {
    "typed_conflicts.json": "src.conflict.typed_conflicts",
    "dbamp_self_contradiction.json": "src.conflict.dbamp_self_contradiction",
    "bare_antimicrobial_sensitivity.json": "src.validate.bare_antimicrobial_sensitivity",
    "intra_record_contradiction.json": "src.validate.intra_record",
    "headline_by_kind.json": "src.validate.headline_split",
    "coverage_table.json": "src.validate.coverage_table",
    "dbamp_toxicity_provenance.json": "src.validate.dbamp_toxicity_provenance",
    "dbamp_bound_parsing.json": "src.validate.dbamp_bound_parsing",
    "activity_term_misspellings.json": "src.validate.activity_term_misspellings",
    "silent_resolution.json": "src.validate.silent_resolution",
    "type_a_sensitivity.json": "src.validate.type_a_sensitivity",
}


def dig(doc, path):
    for k in path:
        if isinstance(doc, dict) and k in doc:
            doc = doc[k]
        elif isinstance(doc, list) and isinstance(k, int) and k < len(doc):
            doc = doc[k]
        else:
            return None
    return doc


def run(modname: str, staging: Path, floor_on: bool) -> None:
    """Run ONE producer in a FRESH subprocess, exactly as the driver does.

    An earlier version ran all eleven producers in one process. That leaked state
    between them (importlib.reload(typed_conflicts) rebinds the patched
    target_axis; module-level switches persist), and the floor-off column then
    failed to reproduce four released figures that a fresh subprocess reproduces
    exactly (0 of 104, 166, 35 and 275 leaves differ). The producer is therefore
    started the way recompute_orgmap.run_step starts it, so the harness inherits
    nothing from the producer that ran before.
    """
    import subprocess
    import sys
    floor = ("from src.conflict import axes; from src.validate.type_a_partition import FLOOR; "
             "axes._NEG_FLOOR = dict(FLOOR); " if floor_on else "")
    code = ("from pathlib import Path; import importlib; "
            "from src.validate.recompute_orgmap import patch; patch(); "
            f"{floor}"
            f"m = importlib.import_module({modname!r}); m.OUT = Path(r'{staging}'); m.main()")
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True,
                       cwd=REPO_ROOT)
    if r.returncode:
        raise RuntimeError(f"{modname} (floor {'on' if floor_on else 'off'}) failed:\n"
                           f"{r.stderr[-1500:]}")


def main() -> None:
    patch()                     # the fixed map, before the guard: this producer installs it
    require_fixed_map(__name__)
    files = sorted({f for _, f, _ in FIGURES})
    missing = [f for f in files if f not in WRITER]
    assert not missing, f"no writer mapped for {missing}"
    # Producers read each other's outputs from their own OUT directory
    # (bare_antimicrobial_sensitivity reads typed_conflicts.json), so each column
    # gets ONE staging directory, seeded with the current release and then
    # rewritten in the driver's own order. A fresh empty directory per producer
    # breaks those dependencies; running out of order silently mixes a floor-on
    # producer with a floor-off input.
    import shutil
    wanted = {WRITER[f] for f in files}
    order = [m for m, _ in PRODUCERS if m in wanted]
    assert set(order) == wanted, sorted(wanted - set(order))
    docs = {}
    for on in (False, True):
        # inside outputs/, not the system temp: producers print their output path
        # with relative_to(REPO_ROOT), and outputs/ is already excluded from the
        # provenance dirtiness check
        staging = Path(tempfile.mkdtemp(prefix=f"floor_{'on' if on else 'off'}_", dir=OUT))
        for src_file in REF3.glob("*.json"):
            shutil.copy2(src_file, staging / src_file.name)
        for modname in order:
            run(modname, staging, on)
            print(f"  [{'on ' if on else 'off'}] {modname} done", flush=True)
        for f in files:
            p = staging / f
            docs[(f, on)] = json.loads(p.read_text(encoding="utf-8")) if p.exists() else None
        shutil.rmtree(staging, ignore_errors=True)

    rows, mismatched = [], []
    for label, f, path in FIGURES:
        off, on = dig(docs[(f, False)], path), dig(docs[(f, True)], path)
        ref = dig(json.loads((REF3 / f).read_text(encoding="utf-8")), path) \
            if (REF3 / f).exists() else None
        delta = (on - off) if isinstance(off, (int, float)) and isinstance(on, (int, float)) else None
        reproduces = (off == ref) if ref is not None else None
        if reproduces is False:
            mismatched.append({"figure": label, "released": ref, "floor_off_rerun": off})
        rows.append({"figure": label, "file": f, "path": path, "released": ref,
                     "floor_off": off, "floor_on": on, "delta": delta,
                     "floor_off_reproduces_release": reproduces,
                     "pct_change": (100.0 * delta / off) if delta and isinstance(off, (int, float))
                     and off else None})
    moved = [r for r in rows if r["delta"] not in (None, 0)]
    summary = {
        "question": "what moves if the floor applies to every producer, as moving the config "
                    "key under thresholds: would make it",
        "decision": "option 1 (move the key) was taken; this table is measured before the flip",
        "figures": len(rows),
        "figures_that_move": len(moved),
        "floor_off_reproduces_release": all(r["floor_off_reproduces_release"] is not False
                                            for r in rows),
        "release_mismatches": mismatched,
        "largest_moves": sorted(moved, key=lambda r: -abs(r["pct_change"] or 0))[:10],
        "rows": rows,
    }
    with atomic_open(OUT / "floor_universal_delta.json") as fh:
        json.dump(stamped(summary), fh, indent=2, ensure_ascii=False)
    print(f"\n{len(rows)} cited figures; {len(moved)} move")
    print(f"floor-off column reproduces the release: {summary['floor_off_reproduces_release']}")
    for r in sorted(moved, key=lambda r: -abs(r["pct_change"] or 0)):
        print(f"  {r['figure'][:52]:54s} {r['floor_off']} -> {r['floor_on']} "
              f"({r['delta']:+}, {r['pct_change']:+.1f}%)")
    if mismatched:
        print("\nWARNING: the floor-off column does not reproduce the release for "
              f"{len(mismatched)} figures; the floor-on column is not believable until that is "
              "explained:")
        for m in mismatched[:8]:
            print(f"  {m['figure']}: released {m['released']} vs re-run {m['floor_off_rerun']}")
    print("-> floor_universal_delta.json")


if __name__ == "__main__":
    main()
