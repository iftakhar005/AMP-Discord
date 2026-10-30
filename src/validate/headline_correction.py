"""Propagate measured DRAMP parser precision into the Type A headline, PER AXIS.

The DRAMP side of a DRAMP(+) contradiction rests on the regex parser having
read "DRAMP asserts activity X" out of free text. If the parser's precision on
axis X is p_X, roughly (1 - p_X) of the DRAMP(+) cells on axis X rest on a
misread record. The negative side needs no correction: it is a recorded
measurement, not a parse of prose.

Precision is applied ONLY to the axis it was measured on. An earlier version
applied antibacterial precision to every DRAMP(+) cell, including 127 antifungal
contradictions. That extrapolates the strongest extraction axis onto the one
with demonstrated extraction failure (36 primary records lose their only
antifungal term to misspellings). Now:

    antibacterial  corrected with precision from the antibacterial sheet
    antifungal     corrected with precision from the antifungal sheet
    antiparasitic  NOT measured; its 9 contradictions are reported as-is
    an axis whose sheet has not come back is left uncorrected, never filled in
    from another axis

Precision comes from `src.validate.axis_sheet score` (human labels only), each
a simple random sample from the records feeding that axis's Type A cells, held
out from the 166-record validation sample. Wilson 95% intervals; the headline
is given as a range.

Cell counts come from the reconciliation the sheet draw recorded under ref-2.
When ref-3 lands, the sheets' frames and these cells are recomputed together.

    .venv\\Scripts\\python.exe -m src.validate.headline_correction
"""

from __future__ import annotations

import json

from ..utils.config import REPO_ROOT, resolve_path
from ..utils.provenance import stamped

OUT = resolve_path("tables")
LOGS = resolve_path("logs")

# No axis is measured. The one-axis sheets that were meant to measure
# antibacterial and antifungal precision were halted as circular (see
# src/validate/axis_sheet.py): their frames fixed agreement by construction.
# Every DRAMP(+) cell is therefore reported uncorrected until an instrument
# that is not circular exists.
MEASURED_AXES: tuple[str, ...] = ()


def load_cells() -> tuple[int, dict[str, dict[str, int]]]:
    """Type A total, and DRAMP(+) cells by axis -> {negative source: count}."""
    m = json.loads((LOGS / "antibacterial_sheet_manifest.json").read_text(encoding="utf-8"))
    rec = m["reconciliation"]
    by_axis: dict[str, dict[str, int]] = {}
    for key, v in rec["type_a_dramp_positive_by_negative_db_and_activity"].items():
        pair, axis = (s.strip() for s in key.split("|"))
        by_axis.setdefault(axis, {})[pair] = v
    return rec["type_a_total_ref2"], by_axis


def measured(axis: str) -> dict | None:
    path = OUT / f"{axis}_precision.json"
    if not path.exists():
        return None
    r = json.loads(path.read_text(encoding="utf-8"))
    # Only human-labelled precision may correct the headline.
    if r.get("ground_truth_kind") != "human" or r.get("axis") != axis:
        return None
    return r


def main() -> None:
    total, by_axis = load_cells()
    dramp_pos = sum(sum(v.values()) for v in by_axis.values())
    independent = total - dramp_pos

    print("=" * 78)
    print("HEADLINE CORRECTION - DRAMP parser precision, per axis, ref-2 cells")
    print("=" * 78)
    print(f"  Type A total {total:,}; DRAMP(+) {dramp_pos:,}; independent of DRAMP "
          f"{independent:,}")

    point = lo_sum = hi_sum = float(independent)
    rows = {}
    for axis in sorted(by_axis):
        n_cells = sum(by_axis[axis].values())
        m = measured(axis) if axis in MEASURED_AXES else None
        if m is None:
            status = "no non-circular precision instrument - reported uncorrected"
            point += n_cells
            lo_sum += n_cells
            hi_sum += n_cells
            rows[axis] = {"cells": by_axis[axis], "n": n_cells, "status": status}
            print(f"  {axis:<14} {n_cells:>4}  {status}")
            continue
        p, (lo, hi) = m["precision"], m["wilson95"]
        point += n_cells * p
        lo_sum += n_cells * lo
        hi_sum += n_cells * hi
        rows[axis] = {"cells": by_axis[axis], "n": n_cells, "status": "corrected",
                      "precision": p, "wilson95": [lo, hi],
                      "sample": f"{m['confirmed_positive']}/{m['n']}",
                      "surviving": {"point": n_cells * p, "lower": n_cells * lo,
                                    "upper": n_cells * hi}}
        print(f"  {axis:<14} {n_cells:>4}  p={p:.3f} [{lo:.3f}, {hi:.3f}] "
              f"({m['confirmed_positive']}/{m['n']}) -> {n_cells * p:.0f} "
              f"[{n_cells * lo:.0f}, {n_cells * hi:.0f}]")

    corrected_any = any(r["status"] == "corrected" for r in rows.values())
    print(f"\n  Type A after correction: {point:.0f}  [{lo_sum:.0f}, {hi_sum:.0f}]"
          + ("" if corrected_any else "   (no axis measured yet: equals ref-2)"))
    print("\n  Corrects for the parser misreading DRAMP, and nothing else. It does")
    print("  not address whether DRAMP's own curation is right.")

    out = {
        "status": "measured" if corrected_any else "awaiting_human_labels",
        "configuration_of_cells": "ref-2",
        "type_a_total": total,
        "independent_of_dramp_parse": independent,
        "by_axis": rows,
        "type_a_corrected": {"point": point, "lower": lo_sum, "upper": hi_sum},
        "rule": ("precision applied only to the axis it was measured on; "
                 "unmeasured axes are reported uncorrected"),
    }
    path = OUT / "headline_correction.json"
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(stamped(out), fh, indent=2)
    print(f"\n  report -> {path.relative_to(REPO_ROOT)}")


if __name__ == "__main__":
    main()
