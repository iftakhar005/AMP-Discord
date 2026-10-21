"""Propagate measured DRAMP parser precision into the Type A headline.

645 of 846 Type A contradictions are DRAMP(+) vs DBAASP(-). The DRAMP side of
each rests entirely on the regex parser having correctly read "DRAMP asserts
antibacterial activity" out of free text. If the parser's precision on that
class is p, then roughly (1 - p) of those 645 rest on a misread record and
should not be counted.

The DBAASP side needs no correction: it is a recorded measurement (`MIC >80 uM`),
not a parse of prose.

Which cells are affected
------------------------
Only cells whose POSITIVE side is DRAMP:
    DRAMP(+) vs DBAASP(-)   645   <- the cell asked about
    DRAMP(+) vs dbAMP(-)     46   <- shares the same dependency
    dbAMP(+) vs DBAASP(-)   132   unaffected
    DBAASP(+) vs dbAMP(-)    23   unaffected

Estimating p without bias
-------------------------
The validation sample is stratified, and the strata are defined BY the parser's
own verdict, so "records the parser calls antibacterial-positive" is exactly the
`antibacterial_positive` stratum. The records drawn from it are a simple random
sample of its 10,343 members, so precision measured within that stratum is an
unbiased estimate of population precision for that class.

Records drawn for other strata can also happen to be antibacterial-positive, but
they entered the sample with a different probability, so pooling them would bias
the estimate. They are therefore excluded from the precision estimate and the
exclusion is reported.

n is small (30), so a Wilson score interval is reported rather than a bare point
estimate, and the headline is given as a range.

Run before labels exist:  shows the correction as a curve over hypothetical p.
Run after labels exist:   uses the measured p from the validation report.

    .venv\\Scripts\\python.exe -m src.validate.headline_correction
"""

from __future__ import annotations

import json
import math

from ..conflict.dramp_terms import rule_divergent_reason
from ..utils.provenance import stamped
from ..utils.config import REPO_ROOT, resolve_path

OUT = resolve_path("tables")
LOGS = resolve_path("logs")

# Cells whose positive side is a DRAMP free-text parse.
DRAMP_POSITIVE_CELLS = ["dramp(+) vs dbaasp(-)", "dramp(+) vs dbamp(-)"]


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    """Wilson score interval. Behaves sensibly at k == n, unlike the normal
    approximation, which is the case we are most likely to hit here."""
    if n == 0:
        return (0.0, 1.0)
    p = k / n
    denom = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / denom
    half = (z / denom) * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (max(0.0, centre - half), min(1.0, centre + half))


def load_type_a_cells() -> dict[str, int]:
    path = OUT / "typed_conflicts.json"
    if not path.exists():
        raise SystemExit("run src.conflict.typed_conflicts first")
    report = json.loads(path.read_text(encoding="utf-8"))
    return report["by_kind_db_pair"]["A_same_organism"]


def measured_precision() -> tuple[int, int, dict] | None:
    """(tp, n, detail) for the antibacterial positive class.

    Restricted twice, and both restrictions matter:

      * to the `antibacterial_positive` stratum, which IS "records the parser
        calls positive" and whose members are a simple random sample of it, so
        precision measured there is unbiased;
      * to records where the labeller and the parser share the same DEFINITION.

    The second restriction is the important one. A labeller who reads DRAMP's
    bare "Antimicrobial" parent term differently from the configured rule has
    not caught the parser misreading anything, and that difference is already
    accounted for by running the analysis with the rule switched off. Counting
    it here as well would subtract the same records twice.

    It also dominates the number. Pooled, precision reads ~0.57 and looks like
    an extraction failure; split, extraction is 41/41 on the definition-matched
    subset while the divergence is 31/31 and purely definitional.

    None if labels are not in yet.
    """
    vpath = OUT / "dramp_parser_validation.json"
    bpath = LOGS / "dramp_gold_blank.json"
    if not (vpath.exists() and bpath.exists()):
        return None

    validation = json.loads(vpath.read_text(encoding="utf-8"))
    # Reject a stale report from an earlier schema, or one not derived from
    # human labels. Either would silently corrupt the correction.
    if "human" not in validation.get("ground_truth", ""):
        return None
    if "parser_vs_human" not in validation:
        return None

    blank = json.loads(bpath.read_text(encoding="utf-8"))
    stratum_of = {r["dramp_id"]: r["sample_stratum"] for r in blank["records"]}
    record_of = {r["dramp_id"]: r for r in blank["records"]}

    disagree = {
        d["dramp_id"] for d in validation["disagreements"]
        if d["axis"] == "antibacterial" and d["parser"] == "positive"
        and not d.get("rule_divergent")
    }
    in_stratum = [
        rid for rid, st in stratum_of.items()
        if st == "antibacterial_positive"
        and rule_divergent_reason("antibacterial", record_of[rid]) is None
    ]
    n = len(in_stratum)
    fp = sum(1 for rid in in_stratum if rid in disagree)
    tp = n - fp

    axis_report = validation["parser_vs_human"]["antibacterial"]
    div = (axis_report.get("rule_divergent") or {}) if isinstance(axis_report, dict) else {}

    return tp, n, {
        "estimand": ("precision of the antibacterial positive class on records "
                     "where labeller and parser share the same definition, "
                     "within the antibacterial_positive stratum"),
        "definition_matched": {"tp": tp, "fp": fp, "n": n,
                               "precision": tp / n if n else 0.0},
        "rule_divergent_excluded": {
            "n": div.get("n"),
            "divergence_rate": div.get("divergence_rate"),
            "note": ("reported as a finding, never as an error rate; already "
                     "handled by the rule sensitivity run"),
        },
    }


def apply_correction(cells: dict[str, int], p: float) -> dict:
    total = sum(cells.values())
    affected = sum(v for k, v in cells.items() if k.lower() in DRAMP_POSITIVE_CELLS)
    unaffected = total - affected
    asked_cell = next((v for k, v in cells.items()
                       if k.lower() == "dramp(+) vs dbaasp(-)"), 0)
    return {
        "precision": p,
        "type_a_total": total,
        "dramp_positive_cells": affected,
        "unaffected_cells": unaffected,
        "asked_cell_645": asked_cell,
        "asked_cell_surviving": asked_cell * p,
        "affected_surviving": affected * p,
        "type_a_surviving": unaffected + affected * p,
    }


def main() -> None:
    cells = load_type_a_cells()
    total = sum(cells.values())

    print("=" * 78)
    print("HEADLINE CORRECTION — DRAMP parser precision propagated into Type A")
    print("=" * 78)
    print("\n  Type A by source pair:")
    for k, v in sorted(cells.items(), key=lambda kv: -kv[1]):
        tag = "  <- depends on DRAMP parse" if k.lower() in DRAMP_POSITIVE_CELLS else ""
        print(f"    {k:<26} {v:>5,}{tag}")
    affected = sum(v for k, v in cells.items() if k.lower() in DRAMP_POSITIVE_CELLS)
    print(f"\n  Type A total                : {total:,}")
    print(f"  resting on a DRAMP parse    : {affected:,} "
          f"({affected / total * 100:.1f}%)")
    print(f"  independent of DRAMP        : {total - affected:,}")

    meas = measured_precision()

    if meas is None:
        print("\n" + "-" * 78)
        print("  Human labels not in yet — showing the correction as a curve.")
        print("-" * 78)
        print(f"\n  {'precision':>10}{'645 cell':>12}{'all DRAMP':>12}"
              f"{'Type A':>10}{'vs 846':>10}")
        for p in (1.00, 0.98, 0.95, 0.90, 0.85, 0.80, 0.70):
            r = apply_correction(cells, p)
            print(f"  {p:>10.2f}{r['asked_cell_surviving']:>12.0f}"
                  f"{r['affected_surviving']:>12.0f}"
                  f"{r['type_a_surviving']:>10.0f}"
                  f"{r['type_a_surviving'] / total * 100:>9.1f}%")
        print("\n  Read: at precision 0.90, the 645 cell contributes ~580 and")
        print("  Type A lands near 777 of 846. The headline is not fragile to")
        print("  plausible parser error, but the exact figure needs the labels.")
        out = {"status": "awaiting_human_labels",
               "type_a_by_cell": cells,
               "type_a_total": total,
               "dramp_dependent": affected,
               "curve": [apply_correction(cells, p)
                         for p in (1.0, 0.98, 0.95, 0.90, 0.85, 0.80, 0.70)]}
    else:
        tp, n, detail = meas
        p_hat = tp / n if n else 0.0
        lo, hi = wilson(tp, n)
        print("\n" + "-" * 78)
        print("  MEASURED precision, antibacterial positive class")
        print("-" * 78)
        print("    estimated within the antibacterial_positive stratum, and")
        print("    restricted to records where labeller and parser share the")
        print("    same definition (bare-parent-term records excluded)")
        print(f"    tp={tp}  n={n}  precision={p_hat:.4f}")
        print(f"    Wilson 95% CI: [{lo:.4f}, {hi:.4f}]")
        pooled = detail["pooled_over_all_strata_biased"]
        print(f"\n    for comparison, pooling every sampled record gives "
              f"{pooled['precision']:.4f}")
        print(f"    — not used: records from other strata entered the sample")
        print(f"      with different probabilities, which biases the estimate")

        print("\n  Corrected headline:")
        for label, p in (("point estimate", p_hat), ("CI lower", lo), ("CI upper", hi)):
            r = apply_correction(cells, p)
            print(f"    {label:<16} p={p:.4f}  645 cell -> "
                  f"{r['asked_cell_surviving']:>6.0f}   "
                  f"Type A -> {r['type_a_surviving']:>6.0f} of {total:,} "
                  f"({r['type_a_surviving'] / total * 100:.1f}%)")

        out = {"status": "measured",
               "type_a_by_cell": cells,
               "type_a_total": total,
               "dramp_dependent": affected,
               "precision_estimate": {
                   "tp": tp, "n": n, "point": p_hat,
                   "wilson_95ci": [lo, hi], "detail": detail},
               "corrected": {
                   "point": apply_correction(cells, p_hat),
                   "ci_lower": apply_correction(cells, lo),
                   "ci_upper": apply_correction(cells, hi)}}

    print("\n  Caveat: this corrects for the parser misreading DRAMP, and for")
    print("  nothing else. It does not address whether DRAMP's own curation is")
    print("  right, which is a separate question the parser cannot answer.")

    path = OUT / "headline_correction.json"
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(stamped(out), fh, indent=2)
    print(f"\n  report -> {path.relative_to(REPO_ROOT)}")


if __name__ == "__main__":
    main()
