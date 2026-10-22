"""Precision reported three ways: old-stratum, new-only, and weighted.

Pinning the labelling rules expanded two strata enormously after the
validation sample had already been drawn:

    hemolytic_negative    199 -> 1,503   (1,309 of the new total never eligible)
    cytotoxic_negative    234 ->   731   (  497 never eligible)

The original sample is therefore an unbiased sample of the strata *as they
were*, and only approximately representative of the strata *as they now are*.
Rather than assume that approximation is harmless, a top-up was drawn from the
new-only subpopulation so the two can be compared directly:

    old-stratum   unbiased for the strata as drawn
    new-only      unbiased for the subpopulation that pinning added
    weighted      unbiased for the strata as now defined

If old and new agree, the approximation is demonstrated. If they diverge, the
weighted figure is the one to quote and the divergence is itself a finding
about which records the old rules mishandled.

The antibacterial axis needs none of this: it moved by 3 records in 11,763
(0.0255%), all three "Antibiotic" going unlabelled -> positive, and none of the
6 antibacterial negatives moved. The headline correction consumes that axis, so
the headline is exact and only the secondary axes carry an approximation.

Run:  .venv\\Scripts\\python.exe -m src.validate.three_way_precision
"""

from __future__ import annotations

import csv
import io
import json
import math
import sys
from collections import Counter

from ..conflict.dramp_terms import rule_divergent_reason
from ..utils.provenance import stamped
from ..utils.config import REPO_ROOT, resolve_path

LOGS = resolve_path("logs")
OUT = resolve_path("tables")
SHEET = "dramp_label_sheet.csv"
AXES = ["antibacterial", "hemolytic", "cytotoxic"]
CLASSES = ["positive", "negative", "unlabelled"]


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    if n == 0:
        return (0.0, 1.0)
    p = k / n
    d = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / d
    half = (z / d) * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (max(0.0, centre - half), min(1.0, centre + half))


def read_labels() -> dict[str, dict[str, str]]:
    path = LOGS / SHEET
    if not path.exists():
        sys.exit(f"missing {path.relative_to(REPO_ROOT)}")
    with open(path, encoding="utf-8-sig") as fh:
        body = "".join(l for l in fh if not l.startswith("#"))
    out: dict[str, dict[str, str]] = {}
    for row in csv.DictReader(io.StringIO(body)):
        vals = {ax: (row.get(f"label_{ax}") or "").strip().lower() for ax in AXES}
        if all(v in CLASSES for v in vals.values()):
            out[(row.get("dramp_id") or "").strip()] = vals
    return out


def precision(records, labels, preds, axis, cls, divergence_aware=True):
    """Precision of `cls` on `records`, excluding definitional divergences."""
    tp = fp = 0
    for rec in records:
        rid = rec["dramp_id"]
        if rid not in labels:
            continue
        if divergence_aware and rule_divergent_reason(axis, rec) is not None:
            continue
        if preds.get(rid, {}).get(axis, "unlabelled") != cls:
            continue
        if labels[rid][axis] == cls:
            tp += 1
        else:
            fp += 1
    return tp, tp + fp


def main() -> None:
    labels = read_labels()
    blank = json.loads((LOGS / "dramp_gold_blank.json").read_text(encoding="utf-8"))
    records = blank["records"]
    pops = (blank.get("topup") or {}).get("stratum_populations", {})

    from .score_dramp import parser_verdicts
    preds = parser_verdicts()

    old_block = [r for r in records if r.get("membership") != "new_only"]
    new_block = [r for r in records if r.get("membership") == "new_only"]

    print("=" * 78)
    print("PRECISION THREE WAYS — old-stratum, new-only, weighted")
    print("=" * 78)
    print(f"\n  labelled records : {len(labels)} of {len(records)}")
    print(f"  old-stratum block: {len(old_block)}")
    print(f"  new-only block   : {len(new_block)}")

    if not labels:
        print("\n  No labels yet. Populations that will be used as weights:")
        for stratum, pop in pops.items():
            print(f"    {stratum:<24} old_eligible={pop['old_eligible']:>6,}"
                  f"  new_only={pop['new_only']:>6,}"
                  f"  new_total={pop['new_total']:>6,}")
        print("\n  Fill logs/dramp_label_sheet.csv and re-run.")
        report = {"status": "awaiting_labels", "weights": pops,
                  "block_sizes": {"old_stratum": len(old_block),
                                  "new_only": len(new_block)}}
        with open(OUT / "three_way_precision.json", "w", encoding="utf-8") as fh:
            json.dump(stamped(report), fh, indent=2)
        print(f"\n  report -> outputs/tables/three_way_precision.json")
        return

    results = {}
    for axis, cls in (("antibacterial", "positive"),
                      ("hemolytic", "negative"),
                      ("cytotoxic", "negative")):
        stratum = f"{axis}_{cls}"
        pop = pops.get(stratum)
        tp_o, n_o = precision(old_block, labels, preds, axis, cls)
        tp_n, n_n = precision(new_block, labels, preds, axis, cls)

        p_o = tp_o / n_o if n_o else None
        p_n = tp_n / n_n if n_n else None
        ci_o = wilson(tp_o, n_o) if n_o else None
        ci_n = wilson(tp_n, n_n) if n_n else None

        combined = None
        if pop and p_o is not None and p_n is not None:
            w_o, w_n = pop["old_eligible"], pop["new_only"]
            combined = (w_o * p_o + w_n * p_n) / (w_o + w_n)
        elif p_o is not None and not pop:
            combined = p_o

        agree = None
        if ci_o and ci_n:
            agree = not (ci_o[1] < ci_n[0] or ci_n[1] < ci_o[0])

        print(f"\n{'-' * 78}")
        print(f"  {axis} / {cls}")
        print(f"{'-' * 78}")
        if pop:
            print(f"    stratum: {pop['new_total']:,} now, of which "
                  f"{pop['old_eligible']:,} were eligible at draw time and "
                  f"{pop['new_only']:,} are new")
        else:
            print("    stratum essentially unchanged by pinning; no top-up drawn")
        if p_o is not None:
            print(f"    old-stratum : {tp_o}/{n_o} = {p_o:.4f}"
                  f"   95% CI [{ci_o[0]:.4f}, {ci_o[1]:.4f}]")
        else:
            print("    old-stratum : no labelled parser-positives in this block")
        if p_n is not None:
            print(f"    new-only    : {tp_n}/{n_n} = {p_n:.4f}"
                  f"   95% CI [{ci_n[0]:.4f}, {ci_n[1]:.4f}]")
        else:
            print("    new-only    : no labelled records in this block")
        if combined is not None:
            print(f"    WEIGHTED    : {combined:.4f}"
                  + (f"   (weights {pop['old_eligible']:,} / {pop['new_only']:,})"
                     if pop else "   (no reweighting needed)"))
        if agree is not None:
            print(f"    CIs overlap : {agree}"
                  f"   -> approximation {'demonstrated' if agree else 'NOT safe'}")
            if not agree:
                print("      the old sample is not representative of the new")
                print("      stratum for this axis; quote the weighted figure")

        results[stratum] = {
            "population": pop,
            "old_stratum": {"tp": tp_o, "n": n_o, "precision": p_o, "wilson": ci_o},
            "new_only": {"tp": tp_n, "n": n_n, "precision": p_n, "wilson": ci_n},
            "weighted": combined,
            "cis_overlap": agree,
        }

    print(f"\n{'=' * 78}")
    print("  The antibacterial figure is the one the headline correction uses.")
    print("  Its stratum moved by 3 records in 11,763, so it needs no")
    print("  reweighting and the headline is exact rather than approximate.")

    with open(OUT / "three_way_precision.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({"status": "measured", "results": results}), fh, indent=2)
    print(f"\n  report -> outputs/tables/three_way_precision.json")


if __name__ == "__main__":
    main()
