"""How many of our conflicts a benchmark would ingest mislabelled, by resolution rule.

Two recent benchmarks built on our sources each resolve conflicts silently:

  ESCAPE (Ojeda et al., arXiv:2511.04814, 2025): consolidates duplicate
    sequences across 27 repositories (incl. dbAMP 3.0, DRAMP 4.0, DBAASP v3)
    "into a unified multilabel vector"; negatives come from external non-AMP
    sources. A sequence any source labels active on a class is positive on
    that class -> POSITIVE WINS.
  QMAP (Lavertu et al., Sci Rep 16:25387, 2026): DBAASP v3 only. "Undefined
    lower and upper bounds were represented as 0 and infinity"; "all definite
    bounds were treated as measurements"; IQR outlier removal; the remaining
    values averaged per peptide-species pair -> BOUNDS AS MEASUREMENTS + MEAN.

Rule 1 (positive wins), unit = sequence x class with a strict cross-database
conflict (any kind A/B/U; classes antibacterial, antifungal, antiviral,
antiparasitic). Each enters the merged benchmark as POSITIVE. Split by what
EVERY available measurement on that class says, across all three sources
(DBAASP rows, dbAMP Targets values, DRAMP Target_Organism values):
    all_measurements_negative   false positive by all available evidence
    contested                   measured positive and measured negative both
    all_measurements_positive   the positive label is measurement-backed
    no_measurement              labels only

Rule 2 (bounds as measurements + mean), unit = DBAASP peptide x species MIC
pair (species level, strain discarded, as QMAP does):
    all_bounds                  every row is ">X": measured inactivity enters
                                the benchmark as a finite MIC
    mixed_contradictory         a value v and a bound ">X" with X >= v: the
                                rows contradict and are averaged into one
    mixed_consistent            ">X" with X < v: not a contradiction
  and, for our cross-database Type A cells, how many have a bound as their
  negative side, which the rule would turn into a finite MIC.

ref-2 classifier and Phase 1 DRAMP, so the numbers line up with the headline.

    .venv\\Scripts\\python.exe -m src.validate.silent_resolution
"""

from __future__ import annotations

import json
import re
import statistics
from collections import Counter, defaultdict

from ..conflict import typed_conflicts as tc
from ..conflict.axes import target_axis
from ..conflict.dramp_evidence import parse
from ..conflict.dramp_terms import dramp_activity_states
from ..conflict.organism import normalise
from ..utils.config import resolve_path
from ..utils.provenance import stamped
from .hard_case_sheet import load_primary

RAW = resolve_path("raw")
OUT = resolve_path("tables")
CLASSES = ("antibacterial", "antifungal", "antiviral", "antiparasitic")
NUM = re.compile(r"(\d+(?:\.\d+)?)")


def rule1(sources, distinct) -> dict:
    # Measurements per (sequence, class), across all three sources.
    meas = defaultdict(Counter)
    for db in ("dbaasp", "dbamp"):
        for seq, rows in sources[db].items():
            for a in rows:
                if a.grade == "measurement" and a.activity in CLASSES:
                    meas[(seq, a.activity)][a.state] += 1
    for rec in load_primary():
        if not any(v == "positive" for v in dramp_activity_states(rec["activity_raw"]).values()):
            continue
        for e in parse(rec["target_organism_raw"]):
            if e.kingdom in CLASSES:
                for m in e.measurements:
                    meas[(rec["sequence"], e.kingdom)]["positive" if m.kind == "value"
                                                       else "negative"] += 1
    pairs = {(c.sequence, c.activity) for c in distinct if c.activity in CLASSES}
    out = defaultdict(Counter)
    for seq, act in pairs:
        m = meas.get((seq, act), Counter())
        k = ("no_measurement" if not m else
             "contested" if m["positive"] and m["negative"] else
             "all_measurements_negative" if m["negative"] else "all_measurements_positive")
        out[act][k] += 1
        out["all_classes"][k] += 1
    return {k: dict(v) for k, v in out.items()}


def parse_conc(s: str):
    """-> (kind, values) with kind value | bound_gt | bound_lt | range."""
    c = str(s or "").strip().replace(" ", "")
    nums = [float(x) for x in NUM.findall(c)]
    if not nums:
        return None, []
    if c.startswith(">"):
        return "bound_gt", nums[:1]
    if c.startswith("<"):
        return "bound_lt", nums[:1]
    if re.match(r"^\d+(?:\.\d+)?-\d+(?:\.\d+)?", c):
        return "range", nums[:2]
    return "value", nums[:1]


def rule2(distinct) -> dict:
    pairs = defaultdict(list)
    with open(RAW / "dbaasp" / "peptides_detail.jsonl", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue
            seq = str(rec.get("sequence") or "").strip()
            for a in rec.get("targetActivities") or []:
                if (a.get("activityMeasureGroup") or {}).get("name") != "MIC":
                    continue
                sp = (a.get("targetSpecies") or {}).get("name")
                if target_axis(sp) != "antibacterial":
                    continue
                o = normalise(sp)
                if o.rank != "species":
                    continue
                kind, vals = parse_conc(a.get("concentration"))
                if kind:
                    unit = (a.get("unit") or {}).get("name")
                    pairs[(seq, o.canonical, unit)].append((kind, vals))
    c = Counter()
    folds = []
    for rows in pairs.values():
        kinds = {k for k, _ in rows}
        if kinds == {"bound_gt"}:
            c["all_bounds"] += 1
            continue
        if "bound_gt" in kinds and ({"value", "range", "bound_lt"} & kinds):
            xs = [v[0] for k, v in rows if k == "bound_gt"]
            vs = [min(v) for k, v in rows if k in ("value", "range", "bound_lt")]
            if max(xs) >= min(vs):
                c["mixed_contradictory"] += 1
                if min(vs) > 0:
                    folds.append(max(xs) / min(vs))
            else:
                c["mixed_consistent"] += 1
            continue
        c["no_bound"] += 1
    type_a = [x for x in distinct if x.kind == "A_same_organism"]
    neg_bound = sum(1 for x in type_a if x.negative_measurement and x.negative_measurement[1])
    return {"dbaasp_mic_species_pairs": len(pairs), "by_class": dict(c),
            "contradictory_fold_bound_over_value": {
                "n": len(folds),
                "median": statistics.median(folds) if folds else None,
                "within_2_fold": sum(1 for f in folds if f <= 2),
                "within_4_fold": sum(1 for f in folds if f <= 4),
                "over_8_fold": sum(1 for f in folds if f > 8)},
            "type_a_cells": len(type_a),
            "type_a_negative_side_is_bound": neg_bound}


def main() -> None:
    sources = {"dramp": tc.assertions_dramp(), "dbamp": tc.assertions_dbamp(),
               "dbaasp": tc.assertions_dbaasp()}
    seen = {}
    for c in tc.type_conflicts(sources):
        seen.setdefault((c.sequence, c.activity, c.matched_organism, c.negative_measurement), c)
    distinct = list(seen.values())
    r1, r2 = rule1(sources, distinct), rule2(distinct)
    print("RULE 1 - positive wins (ESCAPE-style union), sequence x class:")
    for k, v in r1.items():
        print(f"  {k:<14} {v}")
    print("\nRULE 2 - bounds as measurements + mean (QMAP-style), DBAASP MIC pairs:")
    print(f"  {r2['dbaasp_mic_species_pairs']:,} pairs: {r2['by_class']}")
    print(f"  contradictory pairs, fold X/value: {r2['contradictory_fold_bound_over_value']}")
    print(f"  Type A cells whose negative side is a bound: "
          f"{r2['type_a_negative_side_is_bound']} of {r2['type_a_cells']}")
    with open(OUT / "silent_resolution.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({"rule1_positive_wins": r1, "rule2_bounds_as_measurements": r2,
                           "sources": "ref-2 classifier, Phase 1 DRAMP"}), fh, indent=2)
    print("-> outputs/tables/silent_resolution.json")


if __name__ == "__main__":
    main()
