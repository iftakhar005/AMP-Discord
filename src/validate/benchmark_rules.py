"""What each benchmark's stated aggregation rule does to DBAASP's coexisting
value-vs-bound records.

DBAASP V4 states that activity values "are not inferred, averaged across
experimental conditions, or converted into synthetic labels" and that
conflicting measurements "may coexist when they were obtained under different
conditions". The benchmarks below aggregate them. Each rule is applied as its
source states it (verified, literature_check.py; GRAMPA and BATTLE-AMP from
their public code, their bioRxiv full texts being unreadable here):

  QMAP        bounds treated as measurements; mean per peptide-species
  GRAMPA      geometric mean (mean of log10 MIC) per sequence and species; a
              ">X" value fails float() in the published notebook and is dropped
  Yan 2023    average MIC when multiple entries exist; bound handling unstated
  AMPBench-MT median pMIC of exact sequence-species evidence; strict pairs need
              pMIC SD <= 1.0
  PathoMIC    median MIC per peptide-pathogen pair, across "repeated assays
              conducted under different experimental conditions"; bound
              handling unstated
  BATTLE-AMP  binarised: MIC <= 32 ug/ml active, >= 128 ug/ml inactive, the grey
              zone between excluded

Population and join key: DBAASP MIC rows on antibacterial targets resolved to
species, grouped by (sequence, canonical species, unit), as silent_resolution
rule 2. Denominators: all pairs; the pure-bound pairs; the coexisting
value-vs-bound pairs (a value and a ">X" with X >= value).

    .venv\\Scripts\\python.exe -m src.validate.benchmark_rules
"""

from __future__ import annotations

import json
import math
import statistics
from collections import Counter, defaultdict

from ..conflict.axes import target_axis
from ..conflict.organism import normalise
from ..utils.config import resolve_path
from ..utils.provenance import require_fixed_map, stamped
from .silent_resolution import parse_conc

OUT = resolve_path("tables")
RAW = resolve_path("raw")


def pairs() -> dict:
    out = defaultdict(list)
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
                    out[(seq, o.canonical, (a.get("unit") or {}).get("name"))].append((kind, vals))
    return out


def sd(xs, ddof):
    return statistics.pstdev(xs) if ddof == 0 else (statistics.stdev(xs) if len(xs) > 1 else 0.0)


def main() -> None:
    require_fixed_map(__name__)
    P = pairs()
    c = Counter()
    for (seq, sp, unit), rows in P.items():
        # "exact": a plain value (GRAMPA's float() and AMPBench-MT's exact
        # evidence both exclude ranges and "<X").
        exact = [v[0] for k, v in rows if k == "value" and v and v[0] > 0]
        bounds = [v[0] for k, v in rows if k == "bound_gt" and v and v[0] > 0]
        # Coexistence exactly as silent_resolution rule 2: any value, range or
        # "<X" at or below a ">X" bound.
        vs = [min(v) for k, v in rows if k in ("value", "range", "bound_lt") and v]
        kinds = {k for k, _ in rows}
        pure_bound = kinds == {"bound_gt"}
        coexist = "bound_gt" in kinds and bool(vs) and max(
            v[0] for k, v in rows if k == "bound_gt") >= min(vs)
        c["pairs"] += 1
        c["pure_bound"] += pure_bound
        c["coexisting_value_bound"] += coexist
        if not (pure_bound or coexist):
            continue
        g = "pure_bound" if pure_bound else "coexisting"
        # Bounds dropped (GRAMPA's notebook; AMPBench-MT's exact-only reading;
        # one reading of Yan and PathoMIC): the inactivity evidence disappears.
        if not exact:
            c[f"{g}|bounds_dropped:pair_leaves_benchmark"] += 1
        else:
            c[f"{g}|bounds_dropped:label_from_active_side_only"] += 1
        # Bounds kept as values (QMAP; the other reading of Yan and PathoMIC).
        allv = exact + bounds
        med = statistics.median(allv) if allv else None
        c[f"{g}|bounds_as_values:enters_as_finite_value"] += 1
        if med in bounds and med not in exact:
            c[f"{g}|bounds_as_values:median_is_a_bound"] += 1
        # AMPBench-MT: exact evidence only; strict pairs need SD(pMIC) <= 1.0.
        if exact:
            logs = [math.log10(x) for x in exact]
            for ddof in (0, 1):
                ok = sd(logs, ddof) <= 1.0
                c[f"{g}|ampbench_exact_only:sd_ddof{ddof}_{'kept' if ok else 'filtered'}"] += 1
        # BATTLE-AMP thresholds, ug/ml rows only.
        if unit in ("µg/ml", "ug/ml", "μg/ml"):
            c[f"{g}|battle:ugml_pairs"] += 1
            active = any(x <= 32 for x in exact)
            inactive = any(x >= 128 for x in exact) or any(x >= 128 for x in bounds)
            if active and inactive:
                c[f"{g}|battle:rows_on_both_sides_of_binarisation"] += 1
            elif active:
                c[f"{g}|battle:active_side_only"] += 1
            elif inactive:
                c[f"{g}|battle:inactive_side_only"] += 1
            else:
                c[f"{g}|battle:grey_zone_only"] += 1
    print(json.dumps(dict(c), indent=1))
    with open(OUT / "benchmark_rules.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({
            "population": "DBAASP MIC rows, antibacterial targets resolved to species",
            "join_key": "(sequence, canonical species, unit)",
            "counts": dict(c),
            "rules_as_stated": {
                "qmap": "bounds as measurements; mean per peptide-species (Sci Rep 2026)",
                "grampa": "mean of log10 MIC per sequence and species; '>X' dropped by float() "
                          "in MIC_Prediction.ipynb (github zswitten/Antimicrobial-Peptides)",
                "yan_2023": "average MIC when multiple entries exist; bound handling unstated",
                "ampbench_mt": "median pMIC of exact sequence-species evidence; strict pairs "
                               "SD(pMIC) <= 1.0 and median 0-12",
                "pathomic": "median MIC per peptide-pathogen pair across conditions; bound "
                            "handling unstated",
                "battle_amp": "active <= 32 ug/ml, inactive >= 128 ug/ml, grey zone excluded "
                              "(config/config.yaml, szczurek-lab/battleamp-snakemake)"}}),
                  fh, indent=2, ensure_ascii=False)
    print("-> benchmark_rules.json")


if __name__ == "__main__":
    main()
