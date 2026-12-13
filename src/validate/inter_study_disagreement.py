"""Two measurements on DBAASP bounds: (A) how many have anything to be checked against,
(B) how far other studies' exact values sit from them.

(A) is the one that bears on whether substituting a bound matters: of the peptide-organism
pairs where DBAASP holds only `>X` rows, how many have an exact value ANYWHERE in the
three-database snapshot? For the rest no true value exists to compare against.
Matching to dbAMP and DRAMP is on the sequence as written and the canonical species, so a
sequence written differently elsewhere is missed: the "none anywhere" count is an UPPER
bound.

(B) is NOT a measure of bound error. A pair enters only when a bound and an exact value from
different studies both exist, so the set is SELECTED for inter-study disagreement: pairs where
every study found nothing, or where the studies agree, are not in the question. A median
ratio below 1 describes contradiction between laboratories on pairs where a bound exists and
a measurement was also made, not the conservatism of a bound. Nothing about the direction of
a bound's error should be built on it; the direction is recorded in the notes as an
unclaimed observation.

Selection and exclusions are counted, not hidden:
  * conversion: pair classes are decided on ALL rows, whatever their unit; only the ratio needs
    µM, so a pair that qualifies but cannot be converted is counted as lost, with its units;
  * study identity: the cited article's PMID, else its title; a bound and a value count as
    different studies only when both resolve and differ; the same-study pairs are reported on
    their own and never pooled;
  * two-fold series: the share of bounds, and of exact values, sitting on a power-of-two rung
    in their native unit.

    .venv\\Scripts\\python.exe -m src.validate.inter_study_disagreement
"""

from __future__ import annotations

import json
import statistics as st
from collections import Counter, defaultdict

import numpy as np

from ..utils.atomic import atomic_open
from ..utils.config import resolve_path
from ..utils.provenance import require_fixed_map, stamped

RAW = resolve_path("raw")
OUT = resolve_path("tables") / "ref3_orgmap"
SEED = 20261217
RUNGS = {2.0 ** k for k in range(-4, 14)}      # 0.0625 ... 8192, native unit


def study_key(arts, ref, acc):
    try:
        i = int(str(ref).strip()) - 1
    except (TypeError, ValueError):
        return ("no_reference", acc)
    if not 0 <= i < len(arts):
        return ("bad_reference", acc, ref)
    pm = (arts[i].get("pubmed") or {}).get("pubmedId")
    if pm:
        return ("pmid", str(pm))
    title = (arts[i].get("title") or "").strip().lower()[:80]
    return ("title", title) if title else ("index", acc, i)


def resolvable(k) -> bool:
    return k[0] in ("pmid", "title")


def on_rung(x) -> bool:
    return round(float(x), 6) in RUNGS


def dist(ratios) -> dict:
    a = np.array(sorted(ratios))
    if not len(a):
        return {"n": 0}
    rng = np.random.default_rng(SEED)
    boots = [rng.choice(a, len(a), replace=True) for _ in range(2000)]
    return {
        "n": int(len(a)), "median": float(np.percentile(a, 50)), "q1": float(np.percentile(a, 25)),
        "q3": float(np.percentile(a, 75)), "p10": float(np.percentile(a, 10)), "p90": float(np.percentile(a, 90)),
        "median_ci95": [float(np.percentile([np.median(b) for b in boots], 2.5)),
                        float(np.percentile([np.median(b) for b in boots], 97.5))],
        "share_gt_2x": float((a > 2).mean()), "share_gt_4x": float((a > 4).mean()),
        "share_gt_10x": float((a > 10).mean()), "share_below_1x": float((a < 1).mean()),
        "share_within_2fold_either_way": float(((a >= 0.5) & (a <= 2)).mean()),
    }


def main() -> None:
    from .recompute_orgmap import patch
    patch()
    require_fixed_map(__name__)
    from ..conflict import axes
    from ..conflict import typed_conflicts as tc
    from ..conflict.dramp_evidence import parse as dramp_parse
    from ..conflict.organism import normalise
    from .ampbench_bound_scan import to_um
    from .hard_case_sheet import load_primary
    from .silent_resolution import parse_conc

    unit_keyed = defaultdict(set)
    empty_key, empty_records = defaultdict(list), set()
    pairs = defaultdict(list)         # (seq, species) -> [(kind, native, unit, µM|None, study)]
    study_types = Counter()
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
            acc = rec.get("dbaaspId") or rec.get("id")
            arts = rec.get("articles") or []
            for a in rec.get("targetActivities") or []:
                if (a.get("activityMeasureGroup") or {}).get("name") != "MIC":
                    continue
                sp = (a.get("targetSpecies") or {}).get("name")
                if axes.target_axis(sp) != "antibacterial":
                    continue
                o = normalise(sp)
                if o.rank != "species":
                    continue
                kind, vals = parse_conc(a.get("concentration"))
                if not kind:
                    continue
                unit = (a.get("unit") or {}).get("name")
                unit_keyed[(seq, o.canonical, unit)].add(kind)
                if not seq:
                    # A multimer record has no top-level `sequence`. Keyed on "" every multimer's rows
                    # for a species land in ONE phantom pair that joins to nothing and pools different
                    # peptides. Set aside here and counted; `unit_keyed` keeps them so that the
                    # silent_resolution anchor (which still carries them) is reproduced.
                    empty_key[o.canonical].append(kind)
                    empty_records.add(acc)
                    continue
                s = study_key(arts, a.get("reference"), acc)
                study_types[s[0]] += 1
                pairs[(seq, o.canonical)].append((kind, vals[0], unit, to_um(vals[0], unit, seq), s))

    joinable = {k: v for k, v in unit_keyed.items() if k[0]}
    c_unit = Counter("all_bounds" if k == {"bound_gt"} else "has_value" for k in unit_keyed.values())
    c_unit_joinable = Counter("all_bounds" if k == {"bound_gt"} else "has_value" for k in joinable.values())
    ref = json.loads((OUT / "silent_resolution.json").read_text(encoding="utf-8"))["rule2_bounds_as_measurements"]
    # silent_resolution (corrected 2026-12-13) no longer keys multimer records on an empty sequence; the
    # joinable unit-keyed counts here must equal its counts. The with-empty-key counts are kept for the record.
    assert len(joinable) == ref["dbaasp_mic_species_pairs"] == 75361, len(joinable)
    assert c_unit_joinable["all_bounds"] == ref["by_class"]["all_bounds"] == 16043, c_unit_joinable
    assert len(unit_keyed) == 75496 and c_unit["all_bounds"] == 16053, (len(unit_keyed), c_unit)

    empty_pure = sum(1 for ks in empty_key.values()
                     if "bound_gt" in ks and not set(ks) & {"value", "range", "bound_lt"})
    allrows = [r for rows in pairs.values() for r in rows]
    unconv = [r for r in allrows if r[3] is None]

    pure, coex = [], []
    for key, rows in pairs.items():
        kinds = {r[0] for r in rows}
        if "bound_gt" not in kinds:
            continue
        (coex if kinds & {"value", "range", "bound_lt"} else pure).append(key)

    # ---- (B) inter-study disagreement ----
    reasons = Counter()
    diff_ratio, diff_ratio_smallest, rowlevel, same_ratio = [], [], [], []
    qualify_all = lost = 0
    lost_units = Counter()
    used_bounds_native, used_values_native = [], []
    for key in coex:
        rows = pairs[key]
        bounds = [r for r in rows if r[0] == "bound_gt" and resolvable(r[4])]
        exact = [r for r in rows if r[0] == "value" and resolvable(r[4])]
        if not bounds:
            reasons["no_bound_with_a_resolvable_study"] += 1
            continue
        if not exact:
            reasons["no_exact_value_with_a_resolvable_study"] += 1
            continue
        diff = [(b, v) for b in bounds for v in exact if b[4] != v[4]]
        if not diff:
            # same study only: bound and value from one article. Reported separately, never pooled.
            same = [(b, v) for b in bounds for v in exact if b[3] and v[3]]
            if same:
                bmax = max(b[3] for b, _ in same)
                same_ratio.append(st.median(v[3] for b, v in same if b[3] == bmax) / bmax)
            reasons["bound_and_values_all_from_the_same_study"] += 1
            continue
        qualify_all += 1
        conv = [(b, v) for b, v in diff if b[3] and v[3]]
        if not conv:
            lost += 1
            for b, v in diff:
                lost_units[f"bound {b[2]} / value {v[2]}"] += 1
            continue
        bmax = max(b[3] for b, _ in conv)
        diff_ratio.append(st.median(v[3] for b, v in conv if b[3] == bmax) / bmax)
        bmin = min(b[3] for b, _ in conv)
        diff_ratio_smallest.append(st.median(v[3] for b, v in conv if b[3] == bmin) / bmin)
        for b, v in conv:
            rowlevel.append(v[3] / b[3])
        for b in {id(b): b for b, _ in conv}.values():
            used_bounds_native.append((b[1], b[2]))
        for v in {id(v): v for _, v in conv}.values():
            used_values_native.append((v[1], v[2]))

    def rung_share(items):
        by = defaultdict(lambda: [0, 0])
        for x, u in items:
            by[u or "none"][0] += on_rung(x)
            by[u or "none"][1] += 1
        tot = (sum(a for a, _ in by.values()), sum(b for _, b in by.values()))
        return {"all_units": {"on_rung": tot[0], "n": tot[1], "share": tot[0] / tot[1] if tot[1] else None},
                "by_unit": {u: {"on_rung": a, "n": b, "share": a / b} for u, (a, b) in by.items() if b >= 30}}

    all_bounds_native = [(r[1], r[2]) for r in allrows if r[0] == "bound_gt"]
    all_values_native = [(r[1], r[2]) for r in allrows if r[0] == "value"]

    # ---- (A) pure-bound pairs with no exact value anywhere ----
    dbamp_exact = set()
    for seq, items in tc.assertions_dbamp().items():
        for x in items:
            m = x.measurement
            if x.grade == "measurement" and m and not m[1] and "<" not in x.evidence and m[0].startswith("MIC"):
                dbamp_exact.add((seq, x.organism.canonical))
    dramp_exact = set()
    for rec in load_primary():
        for e in dramp_parse(rec["target_organism_raw"]):
            if e.kingdom == "antibacterial" and any(m.kind == "value" for m in e.measurements):
                o = normalise(e.organism)
                if o.rank == "species":
                    dramp_exact.add((rec["sequence"], o.canonical))
    ps = set(pure)
    in_dbamp, in_dramp = ps & dbamp_exact, ps & dramp_exact
    anywhere = in_dbamp | in_dramp

    out = {
        "population": "DBAASP MIC rows on antibacterial targets resolved to species (V4 snapshot, fixed organism map)",
        "anchor": {"unit_keyed_pairs": len(unit_keyed), "unit_keyed_all_bound": c_unit["all_bounds"],
                   "reproduces": "silent_resolution.json: 75,361 pairs, 16,043 all-bound (joinable; the first version of both "
                                 "artefacts keyed multimer records on an empty sequence: 75,496 / 16,053)",
                   "unit_keyed_pairs_joinable": len(joinable),
                   "unit_keyed_all_bound_joinable": c_unit_joinable["all_bounds"]},
        "excluded_empty_sequence_key": {
            "what": "DBAASP records with no top-level `sequence` (multimers); their MIC rows were keyed on the "
                    "empty string by the first version of this producer",
            "records_with_a_qualifying_row": len(empty_records),
            "species_pairs_keyed_on_empty": len(empty_key), "of_which_pure_bound": empty_pure,
            "first_version_totals": {"pairs": 74162, "pure_bound": 15845},
            "corrected_totals": {"pairs": len(pairs), "pure_bound": len(pure)}},
        "classification_basis": "ALL rows, whatever their unit (the first run classified on convertible rows only)",
        "peptide_organism_pairs": {"total": len(pairs), "pure_bound": len(pure), "coexisting_with_a_bound": len(coex),
                                   "rows": len(allrows), "rows_not_convertible_to_uM": len(unconv),
                                   "unconvertible_by_unit": dict(Counter(str(r[2]) for r in unconv).most_common(12))},
        "A_pure_bound_pairs_with_no_exact_value_anywhere": {
            "pure_bound_pairs": len(pure), "exact_value_in_dbamp": len(in_dbamp),
            "exact_value_in_dramp": len(in_dramp), "exact_value_in_either": len(anywhere),
            "no_exact_value_anywhere_in_the_snapshot": len(pure) - len(anywhere),
            "share": (len(pure) - len(anywhere)) / len(pure),
            "caveat": "matched on sequence as written and canonical species; a sequence written "
                      "differently in another database is missed, so the count and share are UPPER bounds",
            "also_exact_within_dbaasp_itself": "none by construction: a pure-bound pair has no exact DBAASP row",
        },
        "B_inter_study_disagreement": {
            "NOT": "bound error. Pairs enter only when a bound and an exact value from different studies exist: "
                   "selected for disagreement, and pairs where all studies found nothing are structurally excluded.",
            "study_identity_of_all_rows": dict(study_types),
            "qualifying_ignoring_conversion": qualify_all,
            "qualifying_with_a_ratio": len(diff_ratio),
            "lost_to_conversion": {"pairs": lost, "bound/value unit combinations": dict(lost_units.most_common(10))},
            "excluded_by_reason": dict(reasons),
            "ratio_exact_over_bound_different_studies": {"primary_largest_bound": dist(diff_ratio),
                                                         "sensitivity_smallest_bound": dist(diff_ratio_smallest),
                                                         "sensitivity_every_combination_row_level": dist(rowlevel)},
            "same_study_pairs_reported_separately": dist(same_ratio),
        },
        "two_fold_series_test": {
            "rungs": "powers of two 0.0625..8192 in the native unit",
            "all_bound_rows": rung_share(all_bounds_native),
            "all_exact_value_rows": rung_share(all_values_native),
            "bounds_in_qualifying_pairs": rung_share(used_bounds_native),
            "values_in_qualifying_pairs": rung_share(used_values_native),
        },
        "direction_observation_unclaimed": "exact values from other studies lie below the bound in most qualifying "
                                           "pairs; recorded, not built on (selection effect above)",
    }
    with atomic_open(OUT / "inter_study_disagreement.json") as fh:
        json.dump(stamped(out), fh, indent=2, ensure_ascii=False)
    print(json.dumps(out, indent=1))
    print("-> inter_study_disagreement.json")


if __name__ == "__main__":
    main()
