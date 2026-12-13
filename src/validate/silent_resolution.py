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
import math
import re
import statistics
from collections import Counter, defaultdict

import numpy as np

from ..conflict import typed_conflicts as tc
from ..conflict.axes import target_axis
from ..conflict.dramp_evidence import parse
from ..conflict.dramp_terms import dramp_activity_states
from ..conflict.organism import normalise
from ..utils.config import resolve_path
from ..utils.provenance import require_fixed_map, stamped
from .hard_case_sheet import load_primary

RAW = resolve_path("raw")
OUT = resolve_path("tables")
CLASSES = ("antibacterial", "antifungal", "antiviral", "antiparasitic")
NUM = re.compile(r"(\d+(?:\.\d+)?)")


def rule1(sources, distinct) -> tuple[dict, list]:
    """Conflicted pairs by what every measurement says, and the same split over
    ALL positives in the union. Returns (report, pair rows for the asymmetry)."""
    meas = defaultdict(Counter)

    def tally(key, state, bound):
        meas[key][state] += 1
        if state == "negative":
            meas[key]["neg_bound" if bound else "neg_point"] += 1

    for db in ("dbaasp", "dbamp"):
        for seq, rows in sources[db].items():
            for a in rows:
                if a.grade == "measurement" and a.activity in CLASSES:
                    tally((seq, a.activity), a.state, bool(a.measurement and a.measurement[1]))
    for rec in load_primary():
        if not any(v == "positive" for v in dramp_activity_states(rec["activity_raw"]).values()):
            continue
        for e in parse(rec["target_organism_raw"]):
            if e.kingdom in CLASSES:
                for m in e.measurements:
                    tally((rec["sequence"], e.kingdom),
                          "positive" if m.kind == "value" else "negative", m.kind != "value")

    def state_of(m):
        return ("no_measurement" if not m else
                "contested" if m["positive"] and m["negative"] else
                "all_measurements_negative" if m["negative"] else "all_measurements_positive")

    pairs = {(c.sequence, c.activity) for c in distinct if c.activity in CLASSES}
    union = {(seq, a.activity) for db in sources for seq, rows in sources[db].items()
             for a in rows if a.state == "positive" and a.activity in CLASSES}
    out, rows, whole = defaultdict(Counter), [], defaultdict(Counter)
    for seq, act in pairs:
        m = meas.get((seq, act), Counter())
        k = state_of(m)
        out[act][k] += 1
        out["all_classes"][k] += 1
        all_neg = k == "all_measurements_negative"
        rows.append({"seq": seq, "act": act, "all_neg": all_neg,
                     "all_neg_point": all_neg and m["neg_point"] > 0,
                     "n": m["positive"] + m["negative"]})
    for seq, act in union:
        m = meas.get((seq, act), Counter())
        k = state_of(m)
        for key in (act, "all_classes"):
            whole[key]["positives_in_union"] += 1
            whole[key][k] += 1
            if k != "no_measurement":
                whole[key]["with_measurement"] += 1
    return ({"conflicted_pairs": {k: dict(v) for k, v in out.items()},
             "all_positives_in_union": {k: dict(v) for k, v in whole.items()}}, rows)


def two_prop(a, n, b, m) -> dict:
    p1, p2 = a / n, b / m
    pool = (a + b) / (n + m)
    z = (p1 - p2) / math.sqrt(pool * (1 - pool) * (1 / n + 1 / m))
    return {"non_bacterial": f"{a}/{n}", "antibacterial": f"{b}/{m}", "p1": p1, "p2": p2,
            "risk_ratio": p1 / p2 if p2 else None, "z": z}


def asymmetry(rows, r1) -> dict:
    """All-negative share, non-bacterial classes vs antibacterial. The unit of
    the z-test is the pair, but one sequence can contribute pairs on several
    classes, so the interval comes from a bootstrap over SEQUENCES."""
    nb = [r for r in rows if r["act"] != "antibacterial"]
    ab = [r for r in rows if r["act"] == "antibacterial"]

    def split(key):
        return (sum(r[key] for r in nb), len(nb), sum(r[key] for r in ab), len(ab))

    res = {"conflicted_pairs": two_prop(*split("all_neg")),
           "conflicted_pairs_requiring_non_bound_negative": two_prop(*split("all_neg_point"))}
    res["per_class"] = {c: {"all_negative": sum(r["all_neg"] for r in rows if r["act"] == c),
                            "n": sum(1 for r in rows if r["act"] == c)} for c in CLASSES}
    res["sequences_in_both_groups"] = len({r["seq"] for r in nb} & {r["seq"] for r in ab})
    u = r1["all_positives_in_union"]
    a = sum(u.get(c, {}).get("all_measurements_negative", 0) for c in CLASSES[1:])
    n = sum(u.get(c, {}).get("positives_in_union", 0) for c in CLASSES[1:])
    res["all_positives_in_union"] = two_prop(
        a, n, u["antibacterial"].get("all_measurements_negative", 0),
        u["antibacterial"]["positives_in_union"])
    seqs = sorted({r["seq"] for r in rows})
    idx = {s: i for i, s in enumerate(seqs)}
    v = np.zeros((len(seqs), 4))
    for r in rows:
        j = 0 if r["act"] != "antibacterial" else 2
        v[idx[r["seq"]], j] += r["all_neg"]
        v[idx[r["seq"]], j + 1] += 1
    rng = np.random.default_rng(20261109)
    draws = v[rng.integers(0, len(seqs), (2000, len(seqs)))].sum(axis=1)
    rr = (draws[:, 0] / draws[:, 1]) / (draws[:, 2] / draws[:, 3])
    res["risk_ratio_95ci_sequence_bootstrap"] = [float(np.percentile(rr, 2.5)),
                                                 float(np.percentile(rr, 97.5))]
    # Fewer measurements leave less room for a positive, so compare like with like.
    strata = {}
    num = den = 0.0
    for name, lo, hi in (("1", 1, 1), ("2", 2, 2), ("3-5", 3, 5), ("6-10", 6, 10), (">10", 11, 10**9)):
        a2 = [r for r in nb if lo <= r["n"] <= hi]
        b2 = [r for r in ab if lo <= r["n"] <= hi]
        x, y = sum(r["all_neg"] for r in a2), sum(r["all_neg"] for r in b2)
        strata[name] = {"non_bacterial": f"{x}/{len(a2)}", "antibacterial": f"{y}/{len(b2)}"}
        t = len(a2) + len(b2)
        if a2 and b2:
            num += x * len(b2) / t
            den += y * len(a2) / t
    res["by_measurement_depth"] = strata
    one_nb = sum(1 for r in nb if r["n"] == 1)
    one_ab = sum(1 for r in ab if r["n"] == 1)
    res["single_measurement_pairs"] = {
        "non_bacterial": f"{one_nb}/{len(nb)}", "antibacterial": f"{one_ab}/{len(ab)}",
        "ratio_of_shares": (one_nb / len(nb)) / (one_ab / len(ab)) if one_ab else None}
    res["mantel_haenszel_risk_ratio_by_depth"] = num / den if den else None
    return res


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


def fold_summary(folds) -> dict:
    return {"n": len(folds),
            "median": statistics.median(folds) if folds else None,
            "within_2_fold": sum(1 for f in folds if f <= 2),
            "within_4_fold": sum(1 for f in folds if f <= 4),
            "over_4_fold": sum(1 for f in folds if f > 4),
            "over_8_fold": sum(1 for f in folds if f > 8)}


def contradiction_folds(groups):
    """(as reported: largest bound / smallest value, closest contradicting pair)."""
    widest, closest = [], []
    for rows in groups.values():
        xs = [v[0] for k, v in rows if k == "bound_gt"]
        vs = [min(v) for k, v in rows if k in ("value", "range", "bound_lt")]
        if not xs or not vs or max(xs) < min(vs) or min(vs) <= 0:
            continue
        widest.append(max(xs) / min(vs))
        closest.append(min(x / v for x in xs for v in vs if x >= v and v > 0))
    return widest, closest


CONDITION_FIELDS = ("medium", "ph", "ionicStrength", "saltType")


def conditions(a) -> tuple:
    """(medium, pH, ionic strength, salt type, inoculum) as recorded, "" if blank."""
    def f(k):
        v = a.get(k)
        v = v.get("name") if isinstance(v, dict) else v
        return str(v).strip() if v not in (None, "", ".") else ""
    return tuple(f(k) for k in CONDITION_FIELDS) + (f("cfu"),)


def condition_partition(row_pairs) -> str:
    """For contradicting (bound, value) rows on one named strain: does any pair
    differ in a condition field recorded on both rows, else in a field recorded
    on one row only, else are the recorded conditions identical?"""
    both, one, inoc = False, False, False
    for b, v in row_pairs:
        cb, cv = b[5], v[5]
        for i in range(len(CONDITION_FIELDS)):
            if cb[i] and cv[i] and cb[i] != cv[i]:
                both = True
            elif bool(cb[i]) != bool(cv[i]):
                one = True
        if cb[4] and cv[4] and cb[4] != cv[4]:
            inoc = True
    if both:
        return "differ_in_a_field_recorded_on_both"
    if one:
        return "differ_only_in_a_field_recorded_on_one"
    return ("same_recorded_conditions_inoculum_differs" if inoc
            else "same_recorded_conditions_and_inoculum")


def attribution(detail) -> dict:
    """Where each species-level bound-vs-value contradiction comes from: one
    article or several, one strain string or several, one DBAASP record or
    several. A pair counts under a heading if ANY of its contradicting
    (bound, value) row pairs qualifies; "only_*" means none does."""
    c = Counter()
    for rows in detail.values():
        xs = [r for r in rows if r[0] == "bound_gt"]
        vs = [r for r in rows if r[0] in ("value", "range", "bound_lt")]
        if not xs or not vs or max(x[1][0] for x in xs) < min(min(v[1]) for v in vs):
            continue
        con = [(b, v) for b in xs for v in vs if b[1][0] >= min(v[1])]
        c["contradictory_pairs"] += 1
        same_art = [(b, v) for b, v in con if b[2] == v[2]]
        c["a_contradiction_within_one_article"] += bool(same_art)
        c["every_contradiction_within_one_article"] += len(same_art) == len(con)
        same_str = [(b, v) for b, v in con if b[3] == v[3]]
        named = [(b, v) for b, v in same_str if len(b[3].split()) > 2]
        c["a_contradiction_on_one_strain_string"] += bool(same_str)
        c["a_contradiction_on_one_named_strain"] += bool(named)
        c["only_across_different_strain_strings"] += not same_str
        c["a_contradiction_within_one_article_and_one_named_strain"] += any(
            b[2] == v[2] and len(b[3].split()) > 2 for b, v in same_str)
        if named:
            c[f"named_strain|{condition_partition(named)}"] += 1
            for b, v in named:
                for i, k in enumerate(CONDITION_FIELDS):
                    if b[5][i] and v[5][i] and b[5][i] != v[5][i]:
                        c[f"named_strain_field_differs_on_some_row_pair|{k}"] += 1
            in_art = [(b, v) for b, v in named if b[2] == v[2]]
            if in_art:
                c[f"named_strain_within_one_article|{condition_partition(in_art)}"] += 1
        c["a_contradiction_within_one_record"] += any(b[4] == v[4] for b, v in con)
        c["only_across_different_records"] += not any(b[4] == v[4] for b, v in con)
    return dict(c)


def rule2(distinct) -> dict:
    pairs = defaultdict(list)
    detail = defaultdict(list)
    by_strain = defaultdict(list)
    by_paper = defaultdict(list)
    empty_rows = 0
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

            def article(ref):
                """The cited article itself (PMID, else title), not the row's
                per-record reference index."""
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
                if kind and not seq:
                    # A multimer record has no top-level `sequence`. Keyed on "" the rows of every
                    # multimer for a species fall into one phantom pair that joins to nothing and
                    # pools different peptides. Set aside and counted, not keyed.
                    empty_rows += 1
                    continue
                if kind:
                    unit = (a.get("unit") or {}).get("name")
                    pairs[(seq, o.canonical, unit)].append((kind, vals))
                    by_strain[(seq, sp, unit)].append((kind, vals))
                    detail[(seq, o.canonical, unit)].append(
                        (kind, vals, article(a.get("reference")), sp.strip(), acc,
                         conditions(a)))
                    by_paper[(seq, o.canonical, unit, a.get("reference"))].append((kind, vals))
    c = Counter()
    for rows in pairs.values():
        kinds = {k for k, _ in rows}
        if kinds == {"bound_gt"}:
            c["all_bounds"] += 1
            continue
        if "bound_gt" in kinds and ({"value", "range", "bound_lt"} & kinds):
            xs = [v[0] for k, v in rows if k == "bound_gt"]
            vs = [min(v) for k, v in rows if k in ("value", "range", "bound_lt")]
            c["mixed_contradictory" if max(xs) >= min(vs) else "mixed_consistent"] += 1
            continue
        c["no_bound"] += 1
    widest, closest = contradiction_folds(pairs)
    st_w, st_c = contradiction_folds(by_strain)
    pa_w, pa_c = contradiction_folds(by_paper)
    type_a = [x for x in distinct if x.kind == "A_same_organism"]
    neg_bound = sum(1 for x in type_a if x.negative_measurement and x.negative_measurement[1])
    return {"dbaasp_mic_species_pairs": len(pairs), "by_class": dict(c),
            "multimer_rows_set_aside_empty_sequence": empty_rows,
            "contradiction_attribution": attribution(detail),
            "contradictory_fold_bound_over_value": fold_summary(widest),
            "fold_sensitivity": {
                "closest_contradicting_pair": fold_summary(closest),
                "same_strain_string_widest": fold_summary(st_w),
                "same_strain_string_closest": fold_summary(st_c),
                "same_paper_widest": fold_summary(pa_w),
                "same_paper_closest": fold_summary(pa_c)},
            "type_a_cells": len(type_a),
            "type_a_negative_side_is_bound": neg_bound}


def main() -> None:
    require_fixed_map(__name__)
    sources = {"dramp": tc.assertions_dramp(), "dbamp": tc.assertions_dbamp(),
               "dbaasp": tc.assertions_dbaasp()}
    seen = {}
    for c in tc.type_conflicts(sources):
        seen.setdefault((c.sequence, c.activity, c.matched_organism, c.negative_measurement), c)
    distinct = list(seen.values())
    r1, pair_rows = rule1(sources, distinct)
    r2 = rule2(distinct)
    asym = asymmetry(pair_rows, r1)

    def rerun(srcs) -> dict:
        d = {}
        for x in tc.type_conflicts(srcs):
            d.setdefault((x.sequence, x.activity, x.matched_organism, x.negative_measurement), x)
        r, rows = rule1(srcs, list(d.values()))
        return asymmetry(rows, r)

    # ref-2 keeps NA-concentration "Not active" rows on every class except
    # antibacterial. Treat them the same way on all classes, in both directions.
    from .type_a_sensitivity import dbaasp_note_rows, with_rows
    extra, _ = dbaasp_note_rows()
    no_notes = dict(sources)
    no_notes["dbaasp"] = {seq: [a for a in rows if not (
        a.activity in CLASSES and a.state == "negative" and not a.measurement
        and ": ? " in a.evidence)] for seq, rows in sources["dbaasp"].items()}
    from .type_a_sensitivity import without_note_rows
    asym["sensitivity_note_rows_removed_on_all_classes"] = rerun(no_notes)
    asym["sensitivity_note_rows_included_on_antibacterial"] = rerun(with_rows(sources, extra))
    asym["sensitivity_ref2_note_filter"] = rerun(without_note_rows(sources))
    print("RULE 1 - positive wins (ESCAPE-style union), sequence x class:")
    for k, v in r1["conflicted_pairs"].items():
        print(f"  {k:<14} {v}")
    print(f"  all positives in the union: {r1['all_positives_in_union']}")
    print(f"  asymmetry: {asym}")
    print("\nRULE 2 - bounds as measurements + mean (QMAP-style), DBAASP MIC pairs:")
    print(f"  {r2['dbaasp_mic_species_pairs']:,} pairs: {r2['by_class']}")
    print(f"  contradictory pairs, fold X/value: {r2['contradictory_fold_bound_over_value']}")
    print(f"  Type A cells whose negative side is a bound: "
          f"{r2['type_a_negative_side_is_bound']} of {r2['type_a_cells']}")
    with open(OUT / "silent_resolution.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({"rule1_positive_wins": r1["conflicted_pairs"],
                           "rule1_all_positives_in_union": r1["all_positives_in_union"],
                           "cross_axis_asymmetry": asym,
                           "rule2_bounds_as_measurements": r2,
                           "sources": "ref-2 classifier, Phase 1 DRAMP"}), fh, indent=2)
    print("-> outputs/tables/silent_resolution.json")


if __name__ == "__main__":
    main()
