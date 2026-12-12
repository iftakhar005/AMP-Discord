"""Does AMPBench-MT keep censored DBAASP bounds as numeric targets?

AMPBench-MT's release (the `Anoynoumous0501/AMPBench-MT-Review` copy of the
benchmark whose public URL is `ZihengZhou06/AMPBench-MT`, which returns 401) is
data tables only: no construction code exists in it, so "from its code" has to
mean "from its released tables". Its documented rule is that MIC rows aggregate
*exact* records (`n_exact_records`), summarised by the median pMIC, with
mass-concentration units converted by "estimated molecular weight for an
unmodified peptide". Nothing in the table flags a bound.

This tests the rule against our DBAASP snapshot instead of trusting it. The join
is (sequence, canonical species): AMPBench-MT's `source_ids` carry record hashes,
not DBAASP ids. Three tests, all restricted to rows whose ONLY named source is
DBAASP and whose `n_sources` is 1, so that no other database could be the origin
of the target:

  retention   For pairs where DBAASP holds values and bounds together, is
              `n_exact_records` the number of DBAASP value rows, or of all rows?
              The first means bounds are excluded, the second that they are kept.
  direct      For pairs where DBAASP holds ONLY bounds: do any such pairs appear
              in the table, and does `pmic_median` equal the bound's pMIC?
  control     The same agreement test on pairs with real values, so a failure to
              match on bounds cannot be blamed on the test being unable to match.

pMIC = 6 - log10(MIC in µM). A µg/ml value is converted with our average-mass
weight (theirs is an unpublished estimate), so agreement is judged within 0.05
log10 units (12%); the control shows what that tolerance achieves on real values.

    .venv\\Scripts\\python.exe -m src.validate.ampbench_bound_scan <mic_regression/all.csv>
"""

from __future__ import annotations

import csv
import json
import math
import statistics as st
import sys
from collections import Counter, defaultdict
from pathlib import Path

from ..conflict.organism import normalise
from ..utils.atomic import atomic_open
from ..utils.config import resolve_path
from ..utils.provenance import stamped
from .qmap_label_audit import mw
from .silent_resolution import parse_conc

RAW = resolve_path("raw")
OUT = resolve_path("tables") / "ref3_orgmap"
TOL = 0.05                       # log10 units
VALUE_KINDS = ("value", "range", "bound_lt")


def to_um(x: float, unit: str | None, seq: str):
    u = (unit or "").replace("μ", "µ")
    if u == "µM":
        return x
    if u == "nM":
        return x / 1000
    if u == "mM":
        return x * 1000
    if u == "µg/ml":
        m = mw(seq)
        return x * 1000 / m if m else None
    return None


def pmic(um: float) -> float:
    return 6 - math.log10(um)


def dbaasp_pairs() -> dict:
    """(UPPER sequence, canonical species) -> list of (kind, first value, unit)."""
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
            seq = str(rec.get("sequence") or "").strip().upper()
            for a in rec.get("targetActivities") or []:
                if (a.get("activityMeasureGroup") or {}).get("name") != "MIC":
                    continue
                o = normalise((a.get("targetSpecies") or {}).get("name"))
                if o.rank != "species":
                    continue
                kind, vals = parse_conc(a.get("concentration"))
                if kind:
                    pairs[(seq, o.canonical)].append((kind, vals[0], (a.get("unit") or {}).get("name")))
    return pairs


def pair_class(rows) -> str:
    kinds = {k for k, _, _ in rows}
    has_b, has_v = "bound_gt" in kinds, bool(kinds & set(VALUE_KINDS))
    return "pure_bound" if has_b and not has_v else "coexisting" if has_b else "values_only"


def pmic_list(seq, rows, kinds):
    out = []
    for k, x, u in rows:
        if k in kinds:
            um = to_um(x, u, seq)
            if um and um > 0:
                out.append(pmic(um))
    return out


def main() -> None:
    path = Path(sys.argv[1])
    ab = list(csv.DictReader(open(path, encoding="utf-8")))
    canon_cache = {}

    def canon(s):
        if s not in canon_cache:
            o = normalise(s)
            canon_cache[s] = o.canonical if o.rank == "species" else None
        return canon_cache[s]

    pairs = dbaasp_pairs()
    sole = [r for r in ab if r["source_databases_public"] == "DBAASP" and int(r["n_sources"]) == 1]
    out = {"table_rows": len(ab), "rows_naming_dbaasp": sum("DBAASP" in r["source_databases_public"] for r in ab),
           "sole_dbaasp_rows": len(sole)}

    by_class = Counter()
    ret, direct, control, units_direct = Counter(), [], [], Counter()
    coex_detail = []
    for r in sole:
        key = (r["sequence"].upper(), canon(r["species"]))
        rows = pairs.get(key)
        if not rows:
            by_class["no_dbaasp_mic_pair"] += 1
            continue
        cls = pair_class(rows)
        by_class[cls] += 1
        n_ex, med = int(r["n_exact_records"]), float(r["pmic_median"])
        n_val = sum(1 for k, _, _ in rows if k in VALUE_KINDS)
        n_all = len(rows)
        if cls == "coexisting":
            ret["coexisting_pairs"] += 1
            ret["n_exact_equals_value_rows"] += (n_ex == n_val)
            ret["n_exact_equals_all_rows"] += (n_ex == n_all)
            ret["n_exact_equals_both"] += (n_ex == n_val == n_all)
            pv, pa = pmic_list(key[0], rows, ("value",)), pmic_list(key[0], rows, ("value", "bound_gt"))
            if pv and pa:
                dv, da = abs(st.median(pv) - med), abs(st.median(pa) - med)
                ret["median_matches_values_only"] += dv <= TOL
                ret["median_matches_with_bounds"] += da <= TOL
                ret["median_matches_only_with_bounds"] += (da <= TOL < dv)
                ret["median_matches_only_values"] += (dv <= TOL < da)
                ret["comparable"] += 1
        elif cls == "pure_bound":
            vals = pmic_list(key[0], rows, ("bound_gt",))
            if vals:
                d = abs(st.median(vals) - med)
                direct.append({"sequence": key[0], "species": key[1], "pmic_median": med,
                               "bound_pmic": st.median(vals), "abs_diff": d, "n_exact_records": n_ex,
                               "dbaasp_bound_rows": n_all, "units": sorted({u for _, _, u in rows}),
                               "bounds": [x for _, x, _ in rows], "matches_bound": d <= TOL})
        else:
            vals = pmic_list(key[0], rows, ("value",))
            if vals:
                control.append(abs(st.median(vals) - med) <= TOL)
    out["sole_dbaasp_rows_by_dbaasp_pair_class"] = dict(by_class)
    out["retention_test_coexisting_pairs"] = dict(ret)
    out["control_values_only"] = {"n": len(control), "within_tolerance": sum(control),
                                  "rate": (sum(control) / len(control)) if control else None}
    out["direct_test_pure_bound_pairs"] = {
        "n_rows_in_table": len(direct),
        "n_where_pmic_equals_the_bound": sum(d["matches_bound"] for d in direct),
        "rows": direct[:40], "tolerance_log10": TOL}
    out["tolerance_log10"] = TOL
    # the same pure-bound question over EVERY row naming DBAASP, not only the sole-source ones
    anyb = Counter()
    for r in ab:
        if "DBAASP" not in r["source_databases_public"]:
            continue
        rows = pairs.get((r["sequence"].upper(), canon(r["species"])))
        if rows and pair_class(rows) == "pure_bound":
            anyb["rows_naming_dbaasp_whose_dbaasp_pair_is_pure_bound"] += 1
            anyb["of_which_sole_source"] += (r["source_databases_public"] == "DBAASP" and int(r["n_sources"]) == 1)
    out["any_row_on_a_pure_bound_dbaasp_pair"] = dict(anyb)

    # A second path: another source could have stored DBAASP's bound as a number. For every
    # row on a DBAASP pure-bound pair, does the target equal the bound's pMIC, against a
    # null that shuffles the targets among those rows?
    import numpy as np
    pb, pb_meta, cond_rows = [], [], []
    for r in ab:
        # every row on a DBAASP pure-bound pair, whichever sources it names: a row that does
        # not name DBAASP at all can still carry DBAASP's bound if another source copied it
        key = (r["sequence"].upper(), canon(r["species"]))
        rows = pairs.get(key)
        if rows and pair_class(rows) == "pure_bound":
            vals = pmic_list(key[0], rows, ("bound_gt",))
            if vals:
                pb.append((float(r["pmic_median"]), st.median(vals), r["source_databases_public"],
                           sorted({u for _, _, u in rows})))
                cond_rows.append({"seq": key[0], "x": rows[0][1], "unit": rows[0][2], "pmic": float(r["pmic_median"]),
                                  "n_exact": int(r["n_exact_records"]), "n_dbaasp_rows": len(rows),
                                  "bound_pmic": st.median(vals), "sources": r["source_databases_public"]})
                pb_meta.append({"n_exact": int(r["n_exact_records"]), "n_sources": int(r["n_sources"]),
                                "dbaasp_bound_rows": len(rows),
                                "dbaasp_ids_in_source_ids": r["source_ids"].count("DBAASP:"),
                                "grampa_ids_in_source_ids": r["source_ids"].count("GRAMPA:")})
    med = np.array([a for a, _, _, _ in pb])
    bnd = np.array([b for _, b, _, _ in pb])
    hit = np.abs(med - bnd) <= TOL
    rng = np.random.default_rng(20261213)
    null = [float((np.abs(rng.permutation(med) - bnd) <= TOL).mean()) for _ in range(2000)]
    out["second_path_any_source_on_pure_bound_pairs"] = {
        "n_rows": len(pb), "n_target_equals_bound": int(hit.sum()), "rate": float(hit.mean()),
        "null_rate_mean": float(np.mean(null)), "null_rate_p97.5": float(np.percentile(null, 97.5)),
        "null_rate_max": float(np.max(null)), "draws": 2000, "seed": 20261213,
        "tolerance_log10": TOL,
        "matching_rows_by_sources": dict(Counter(s for (_, _, s, _), h in zip(pb, hit) if h).most_common(8)),
        "matching_rows_by_dbaasp_native_units": dict(Counter("+".join(u) for (_, _, _, u), h in zip(pb, hit) if h)),
        "all_rows_by_sources": dict(Counter(s for _, _, s, _ in pb).most_common(8)),
    }
    # which source carries it? match rate with and without each named source
    srcs = ["GRAMPA", "DBAASP", "EC-SA 2025 AMP regression collection", "DRAMP 3.0", "CAMPR4",
            "YADAMP", "APD6", "DADP"]
    names = [set(s.split(";")) if s else {"(blank)"} for _, _, s, _ in pb]
    strat = {}
    for s in srcs + ["(blank)"]:
        w = np.array([s in n for n in names])
        strat[s] = {"rows_with": int(w.sum()), "rate_with": float(hit[w].mean()) if w.any() else None,
                    "rows_without": int((~w).sum()),
                    "rate_without": float(hit[~w].mean()) if (~w).any() else None}
    sole = {}
    for s in ("GRAMPA", "DBAASP", "EC-SA 2025 AMP regression collection", "DRAMP 3.0", "CAMPR4"):
        w = np.array([n == {s} for n in names])
        sole[s] = {"rows": int(w.sum()), "rate": float(hit[w].mean()) if w.any() else None}
    # The conditional test run on QMAP. Keep rows whose target IS the bound (within tolerance),
    # that rest on one DBAASP bound row and one exact record, so the target can be nothing but
    # that bound. Then, at one native ceiling X:
    #   ug/ml-native  pMIC = 6 - log10(1000 X / MW) = 3 - log10 X + log10 MW   (affine in log10 MW)
    #   uM-native     pMIC = 6 - log10 X                                       (a constant)
    sel = [c for c, h in zip(cond_rows, hit) if h and c["n_exact"] == 1 and c["n_dbaasp_rows"] == 1]
    cond = {"rows_selected": len(sel),
            "rule": "target within tolerance of the bound, n_exact_records == 1, one DBAASP bound row"}
    for unit, label in (("µg/ml", "ug_per_ml"), ("µM", "uM")):
        us = [c for c in sel if (c["unit"] or "").replace("μ", "µ") == unit]
        cond[label] = {"n": len(us)}
        ceilings = Counter(c["x"] for c in us).most_common(4)
        cond[label]["ceiling_ladder"] = []
        for x, count in ceilings:
            g = [c for c in us if c["x"] == x]
            if unit == "µg/ml":
                lm = np.array([math.log10(mw(c["seq"])) for c in g if mw(c["seq"])])
                pm = np.array([c["pmic"] for c in g if mw(c["seq"])])
                slope, icpt = np.polyfit(lm, pm, 1) if len(g) > 2 else (None, None)
                resid = pm - (3 - math.log10(x) + lm)
                cond[label]["ceiling_ladder"].append({
                    "ceiling": x, "n": len(g), "slope_pmic_on_log10_mw": float(slope),
                    "intercept": float(icpt), "intercept_if_exact_identity": 3 - math.log10(x),
                    "r": float(np.corrcoef(lm, pm)[0, 1]),
                    "residual_vs_identity_mean": float(resid.mean()), "residual_sd": float(resid.std(ddof=1)),
                    "share_within_0.02": float((np.abs(resid) <= 0.02).mean()),
                    "max_abs_residual": float(np.abs(resid).max())})
            else:
                pm = np.array([c["pmic"] for c in g])
                cond[label]["ceiling_ladder"].append({
                    "ceiling": x, "n": len(g), "pmic_expected": 6 - math.log10(x),
                    "pmic_mean": float(pm.mean()), "pmic_sd": float(pm.std(ddof=1)) if len(pm) > 1 else None,
                    "share_within_0.02": float((np.abs(pm - (6 - math.log10(x))) <= 0.02).mean())})
    out["second_path_any_source_on_pure_bound_pairs"]["conditional_test"] = cond
    # The full source-tag breakdown: every distinct tag combination on a DBAASP pure-bound pair,
    # with n, matches, rate and a null that shuffles the targets WITHIN the combination.
    combos = defaultdict(list)
    for (t, b, s, _), h in zip(pb, hit):
        combos[s or "(blank)"].append((t, b, bool(h)))
    tag_table = []
    for s, items in sorted(combos.items(), key=lambda kv: -len(kv[1])):
        t = np.array([i[0] for i in items])
        b = np.array([i[1] for i in items])
        h = np.array([i[2] for i in items])
        row = {"tags": s, "n": len(items), "matches": int(h.sum()), "rate": float(h.mean())}
        if len(items) >= 20:
            nl = [float((np.abs(rng.permutation(t) - b) <= TOL).mean()) for _ in range(2000)]
            row.update({"null_mean": float(np.mean(nl)), "null_p97.5": float(np.percentile(nl, 97.5)),
                        "null_max": float(np.max(nl))})
        else:
            row["null"] = "not computed (n < 20)"
        tag_table.append(row)
    out["second_path_any_source_on_pure_bound_pairs"]["tag_combination_breakdown"] = tag_table
    # Can a GRAMPA-only row sit on a DBAASP pure-bound pair at all? Where DO the GRAMPA-only rows sit?
    g_only = [r for r in ab if r["source_databases_public"] == "GRAMPA"]
    g_cls = Counter()
    for r in g_only:
        rows = pairs.get((r["sequence"].upper(), canon(r["species"])))
        g_cls[pair_class(rows) if rows else "no_dbaasp_mic_pair"] += 1
    out["grampa_only_rows"] = {"n_in_table": len(g_only), "by_dbaasp_pair_class": dict(g_cls),
                               "note": "a GRAMPA-only row cannot sit on a DBAASP pair unless GRAMPA's own "
                                       "provenance for it is not DBAASP"}
    out["second_path_any_source_on_pure_bound_pairs"]["by_named_source"] = strat
    out["second_path_any_source_on_pure_bound_pairs"]["rows_naming_exactly_one_source"] = sole
    # the record-count signature: how many exact records, and how many DBAASP ids sit in source_ids
    m_hit = [m for m, h in zip(pb_meta, hit) if h]
    out["second_path_any_source_on_pure_bound_pairs"]["record_counts_of_matching_rows"] = {
        "n_exact_records_distribution": dict(Counter(m["n_exact"] for m in m_hit)),
        "n_sources_distribution": dict(Counter(m["n_sources"] for m in m_hit)),
        "dbaasp_ids_in_source_ids_distribution": dict(Counter(m["dbaasp_ids_in_source_ids"] for m in m_hit)),
        "grampa_ids_in_source_ids_distribution": dict(Counter(m["grampa_ids_in_source_ids"] for m in m_hit)),
        "dbaasp_bound_rows_distribution": dict(Counter(m["dbaasp_bound_rows"] for m in m_hit)),
    }
    with atomic_open(OUT / "ampbench_bound_scan.json") as fh:
        json.dump(stamped(out), fh, indent=2, ensure_ascii=False)
    print(json.dumps({k: v for k, v in out.items() if k != "direct_test_pure_bound_pairs"}, indent=1)[:3500])
    d = out["direct_test_pure_bound_pairs"]
    print(f"\nDIRECT: {d['n_rows_in_table']} sole-DBAASP rows sit on DBAASP pure-bound pairs; "
          f"{d['n_where_pmic_equals_the_bound']} have pmic_median equal to the bound's pMIC within {TOL}")
    print("-> ampbench_bound_scan.json")


if __name__ == "__main__":
    main()
