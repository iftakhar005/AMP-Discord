"""Two follow-ups on DBAASP bounds (population: DBAASP MIC rows on antibacterial targets
resolved to species, V4 snapshot, fixed organism map; pairs are (sequence, species)).

(1) Dilution-ladder test, split by NATIVE unit. A two-fold assay reports `>X` with X a rung of
    a two-fold series. The earlier mixed test counted powers of two (0.0625..8192) in each row's
    native unit, so it was already unit-keyed; this one reports each unit separately with n, over
    several two-fold families (a * 2^k for a in {1, 1.5625 (100/64), 1.25, 3}, 1% tolerance) and a
    log-uniform baseline, and then repeats it for µg/ml-native rows AFTER conversion to µM. If a
    µg/ml ladder is real, the native rate is high and the converted rate falls to the baseline:
    conversion by molecular weight erases the structure a consumer would use to recognise a
    ceiling.

(2) Same-study pairs. Pairs where DBAASP holds a bound and an exact value, all of them from one
    study (the 2,446 of inter_study_disagreement). For each pair the bound/value combination with
    the largest convertible bound is compared field by field on what the record carries: strain
    (target-species name as written), measurement type (MIC / MIC50 / ...), medium, unit, pH,
    ionic strength, salt, CFU. "No recorded difference" means none of those eight differ.

    .venv\\Scripts\\python.exe -m src.validate.ladder_and_same_study
"""

from __future__ import annotations

import json
import math
import statistics as st
from collections import Counter, defaultdict

import numpy as np

from ..utils.atomic import atomic_open
from ..utils.config import resolve_path
from ..utils.provenance import require_fixed_map, stamped

RAW = resolve_path("raw")
OUT = resolve_path("tables") / "ref3_orgmap"
SEED = 20261218
BASES = {"1": 1.0, "1.5625": 1.5625, "1.25": 1.25, "3": 3.0}
TOL = 0.01
FIELDS = ("strain", "measure", "medium", "unit", "ph", "ionic", "salt", "cfu")


def on_ladder(x: float, base: float) -> bool:
    if not x or x <= 0:
        return False
    k = round(math.log2(x / base))
    return abs(x / (base * 2.0 ** k) - 1) <= TOL


def ladder_row(vals) -> dict:
    n = len(vals)
    if not n:
        return {"n": 0}
    out = {"n": n}
    for name, b in BASES.items():
        out[f"on_{name}_family"] = sum(on_ladder(v, b) for v in vals) / n
    out["on_pure_powers_of_two"] = out["on_1_family"]
    out["on_any_family"] = sum(any(on_ladder(v, b) for b in BASES.values()) for v in vals) / n
    return out


def baseline(rng, lo, hi, n=20000) -> dict:
    v = np.round(np.exp(rng.uniform(math.log(lo), math.log(hi), n)), 2)
    return ladder_row(list(v))


def main() -> None:
    from .recompute_orgmap import patch
    patch()
    require_fixed_map(__name__)
    from ..conflict import axes
    from ..conflict.organism import normalise
    from .ampbench_bound_scan import to_um
    from .inter_study_disagreement import resolvable, study_key
    from .silent_resolution import parse_conc

    pairs = defaultdict(list)
    n_empty_rows = 0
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
                if not seq:
                    # multimer record, no top-level sequence: keyed on "" it would pool different
                    # peptides into one phantom pair (see inter_study_disagreement)
                    n_empty_rows += 1
                    continue
                unit = ((a.get("unit") or {}).get("name") or "").replace("μ", "µ") or None
                pairs[(seq, o.canonical)].append({
                    "kind": kind, "native": vals[0], "unit": unit, "conc": a.get("concentration"), "rid": a.get("id"), "pid": rec.get("dbaaspId"), "pname": rec.get("name"),
                    "mods": json.dumps([rec.get("nTerminus"), rec.get("cTerminus"), len(rec.get("unusualAminoAcids") or []),
                                        (rec.get("synthesisType") or {}).get("name") if isinstance(rec.get("synthesisType"), dict) else rec.get("synthesisType")], sort_keys=True, default=str), "um": to_um(vals[0], unit, seq),
                    "study": study_key(arts, a.get("reference"), acc), "acc": acc,
                    "strain": sp, "measure": a.get("activityMeasureValue"),
                    "medium": (a.get("medium") or {}).get("name"), "ph": a.get("ph"),
                    "ionic": a.get("ionicStrength"), "salt": a.get("saltType"),
                    "cfu": a.get("cfu"), "note": a.get("note")})

    rows = [r for rs in pairs.values() for r in rs]
    pure = {k for k, rs in pairs.items()
            if any(r["kind"] == "bound_gt" for r in rs)
            and not any(r["kind"] in ("value", "range", "bound_lt") for r in rs)}
    rng = np.random.default_rng(SEED)

    # ---------------- (1) ladder by native unit ----------------
    def native(sel, unit):
        return [r["native"] for r in sel if r["unit"] == unit]

    bounds = [r for r in rows if r["kind"] == "bound_gt"]
    values = [r for r in rows if r["kind"] == "value"]
    pure_bounds = [r for k in pure for r in pairs[k] if r["kind"] == "bound_gt"]
    ladder = {"families": {k: f"{v} * 2^k" for k, v in BASES.items()}, "tolerance": TOL,
              "baseline_log_uniform_0.1_to_1000": baseline(rng, 0.1, 1000)}
    for label, sel in (("all_bound_rows", bounds), ("bound_rows_on_pure_bound_pairs", pure_bounds),
                       ("all_exact_value_rows", values)):
        ladder[label] = {
            "native_uM": ladder_row(native(sel, "µM")),
            "native_ug_per_ml": ladder_row(native(sel, "µg/ml")),
            "ug_per_ml_rows_after_conversion_to_uM": ladder_row([r["um"] for r in sel
                                                                 if r["unit"] == "µg/ml" and r["um"]]),
        }

    # ---------------- (2) same-study pairs ----------------
    same, ratios_by = [], defaultdict(list)
    diff_counts, no_diff = Counter(), []
    for key, rs in pairs.items():
        kinds = {r["kind"] for r in rs}
        if "bound_gt" not in kinds or not kinds & {"value", "range", "bound_lt"}:
            continue
        b = [r for r in rs if r["kind"] == "bound_gt" and resolvable(r["study"])]
        v = [r for r in rs if r["kind"] == "value" and resolvable(r["study"])]
        if not b or not v:
            continue
        if any(x["study"] != y["study"] for x in b for y in v):
            continue                                  # a different-study combination exists: not this class
        combos = sorted(((x, y) for x in b for y in v),
                        key=lambda c: -(c[0]["um"] or -1) - 0 * (c[1]["um"] or 0))
        bb, vv = combos[0]
        full = [(x, y) for x in b for y in v if x["um"] and y["um"]
                and all((x[f] or "") == (y[f] or "") for f in FIELDS)]
        full_note = [(x, y) for x, y in full if (x["note"] or "") == (y["note"] or "")]
        diffs = [f for f in FIELDS if (bb[f] or "") != (vv[f] or "")]
        # peptide-entry identity: the pair key is the SEQUENCE, so a bound and a value can come from
        # two DBAASP entries that share a sequence but differ in termini, unusual residues or synthesis
        if bb["pid"] == vv["pid"]:
            entry = "same_entry"
        elif bb["mods"] == vv["mods"]:
            entry = "different_entry_same_modifications"
        else:
            entry = "different_entry_different_modifications"
        ratio = (vv["um"] / bb["um"]) if (bb["um"] and vv["um"]) else None
        same.append({"pair": key, "full": [(y["um"] / x["um"], x["pid"] == y["pid"]) for x, y in full],
                     "full_note": [(y["um"] / x["um"], x["pid"] == y["pid"]) for x, y in full_note],
                     "full_ids": [[x["pid"], x["rid"], y["pid"], y["rid"]] for x, y in full],
                     "diffs": diffs, "entry": entry, "ratio": ratio, "bound": bb, "value": vv,
                     "n_combos": len(combos)})
    for s in same:
        for f in s["diffs"]:
            diff_counts[f] += 1
        stratum = "some_recorded_difference" if s["diffs"] else "no_recorded_difference"
        if s["ratio"] is not None:
            ratios_by[stratum].append(s["ratio"])
            for f in s["diffs"]:
                ratios_by[f"differs_in_{f}"].append(s["ratio"])
    def d(a):
        a = np.array(a)
        return ({"n": 0} if not len(a) else
                {"n": int(len(a)), "median": float(np.median(a)), "q1": float(np.percentile(a, 25)),
                 "q3": float(np.percentile(a, 75)), "share_below_1x": float((a < 1).mean()),
                 "share_gt_2x": float((a > 2).mean())})

    n = len(same)

    def matched(key):
        pr = [s for s in same if s[key]]
        per_pair = [st.median(r for r, _ in s[key]) for s in pr]
        same_entry = [st.median(r for r, e in s[key] if e) for s in pr if any(e for _, e in s[key])]
        return {"pairs": len(pr), "share_of_same_study_pairs": len(pr) / n, "ratio_per_pair": d(per_pair),
                "pairs_with_a_same_entry_combination": len(same_entry), "ratio_same_entry_only": d(same_entry)}
    matched_out = {"all_eight_fields_equal": matched("full"),
                   "all_eight_fields_and_note_equal": matched("full_note")}
    entry_n = Counter(s["entry"] for s in same)
    for s in same:
        if s["ratio"] is not None:
            ratios_by["ENTRY:" + s["entry"]].append(s["ratio"])
            ratios_by["ENTRY:" + s["entry"] + ("|no_recorded_condition_difference" if not s["diffs"] else "|some_recorded_condition_difference")].append(s["ratio"])

    only_one = Counter(s["diffs"][0] for s in same if len(s["diffs"]) == 1)
    sample_idx = rng.choice(n, size=min(14, n), replace=False)
    sample = [{"pair": list(same[i]["pair"]), "differs_in": same[i]["diffs"], "ratio": same[i]["ratio"],
               "bound_record": {k: same[i]["bound"][k] for k in ("native", "unit", *FIELDS, "note")},
               "value_record": {k: same[i]["value"][k] for k in ("native", "unit", *FIELDS, "note")}}
              for i in sorted(sample_idx)]
    nd = [s for s in same if not s["diffs"]]
    nd_sample = [{"pair": list(nd[i]["pair"]), "ratio": nd[i]["ratio"], "n_combos": nd[i]["n_combos"],
                  "bound": {k: nd[i]["bound"][k] for k in ("rid", "conc", "unit", "strain", "medium", "note", "study")},
                  "value": {k: nd[i]["value"][k] for k in ("rid", "conc", "unit", "strain", "medium", "note", "study")}}
                 for i in sorted(rng.choice(len(nd), size=min(14, len(nd)), replace=False))]
    nd_notes = {"with_a_nonempty_note": sum(bool(s["bound"]["note"] or s["value"]["note"]) for s in nd),
                "n": len(nd), "multi_combo_pairs": sum(s["n_combos"] > 1 for s in nd),
                "ratio_is_exact_power_of_two": sum(1 for s in nd if s["ratio"] and round(math.log2(s["ratio"]), 3) == round(math.log2(s["ratio"]))),
                "same_record_id": sum(s["bound"]["rid"] == s["value"]["rid"] for s in nd)}
    out = {
        "population": "DBAASP MIC rows on antibacterial targets resolved to species; pairs = (sequence, species)",
        "excluded_rows_on_an_empty_sequence_key": n_empty_rows,
        "ladder_by_native_unit": ladder,
        "same_study_pairs": {
            "n": n, "pairs_with_a_computable_ratio": sum(s["ratio"] is not None for s in same),
            "fields_compared": list(FIELDS),
            "share_differing_in_field": {f: diff_counts[f] / n for f in FIELDS},
            "bound_and_value_with_every_compared_field_equal": matched_out,
            "fully_matched_pairs": [{"pair": list(s["pair"]), "combos": s["full_ids"]} for s in same if s["full"]],
            "peptide_entry_relation": {k: {"n": v, "share": v / n} for k, v in entry_n.items()},
            "share_with_no_recorded_difference": sum(not s["diffs"] for s in same) / n,
            "share_with_exactly_one_differing_field": sum(len(s["diffs"]) == 1 for s in same) / n,
            "exactly_one_field_which": dict(only_one),
            "ratio_exact_over_bound_by_stratum": {k: d(v) for k, v in sorted(ratios_by.items())},
            "measure_type_pairs_bound_vs_value": dict(Counter(
                f"{s['bound']['measure']} -> {s['value']['measure']}" for s in same).most_common(8)),
            "sample_seed": SEED, "sample": sample,
            "no_recorded_difference_stratum": nd_notes, "no_recorded_difference_sample": nd_sample,
        },
    }
    with atomic_open(OUT / "ladder_and_same_study.json") as fh:
        json.dump(stamped(out), fh, indent=2, ensure_ascii=False)
    print(json.dumps({k: v for k, v in out.items() if k != "same_study_pairs"}, indent=1)[:6000])
    print(json.dumps({k: v for k, v in out["same_study_pairs"].items() if k not in ("sample","no_recorded_difference_sample")}, indent=1)[:1500])
    print("-> ladder_and_same_study.json")


if __name__ == "__main__":
    main()
