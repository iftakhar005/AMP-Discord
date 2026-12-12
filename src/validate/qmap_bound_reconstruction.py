"""Where a `>X` bound becomes QMAP's point label, replayed with QMAP's own code, and
how much the 99% reconstruction match is worth against a null.

QMAP's pipeline is `data/dbaasp/build_dataset.py` over the vendored `dbaasp` package
(QMAP commit 76f251a, MIT; copied unchanged to ../AMP-Discord-ext/qmap_dbaasp with
SHA-256s). Read in full, it does the following to a raw DBAASP activity row:

  parse     `TargetBase.parse_activity(concentration)` turns ">X" into [X, inf).
            The relation is *inside* the `concentration` string: the raw row has no
            relation field. Alongside it the raw row carries a separate numeric
            `activity`, in ug/ml, with the relation already gone (below).
  convert   `TargetBase.convert_to_micromolar`, only when the unit string is exactly
            'µg/ml': 1e3 * value / MW, rounded to 3 significant figures. MW is
            `compute_peptide_weight` (integer residue masses minus 18 each, +18 for
            water, ACT +42, AMD -1) for sequences without X, and RDKit
            `Descriptors.MolWt` of the record's SMILES for sequences with an X.
            A 'µM' row is not touched.
  pool      per peptide and species key (the first two words of the target name):
            a row's finite *minimum* goes into minActs and its finite *maximum*
            into maxActs. A ">X" row has min X and max inf, so it contributes X and
            nothing else.
  consensus (min, max, mean) with the mean taken over an IQR-filtered pool.
            A lone bound therefore becomes the plain value X.

`activity_parser`, which maps [X, inf) to 8X, is defined in dbaasp/utils.py and
called nowhere.

This module replays that on our hashed snapshot (DBAASP V4, QMAP used an earlier
pull) for the 13,528 released labels that qmap_label_audit classes as bound-only,
and then answers: how often is the released label *exactly* what QMAP's code gives
from the raw rows, and what would a chance match rate look like.

    inputs   (project venv)   per bound-only label: native unit, bounds, our MW and
                              conversions, the released triple, the audit's own
                              match decision. Anchored to the committed audit counts.
    replay   (ext venv)       QMAP's Peptide/Target/consensus on the raw rows, the
                              20-record table, and the nulls.

    .venv\\Scripts\\python.exe -m src.validate.qmap_bound_reconstruction inputs
    ..\\AMP-Discord-ext\\venv\\Scripts\\python.exe -m src.validate.qmap_bound_reconstruction replay

Tolerance: a label "matches" a candidate x when |label / x - 1| <= 0.05, exactly as
qmap_label_audit.py coded it (relative to the candidate), against the candidates
{each bound converted to µM with our average-mass MW} plus their mean.
"""

from __future__ import annotations

import json
import random
import sys
from collections import Counter
from pathlib import Path

from ..utils.atomic import atomic_open
from ..utils.config import REPO_ROOT, resolve_path
from ..utils.provenance import stamped

RAW = resolve_path("raw")
OUT = resolve_path("tables") / "ref3_orgmap"
INTERIM = REPO_ROOT / "data" / "interim"          # git-ignored
INPUTS = INTERIM / "qmap_bound_inputs.json"
EXT = Path(__file__).resolve().parents[2].parent / "AMP-Discord-ext"
SEED = 20261212
TOL = 0.05
DRAWS = 2000
SAMPLE_PER_UNIT = 10


# ----------------------------------------------------------------------- step 1
def inputs() -> None:
    from .qmap_label_audit import classify, load_qmap, load_snapshot, mw, to_um
    q, splits = load_qmap()
    ours = load_snapshot()
    out = []
    for e in q:
        mine = ours.get(e["id"])
        for sp, lab in (e.get("targets") or {}).items():
            if classify(mine, e["sequence"], sp) != "pure_bound":
                continue
            rows = mine[1][sp.lower().strip()]
            xs = [to_um(r[1][0], r[2], e["sequence"]) for r in rows]
            xs = [x for x in xs if x]
            m_ = lab[2] if isinstance(lab, list) and len(lab) >= 3 else None
            cands = (xs + [sum(xs) / len(xs)]) if xs else []
            best = min(abs(m_ / c - 1) for c in cands) if (cands and m_) else None
            units = {(r[2] or "").replace("μ", "µ") for r in rows}
            native = ("uM" if units == {"µM"} else "ug_per_ml" if units == {"µg/ml"}
                      else "mixed" if len(units) > 1 else "other")
            out.append({"id": e["id"], "species": sp, "test": e["id"] in splits,
                        "released": lab, "native_unit": native,
                        "native_bounds": [r[1][0] for r in rows],
                        "native_units": [r[2] for r in rows],
                        "mw_ours": mw(e["sequence"]), "xs_um": xs, "cands": cands,
                        "best_rel_err": best})
    # anchor: the audit's own committed counts must be reproduced before anything else
    audit = json.loads((OUT / "qmap_label_audit.json").read_text(encoding="utf-8"))["counts"]
    n_all = sum(1 for x in out if x["best_rel_err"] is not None and x["best_rel_err"] <= TOL)
    n_test = sum(1 for x in out if x["test"] and x["best_rel_err"] is not None
                 and x["best_rel_err"] <= TOL)
    assert len(out) == audit["pure_bound"] == 13528, (len(out), audit["pure_bound"])
    assert sum(x["test"] for x in out) == audit["test_split|pure_bound"] == 8405
    assert n_all == audit["pure_bound_encoding|label_equals_a_bound_within_5pct"] == 13432, n_all
    assert n_test == audit["test_split|pure_bound_encoding|label_equals_a_bound_within_5pct"] == 8327, n_test
    INTERIM.mkdir(parents=True, exist_ok=True)
    INPUTS.write_text(json.dumps(out), encoding="utf-8")
    print(f"{len(out)} bound-only labels; audit anchor reproduced: "
          f"{n_all}/{len(out)} and {n_test}/{sum(x['test'] for x in out)} within {TOL:.0%} -> {INPUTS}")


# ----------------------------------------------------------------------- step 2
def min_or(values, default=0.):                  # verbatim, data/dbaasp/utils.py
    if len(values) == 0:
        return default
    return min(values)


def max_or(values, default=float("inf")):        # verbatim
    if len(values) == 0:
        return default
    return max(values)


def get_iqr(values):                              # verbatim
    import numpy as np
    q1, q2, q3 = np.percentile(values, [25, 50, 75])
    return q1, q3, q3 - q1


def consensus(minActs, maxActs):
    """data/dbaasp/build_dataset.py, step 2, verbatim."""
    import numpy as np
    min_val, max_val = min_or(minActs), max_or(maxActs)
    if min_val == 0:
        min_val = max_val
    if np.isinf(max_val):
        max_val = min_val
    if len(minActs) + len(maxActs) == 0:
        return None
    all_val = minActs + maxActs
    q1, q3, iqr = get_iqr(all_val)
    valid = [x for x in all_val if q1 - 1.5 * iqr <= x <= q3 + 1.5 * iqr]
    return (min_val, max_val, sum(valid) / len(valid))


def qmap_mw(pep):
    """The molecular weight convert_to_micromolar uses, by QMAP's own rule."""
    from dbaasp.utils import compute_peptide_weight, compute_smiles_weight
    if "X" in pep.common_sequence.upper():
        mws = [compute_smiles_weight(s) for s in pep.smiles]
        if not mws or any(abs(m - mws[0]) > 1e-4 for m in mws):
            return None
        return mws[0]
    return compute_peptide_weight(pep.common_sequence, pep.nTerminus, pep.cTerminus)


def replay_label(Peptide, Target, rec, species, cache):
    import numpy as np
    try:
        pep = cache.get(rec["id"]) or Peptide(rec)
        cache[rec["id"]] = pep
    except Exception as e:                                       # noqa: BLE001
        return {"status": "peptide_error", "error": type(e).__name__}
    minActs, maxActs, rows = [], [], []
    for t_raw in rec.get("targetActivities") or []:
        if t_raw.get("activityMeasureValue") != "MIC":
            continue
        sp = (t_raw.get("targetSpecies") or {}).get("name")
        if not sp or " ".join(sp.split(" ")[:2]) != species:
            continue
        raw_unit = (t_raw.get("unit") or {}).get("name")
        row = {"concentration": t_raw.get("concentration"), "unit": raw_unit,
               "activity": t_raw.get("activity"), "note": t_raw.get("note"),
               "target": sp, "reference": t_raw.get("reference")}
        try:
            t = Target(t_raw, pep)
        except Exception as e:                                   # noqa: BLE001
            row["error"] = type(e).__name__
            rows.append(row)
            continue
        from dbaasp.target_base import TargetBase
        try:
            native_min = TargetBase.parse_activity(str(t_raw.get("concentration")))[0]
        except Exception:                                        # noqa: BLE001
            native_min = None
        row.update({"qmap_min": t.minActivity, "qmap_max": t.maxActivity, "qmap_unit": t.unit,
                    "converted": (raw_unit is not None and t.unit != raw_unit),
                    "native_min": native_min})
        rows.append(row)
        if t.unit is None:
            continue
        if not np.isnan(t.minActivity) and t.minActivity != 0:
            minActs.append(t.minActivity)
        if not np.isnan(t.maxActivity) and not np.isinf(t.maxActivity):
            maxActs.append(t.maxActivity)
    cons = consensus(minActs, maxActs)
    return {"status": "ok" if cons else "no_value", "consensus": cons, "rows": rows,
            "minActs": minActs, "maxActs": maxActs, "pep": pep}


def fmt(v):
    return "nan" if v is None else (f"{v:.6g}" if isinstance(v, (int, float)) else str(v))


def nulls(inp):
    import numpy as np
    rng = np.random.default_rng(SEED)

    def pad(rows, key):
        k = max((len(x[key]) for x in rows), default=1) or 1
        a = np.full((len(rows), k), np.nan)
        for i, x in enumerate(rows):
            a[i, :len(x[key])] = x[key]
        return a

    def hit(C, L, tol=TOL):
        with np.errstate(divide="ignore", invalid="ignore"):
            err = np.abs(L[:, None] / C - 1)
        err = np.where(np.isnan(err), np.inf, err)
        return err.min(axis=1) <= tol

    out = {}
    for scope, sel in (("all", lambda x: True), ("test", lambda x: x["test"])):
        pop = [x for x in inp if sel(x)]
        classes = {"uM": [x for x in pop if x["native_unit"] == "uM"],
                   "ug_per_ml": [x for x in pop if x["native_unit"] == "ug_per_ml"],
                   "other": [x for x in pop if x["native_unit"] not in ("uM", "ug_per_ml")]}
        obs = {c: int(sum(1 for x in v if x["best_rel_err"] is not None and x["best_rel_err"] <= TOL))
               for c, v in classes.items()}
        # N1: permute the released labels among the labels of the same native-unit class
        arr = {c: (pad(v, "cands"), np.array([x["released"][2] for x in v], float))
               for c, v in classes.items() if v}
        draws = np.zeros((DRAWS, len(arr)), int)
        for d in range(DRAWS):
            for j, (c, (C, L)) in enumerate(arr.items()):
                draws[d, j] = int(hit(C, rng.permutation(L)).sum())
        cls_names = list(arr)
        n = {c: len(classes[c]) for c in cls_names}
        tot = draws.sum(axis=1)
        N = sum(n.values())
        entry = {"n": N, "observed_matches": sum(obs.values()),
                 "observed_rate": sum(obs.values()) / N,
                 "N1_label_permutation": {
                     "draws": DRAWS, "seed": SEED, "tolerance": TOL,
                     "null_rate_mean": float(tot.mean() / N),
                     "null_rate_p2.5": float(np.percentile(tot, 2.5) / N),
                     "null_rate_p97.5": float(np.percentile(tot, 97.5) / N),
                     "null_rate_max": float(tot.max() / N),
                     "draws_at_or_above_observed": int((tot >= sum(obs.values())).sum()),
                     "per_class": {c: {"n": n[c], "observed_rate": obs[c] / n[c],
                                       "null_rate_mean": float(draws[:, j].mean() / n[c]),
                                       "null_rate_p97.5": float(np.percentile(draws[:, j], 97.5) / n[c]),
                                       "null_rate_max": float(draws[:, j].max() / n[c])}
                                   for j, c in enumerate(cls_names)}}}
        # N3: free per-peptide molecular weight, ug/ml-native only (no MW enters uM-native)
        ug = [x for x in classes["ug_per_ml"] if x["mw_ours"]]
        if ug:
            X = pad(ug, "native_bounds")
            L = np.array([x["released"][2] for x in ug], float)
            mwv = np.array([x["mw_ours"] for x in ug], float)
            rates = []
            for _ in range(DRAWS):
                xs = 1e3 * X / rng.permutation(mwv)[:, None]
                C = np.concatenate([xs, np.nanmean(xs, axis=1)[:, None]], axis=1)
                rates.append(hit(C, L).mean())
            own = np.concatenate([1e3 * X / mwv[:, None],
                                  np.nanmean(1e3 * X / mwv[:, None], axis=1)[:, None]], axis=1)
            entry["N3_free_molecular_weight_ug_per_ml_only"] = {
                "n": len(ug), "observed_rate_with_own_mw": float(hit(own, L).mean()),
                "null_rate_mean": float(np.mean(rates)),
                "null_rate_p97.5": float(np.percentile(rates, 97.5)),
                "null_rate_max": float(np.max(rates))}
        out[scope] = entry
    # the doubling-series figure: fraction of the log2 axis within +-5% of a power of two
    import math
    out["doubling_series_chance_at_5pct"] = 2 * math.log2(1 + TOL)
    return out


def replay() -> None:
    import numpy as np
    sys.path.insert(0, str(EXT / "qmap_dbaasp"))
    from dbaasp.peptide import Peptide
    from dbaasp.target import Target
    inp = json.loads(INPUTS.read_text(encoding="utf-8"))
    need = {x["id"] for x in inp}
    recs = {}
    with open(RAW / "dbaasp" / "peptides_detail.jsonl", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if line:
                try:
                    r = json.loads(line)
                except json.JSONDecodeError:
                    continue
                if r.get("id") in need:
                    recs[r["id"]] = r
    cache, status = {}, Counter()
    per = []
    for x in inp:
        rp = replay_label(Peptide, Target, recs[x["id"]], x["species"], cache) if x["id"] in recs \
            else {"status": "no_record"}
        c, rel = rp.get("consensus"), None
        if c is not None:
            rel = abs(c[2] / x["released"][2] - 1)
        status["exact" if rel is not None and rel < 1e-9 else
               "within_1pct" if rel is not None and rel < 0.01 else
               "differs" if rel is not None else rp["status"]] += 1
        per.append((x, rp, rel))

    by = {}
    for scope, sel in (("all", lambda x: True), ("test", lambda x: x["test"])):
        sub = [(x, rp, rel) for x, rp, rel in per if sel(x)]
        cnt = Counter("exact" if rel is not None and rel < 1e-9 else
                      "within_1pct" if rel is not None and rel < 0.01 else
                      "differs" if rel is not None else rp["status"] for x, rp, rel in sub)
        cls = {}
        for u in ("uM", "ug_per_ml", "mixed", "other"):
            s = [(x, rp, rel) for x, rp, rel in sub if x["native_unit"] == u]
            if s:
                cls[u] = {"n": len(s), "exact": sum(1 for _, _, r in s if r is not None and r < 1e-9),
                          "exact_rate": sum(1 for _, _, r in s if r is not None and r < 1e-9) / len(s)}
        by[scope] = {"n": len(sub), "status": dict(cnt),
                     "exact_rate": cnt["exact"] / len(sub), "by_native_unit": cls}

    # unit handling over every pooled row of the replayed labels
    units = Counter()
    for _, rp, _ in per:
        for r in rp.get("rows", []):
            units[(r["unit"], r.get("qmap_unit"), r.get("converted"))] += 1

    # the labels whose replay is NOT exact, by name
    differing = []
    for x, rp, rel in per:
        if rel is not None and rel >= 1e-9:
            differing.append({"dbaasp_id": recs[x["id"]].get("dbaaspId"), "peptide_id": x["id"],
                              "species_key": x["species"], "test": x["test"],
                              "native_unit": x["native_unit"], "released": x["released"],
                              "replayed": rp["consensus"], "relative_difference": rel,
                              "rows": [{k: r.get(k) for k in ("concentration", "unit", "activity", "qmap_min")}
                                       for r in rp["rows"]],
                              "sequence_has_X": "X" in recs[x["id"]]["sequence"].upper()})

    # DBAASP's own raw `activity` field: what unit is it in, and does it keep the relation?
    act = {"ug_per_ml_rows": [], "uM_rows": []}
    for x, rp, _ in per:
        for r in rp.get("rows", []):
            a, nm = r.get("activity"), r.get("native_min")
            if not a or not nm or not np.isfinite(nm) or nm <= 0:
                continue
            if r["unit"] == "µg/ml":
                act["ug_per_ml_rows"].append(a / nm)
            elif r["unit"] == "µM" and x["mw_ours"]:
                act["uM_rows"].append(a / (nm * x["mw_ours"] / 1e3))
    activity_field = {}
    for k, v in act.items():
        if v:
            a = np.array(v)
            activity_field[k] = {"n": len(v), "median_ratio": float(np.median(a)),
                                 "share_within_1e-6_of_1": float((np.abs(a - 1) < 1e-6).mean()),
                                 "share_within_5pct_of_1": float((np.abs(a - 1) < 0.05).mean())}
    activity_field["meaning"] = ("ratio of the raw `activity` to the row's own concentration (ug/ml rows) "
                                 "or to concentration x MW / 1000 (uM rows), over the pooled rows of the "
                                 "bound-only labels, every one of which is a `>` row")

    # exact-match null: shuffle labels within native-unit class, test equality with the replay
    rng = np.random.default_rng(SEED)
    exact_null = {}
    for u in ("uM", "ug_per_ml"):
        s = [(x, rp) for x, rp, _ in per if x["native_unit"] == u and rp.get("consensus")]
        pred = np.array([rp["consensus"][2] for _, rp in s])
        L = np.array([x["released"][2] for x, _ in s])
        obs = float((np.abs(L / pred - 1) < 1e-9).mean())
        rates = [float((np.abs(rng.permutation(L) / pred - 1) < 1e-9).mean()) for _ in range(DRAWS)]
        exact_null[u] = {"n": len(s), "observed_exact_rate": obs, "null_mean": float(np.mean(rates)),
                         "null_p97.5": float(np.percentile(rates, 97.5)), "null_max": float(np.max(rates))}

    # ---- the 20-record table: seeded random draw from the test-split bound-only labels
    rnd = random.Random(SEED)
    table = []
    for unit in ("ug_per_ml", "uM"):
        pool = sorted([(x, rp) for x, rp, _ in per if x["test"] and x["native_unit"] == unit
                       and rp.get("consensus")], key=lambda t: (t[0]["id"], t[0]["species"]))
        for x, rp in rnd.sample(pool, SAMPLE_PER_UNIT):
            pep = rp["pep"]
            mwq = None
            try:
                mwq = qmap_mw(pep)
            except Exception:                                   # noqa: BLE001
                pass
            table.append({"native_unit": unit, "dbaasp_id": recs[x["id"]].get("dbaaspId"),
                          "peptide_id": x["id"], "species_key": x["species"],
                          "sequence": recs[x["id"]]["sequence"],
                          "n_term": pep.nTerminus, "c_term": pep.cTerminus,
                          "raw_rows": [{k: r.get(k) for k in ("concentration", "unit", "activity", "note", "target")}
                                       for r in rp["rows"]],
                          "qmap_rows": [{"min": r.get("qmap_min"), "unit_after": r.get("qmap_unit")}
                                        for r in rp["rows"]],
                          "mw_ours_average_mass": x["mw_ours"], "mw_qmap_integer_mass": mwq,
                          "implied_mw_from_label": (1e3 * x["native_bounds"][0] / x["released"][2]
                                                    if unit == "ug_per_ml" and len(x["native_bounds"]) == 1 else None),
                          "minActs": rp["minActs"], "replayed": rp["consensus"],
                          "released": x["released"]})
    md = ["| # | DBAASP id | species key | raw `concentration` | raw `unit` | raw `activity` | rows | seq (len) | MW ours | MW QMAP | QMAP arithmetic | replayed | released |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for i, t in enumerate(table, 1):
        rows = t["raw_rows"]
        conc = " ; ".join(str(r["concentration"]) for r in rows)
        act = " ; ".join(fmt(r["activity"]) for r in rows)
        unit = " ; ".join(sorted({str(r["unit"]) for r in rows}))
        seq = t["sequence"] if len(t["sequence"]) <= 14 else t["sequence"][:12] + ".."
        if t["native_unit"] == "ug_per_ml":
            parts = [f"1e3×{r['concentration'].lstrip('>=≥ ')}/{fmt(t['mw_qmap_integer_mass'])}" for r in rows]
            arith = " ; ".join(parts) + f" -> {', '.join(fmt(v) for v in t['minActs'])}"
        else:
            arith = f"no conversion -> {', '.join(fmt(v) for v in t['minActs'])}"
        if len(rows) > 1:
            arith += f" -> IQR mean {fmt(t['replayed'][2])}"
        md.append(f"| {i} | {t['dbaasp_id']} | {t['species_key']} | {conc} | {unit} | {act} | {len(rows)} | "
                  f"{seq} ({len(t['sequence'])}) | {fmt(t['mw_ours_average_mass'])} | "
                  f"{fmt(t['mw_qmap_integer_mass'])} | {arith} | {fmt(t['replayed'][2])} | {fmt(t['released'][2])} |")
    (OUT / "qmap_bound_records_sample.md").write_text("\n".join(md) + "\n", encoding="utf-8")

    summary = {
        "qmap_code": {"commit": "76f251a1227bd38cedff518f429bc71c44f460e9",
                      "files": "data/dbaasp/dbaasp/*.py, data/dbaasp/build_dataset.py (min_or/max_or/get_iqr copied verbatim)",
                      "vendored_at": "../AMP-Discord-ext/qmap_dbaasp (MANIFEST.sha256)"},
        "replay_vs_released": by, "unit_handling_rows": {f"{a}|{b}|{c}": n for (a, b, c), n in units.most_common()},
        "differing_labels": differing, "raw_activity_field": activity_field,
        "exact_match_null_label_permutation": exact_null,
        "nulls_for_the_5pct_match": nulls(inp),
        "sample_seed": SEED, "sample_rule": f"{SAMPLE_PER_UNIT} per native unit, seeded random draw from test-split bound-only labels",
        "sample": table,
    }
    with atomic_open(OUT / "qmap_bound_reconstruction.json") as fh:
        json.dump(stamped(summary), fh, indent=2, ensure_ascii=False, default=str)
    print(json.dumps({"replay_vs_released": by, "exact_null": exact_null,
                      "nulls": summary["nulls_for_the_5pct_match"]}, indent=1, default=str)[:6000])
    print("-> qmap_bound_reconstruction.json, qmap_bound_records_sample.md")


if __name__ == "__main__":
    {"inputs": inputs, "replay": replay}[sys.argv[1]]()
