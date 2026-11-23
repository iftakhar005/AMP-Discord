"""What the QMAP baseline's reported correlation is actually made of.

Three raw correlations (all / bound-derived / value-derived) establish a
direction and nothing more: both subsets have compressed label variance, so both
are attenuated by construction, and a pooled value above both is what any
mean-difference split produces. This producer replaces that table with
quantities that carry a claim.

1. **Covariance decomposition.** cov(prediction, label) over the pooled test
   split splits exactly into a within-group part and a between-group part, the
   groups being bound-derived and value-derived:
       cov_total = Σ_g w_g · cov_g  +  Σ_g w_g (p̄_g − p̄)(ȳ_g − ȳ)
   The second term's share is the fraction of the reported association that
   comes from separating the two populations rather than from ranking inside
   either.

2. **Partial correlation.** Pearson of prediction against label controlling for
   the binary bound-derived indicator:
       r(p,y|b) = (r_py − r_pb·r_yb) / sqrt((1−r_pb²)(1−r_yb²))
   If this is materially below the published 0.3607, the drop from 0.3607 to it
   is one interpretable figure for the paper.

3. **The molecular-weight test** (the log transform makes a censored µg/ml label
   learnable). QMAP's metric is computed on log10(MIC in µM) — `compute_metrics`
   defaults to log=True and `_regression_metrics` applies np.log10 — and a label
   derived from a fixed bound of X µg/ml is
       log10(X · 1000 / MW) = 3 + log10 X − log10 MW,
   additively separable, with the second term a function of the sequence alone
   that an ESM2 embedding encodes trivially. So within the µg/ml-native
   bound-derived labels a model can score by tracking mass. Reported:
     * corr(prediction, −log10 MW) within µg/ml-native bound-derived labels;
     * the same within µg/ml-native value-derived labels (control);
     * corr(prediction, log10 label) conditioned on the modal native µg/ml
       ceiling — on that subset the label is an exact affine function of
       −log10 MW, so any correlation is mass, not activity;
     * both again for the µM-native bound group, where no MW term enters
       (second control).

Also per group: n, mean and SD of log10 label, mean prediction, and the
bound-group mean expressed in SDs of the value-group label distribution, so the
elevation is quantified rather than described. Correlations carry Fisher-z 95%
intervals; the between-group share carries a bootstrap interval.

*Dependency surface:* this reads only the saved predictions and
`qmap_ecoli_label_classes.json`. Both are independent of the fixed organism map:
`qmap_label_audit` matches species names and bound/value kinds and never asks
what axis an organism belongs to, verified by running it with and without
`recompute_orgmap.patch()` — all 55 count keys identical.

Runs in the re-run environment (scipy):

    ..\\AMP-Discord-ext\\venv\\Scripts\\python.exe -m src.validate.qmap_metric_decomposition
"""

from __future__ import annotations

import csv
import json
import math
from collections import Counter

import numpy as np
from scipy.stats import pearsonr

from ..utils.atomic import atomic_open
from ..utils.config import resolve_path
from ..utils.provenance import stamped

OUT = resolve_path("tables") / "ref3_orgmap"
CLASSES = OUT / "qmap_ecoli_label_classes.json"
PRED = OUT / "qmap_linear_predictions.csv"
VALUE_DERIVED = ("values_only", "coexisting", "bound_and_higher_values")
SEED, BOOT = 20261123, 2000


def fisher(r: float, n: int) -> list:
    """95% interval for a Pearson r, Fisher z."""
    if n < 5 or not np.isfinite(r) or abs(r) >= 1:
        return [None, None]
    z, se = math.atanh(r), 1 / math.sqrt(n - 3)
    return [math.tanh(z - 1.96 * se), math.tanh(z + 1.96 * se)]


def corr(x, y) -> dict:
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if len(x) < 5 or x.std() == 0 or y.std() == 0:
        return {"n": int(len(x)), "r": None, "ci95": [None, None]}
    r = float(pearsonr(x, y).statistic)
    return {"n": int(len(x)), "r": r, "ci95": fisher(r, len(x))}


def decompose(pred, lab_log, bound) -> dict:
    """cov(pred, label) = within + between, groups = bound-derived vs value-derived."""
    n = len(pred)
    p_bar, y_bar = pred.mean(), lab_log.mean()
    total = float(np.cov(pred, lab_log, ddof=0)[0, 1])
    within = between = 0.0
    parts = {}
    for name, m in (("bound_derived", bound), ("value_derived", ~bound)):
        if m.sum() < 2:
            continue
        w = m.sum() / n
        c = float(np.cov(pred[m], lab_log[m], ddof=0)[0, 1])
        within += w * c
        between += w * (pred[m].mean() - p_bar) * (lab_log[m].mean() - y_bar)
        parts[name] = {"n": int(m.sum()), "weight": float(w), "cov_within_group": c}
    return {"cov_total": total, "cov_within": within, "cov_between": between,
            "between_share": (between / total) if total else None,
            "identity_residual": total - (within + between), "groups": parts}


def partial(pred, lab_log, bound) -> dict:
    b = bound.astype(float)
    r_py = float(pearsonr(pred, lab_log).statistic)
    r_pb = float(pearsonr(pred, b).statistic)
    r_yb = float(pearsonr(lab_log, b).statistic)
    den = math.sqrt((1 - r_pb ** 2) * (1 - r_yb ** 2))
    r_part = (r_py - r_pb * r_yb) / den if den else None
    return {"r_prediction_label": r_py, "r_prediction_label_ci95": fisher(r_py, len(pred)),
            "r_prediction_bound_indicator": r_pb,
            "r_prediction_bound_indicator_ci95": fisher(r_pb, len(pred)),
            "r_label_bound_indicator": r_yb,
            "partial_r_controlling_for_bound_indicator": r_part,
            "partial_r_ci95": fisher(r_part, len(pred) - 1) if r_part is not None else [None, None],
            "drop_from_reported": (r_part - r_py) if r_part is not None else None}


def groups(pred, lab_log, bound) -> dict:
    out = {}
    v_sd = lab_log[~bound].std(ddof=1) if (~bound).sum() > 1 else float("nan")
    v_mean = lab_log[~bound].mean() if (~bound).sum() else float("nan")
    for name, m in (("bound_derived", bound), ("value_derived", ~bound)):
        if not m.sum():
            continue
        out[name] = {
            "n": int(m.sum()),
            "label_log10_mean": float(lab_log[m].mean()),
            "label_log10_sd": float(lab_log[m].std(ddof=1)) if m.sum() > 1 else None,
            "prediction_mean": float(pred[m].mean()),
            "prediction_sd": float(pred[m].std(ddof=1)) if m.sum() > 1 else None,
            "pearson": corr(pred[m], lab_log[m]),
        }
    out["bound_mean_in_sds_of_value_group"] = (
        float((lab_log[bound].mean() - v_mean) / v_sd) if bound.sum() and v_sd else None)
    out["value_group_label_log10_sd"] = float(v_sd) if np.isfinite(v_sd) else None
    return out


def mw_test(pred, lab_log, cls, meta, ids) -> dict:
    """Does the model track molecular weight where the label is a function of it?"""
    unit = np.array([(meta.get(i) or {}).get("native_unit") or "" for i in ids])
    mw = np.array([(meta.get(i) or {}).get("mw") or np.nan for i in ids], float)
    neg_log_mw = -np.log10(mw)
    bound = np.array([c == "pure_bound" for c in cls])
    value = np.array([c in VALUE_DERIVED for c in cls])
    out = {}
    for u in ("ug_per_ml", "uM"):
        for gname, g in (("bound_derived", bound), ("value_derived", value)):
            m = (unit == u) & g
            out[f"{u}|{gname}|corr_prediction_vs_neg_log10_mw"] = corr(pred[m], neg_log_mw[m])
        # Conditioned on ONE native ceiling the label is an exact affine function
        # of -log10 MW, so any correlation there is mass tracking. Reported for
        # the four most common ceilings, not just the modal one: if the pattern
        # recurs it is a class of labels, not one lucky cell.
        m = (unit == u) & bound
        # A label is kept for a ceiling only if EVERY bound behind it equals that
        # ceiling. QMAP's label is the mean of the rows it pooled, so a label
        # backed by two different bounds is not an exact function of mass and
        # would blur the identity this test rests on.
        allb = [(meta.get(i) or {}).get("native_bounds") or [] for i in np.array(ids)[m]]
        firsts = [(b[0] if len(set(b)) == 1 else None,) for b in allb]
        vals = [f[0] for f in firsts if f[0] is not None]
        ladder = []
        idx = np.flatnonzero(m)
        for rank, (ceil, count) in enumerate(Counter(vals).most_common(4), start=1):
            sel = np.zeros(len(pred), bool)
            sel[[j for j, f in zip(idx, firsts) if f and f[0] == ceil]] = True
            ladder.append({
                "rank": rank, "native_bound": ceil, "labels_at_it": int(count),
                "corr_prediction_vs_log10_label": corr(pred[sel], lab_log[sel]),
                "corr_prediction_vs_neg_log10_mw": corr(pred[sel], neg_log_mw[sel]),
            })
        out[f"{u}|ceiling_ladder"] = ladder
        if ladder:
            out[f"{u}|modal_ceiling"] = {
                "modal_native_bound": ladder[0]["native_bound"],
                "labels_at_it": ladder[0]["labels_at_it"],
                "corr_prediction_vs_log10_label": ladder[0]["corr_prediction_vs_log10_label"],
                "corr_prediction_vs_neg_log10_mw": ladder[0]["corr_prediction_vs_neg_log10_mw"],
            }
    return out


def main() -> None:
    doc = json.loads(CLASSES.read_text(encoding="utf-8"))
    cls_map, meta = doc["test"], doc.get("meta", {})
    rows = [r for r in csv.DictReader(open(PRED, encoding="utf-8")) if r["variant"] == "train_all"]
    rng = np.random.default_rng(SEED)
    per, pooled = {}, {"pred": [], "lab": [], "bound": [], "cls": [], "ids": []}
    for split in range(5):
        rs = [r for r in rows if int(r["split"]) == split]
        pred = np.array([float(r["pred_log10"]) for r in rs])
        lab = np.log10(np.array([float(r["label_um"]) for r in rs]))
        ids = [r["id"] for r in rs]
        cls = [cls_map[i] for i in ids]
        bound = np.array([c == "pure_bound" for c in cls])
        per[split] = {"groups": groups(pred, lab, bound),
                      "covariance_decomposition": decompose(pred, lab, bound),
                      "partial_correlation": partial(pred, lab, bound),
                      "molecular_weight_test": mw_test(pred, lab, cls, meta, ids)}
        pooled["pred"] += list(pred); pooled["lab"] += list(lab)
        pooled["bound"] += list(bound); pooled["cls"] += cls; pooled["ids"] += ids

    P = np.array(pooled["pred"]); L = np.array(pooled["lab"]); B = np.array(pooled["bound"])
    boot = []
    for _ in range(BOOT):
        i = rng.integers(0, len(P), len(P))
        d = decompose(P[i], L[i], B[i])
        if d["between_share"] is not None:
            boot.append(d["between_share"])
    pooled_out = {
        "note": "splits overlap, so the pooled figure is descriptive; the per-split "
                "values and their intervals are the inferential ones",
        "groups": groups(P, L, B),
        "covariance_decomposition": decompose(P, L, B),
        "between_share_bootstrap_ci95": [float(np.percentile(boot, 2.5)),
                                         float(np.percentile(boot, 97.5))] if boot else None,
        "partial_correlation": partial(P, L, B),
        "molecular_weight_test": mw_test(P, L, pooled["cls"], meta, pooled["ids"]),
    }

    def mean_over(fn):
        return float(np.mean([fn(per[s]) for s in range(5)]))

    summary = {
        "method": "QMAP 'Linear' baseline, E. coli, train_all variant (qmap_linear_rerun)",
        "target": "log10(MIC in uM): QMAP's compute_metrics defaults to log=True",
        "groups": {"bound_derived": "pure_bound", "value_derived": list(VALUE_DERIVED)},
        "mean_over_splits": {
            "between_group_share_of_covariance":
                mean_over(lambda p: p["covariance_decomposition"]["between_share"]),
            "partial_r_controlling_for_bound_indicator":
                mean_over(lambda p: p["partial_correlation"]["partial_r_controlling_for_bound_indicator"]),
            "r_prediction_label":
                mean_over(lambda p: p["partial_correlation"]["r_prediction_label"]),
            "r_prediction_bound_indicator":
                mean_over(lambda p: p["partial_correlation"]["r_prediction_bound_indicator"]),
            "bound_mean_in_sds_of_value_group":
                mean_over(lambda p: p["groups"]["bound_mean_in_sds_of_value_group"]),
        },
        "pooled": pooled_out,
        "per_split": per,
    }
    with atomic_open(OUT / "qmap_metric_decomposition.json") as fh:
        json.dump(stamped(summary), fh, indent=2, ensure_ascii=False)
    m = summary["mean_over_splits"]
    print(json.dumps(m, indent=1))
    for s in range(5):
        p = per[s]
        g, c, q = p["groups"], p["covariance_decomposition"], p["partial_correlation"]
        print(f" split {s}: between={c['between_share']:.3f} partial_r="
              f"{q['partial_r_controlling_for_bound_indicator']:.4f} "
              f"(r={q['r_prediction_label']:.4f}) r_pred_vs_indicator="
              f"{q['r_prediction_bound_indicator']:+.4f} "
              f"bound_mean={g['bound_mean_in_sds_of_value_group']:+.2f} SD")
    print("-> ref3_orgmap/qmap_metric_decomposition.json")


if __name__ == "__main__":
    main()
