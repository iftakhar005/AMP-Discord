"""Effect of QMAP's bound-derived test labels on a published metric.

QMAP's leaderboard publishes per-split summary metrics, not per-label
predictions (notes §0.5). So one leaderboard method is re-run on QMAP's own
splits with QMAP's own code path (src/validate/qmap_linear_rerun.py: the
"Linear" baseline, a least-squares fit on frozen ESM2-650M embeddings for
*E. coli*, deterministic), its published numbers are reproduced, and each
split is then scored with and without the bound-derived test labels.

Two steps, because the re-run needs a separate environment (Python 3.12,
torch, qmap-benchmark) and this classification needs the project's:

  classes   (project venv) classify every E. coli label QMAP releases (dbaasp.json and the five
            test splits) with qmap_label_audit.classify; write
            ref3_orgmap/qmap_ecoli_label_classes.json. The re-run reads it only
            for its secondary variant (training without bound-derived labels).
  analyse   (re-run venv, which has scipy) read the re-run's per-label predictions, recompute QMAP's metrics
            (same formulas as qmap.benchmark DBAASPDataset._regression_metrics,
            checked against the re-run's own QMAP-computed values), and report
            per split:
              all           every test label (reproduces the published row)
              drop_bound    without the bound-derived (pure_bound) labels
              random_drop   null: the same number of labels removed at random,
                            2,000 draws (seed 20261122); 2.5 / 50 / 97.5 pct
              magnitude_matched  control for range restriction: removing a
                            value-derived set of the same size and the same
                            log10-magnitude profile, against removing the
                            bound-derived one, both over the matched subset
              bound_only    the bound-derived labels alone
            plus signed error on bound-derived vs other labels, and the same
            table for the model trained without bound-derived labels.

    .venv\\Scripts\\python.exe -m src.validate.qmap_metric_effect classes
    ..\\AMP-Discord-ext\\venv\\Scripts\\python.exe -m src.validate.qmap_linear_rerun
    ..\\AMP-Discord-ext\\venv\\Scripts\\python.exe -m src.validate.qmap_metric_effect analyse
"""

from __future__ import annotations

import csv
import json
import math
import sys
from collections import Counter

from ..utils.atomic import atomic_open
from ..utils.config import resolve_path
from ..utils.provenance import stamped

OUT = resolve_path("tables") / "ref3_orgmap"
CLASSES = OUT / "qmap_ecoli_label_classes.json"
PRED = OUT / "qmap_linear_predictions.csv"
RERUN = OUT / "qmap_linear_rerun.json"
SPECIES = "Escherichia coli"
SEED, DRAWS = 20261122, 2000
METRICS = ("n", "rmse", "mse", "mae", "r2", "spearman", "kendalls_tau", "pearson")
# Repeated from qmap_label_values rather than imported: `analyse` runs in the
# re-run environment, which has scipy but not the pipeline's openpyxl. The
# `classes` step, which runs in the project venv, asserts the two agree.
VALUE_DERIVED = ("values_only", "coexisting", "bound_and_higher_values")


def classes() -> None:
    from .qmap_label_audit import RAW, classify, load_snapshot, mw
    from .qmap_label_values import VALUE_DERIVED as SRC
    assert VALUE_DERIVED == SRC, (VALUE_DERIVED, SRC)
    ours = load_snapshot()
    out = {"dataset": {}, "test": {}}
    tally, meta = Counter(), {}
    files = [("dataset", "dbaasp.json")] + [("test", f"benchmark_split_{i}.json") for i in range(5)]
    for scope, f in files:
        for e in json.loads((RAW / "qmap" / f).read_text(encoding="utf-8")):
            if SPECIES not in (e.get("targets") or {}):
                continue
            k = classify(ours.get(e["id"]), e["sequence"], SPECIES)
            prev = out[scope].setdefault(str(e["id"]), k)
            assert prev == k
            tally[f"{f}|{k}"] += 1
            # Inputs for the molecular-weight test. On a log10 target a label
            # derived from a fixed bound of X ug/ml is
            #   log10(X * 1000 / MW) = 3 + log10 X - log10 MW,
            # additively separable with a term that is a function of the sequence
            # alone, so a model that tracks mass can appear to track potency.
            # Recorded per label: the native unit of the rows behind it, those
            # rows' bound values, and the peptide's molecular weight.
            meta.setdefault(str(e["id"]), None)
            mine = ours.get(e["id"])
            if mine is not None and mine[0] == e["sequence"]:
                rows = mine[1].get(SPECIES.lower().strip(), [])
                src_rows = [r for r in rows if r[0] == "bound_gt"] if k == "pure_bound" else rows
                units = {(r[2] or "").replace("μ", "µ") for r in src_rows}
                meta[str(e["id"])] = {
                    "class": k,
                    "native_unit": ("uM" if units == {"µM"} else
                                    "ug_per_ml" if units == {"µg/ml"} else
                                    "mixed" if len(units) > 1 else "other"),
                    "native_bounds": [r[1][0] for r in src_rows],
                    "mw": mw(e["sequence"]),
                }
    with atomic_open(CLASSES) as fh:
        json.dump(stamped({"species": SPECIES, "classifier": "qmap_label_audit.classify",
                           "counts": dict(sorted(tally.items())), "meta": meta, **out}),
                  fh, indent=1)
    print(json.dumps(dict(sorted(tally.items())), indent=1))


def metrics(pred: np.ndarray, label_um: np.ndarray) -> dict:
    """QMAP's _regression_metrics, log=True: targets are log10(label in uM)."""
    import numpy as np
    from scipy.stats import kendalltau, pearsonr, spearmanr
    t = np.log10(label_um)
    mse = float(np.mean((t - pred) ** 2))
    ss_res = float(np.sum((t - pred) ** 2))
    ss_tot = float(np.sum((t - t.mean()) ** 2))
    return {"n": int(len(t)), "rmse": math.sqrt(mse), "mse": mse,
            "mae": float(np.mean(np.abs(t - pred))), "r2": 1 - ss_res / ss_tot,
            "spearman": float(spearmanr(t, pred).statistic),
            "kendalls_tau": float(kendalltau(t, pred).statistic),
            "pearson": float(pearsonr(t, pred).statistic)}


def matched_null(pred, lab, bound, rng, width: float = 0.25) -> dict:
    """Removing bound-derived labels also removes the top of the label range, and
    restricting a range lowers a correlation on its own. So the removal is repeated
    against a comparison group with the SAME size and the SAME log10-magnitude
    profile, drawn from the value-derived labels: the two sets differ only in
    whether the label came from a bound or from a measurement.

    Where a magnitude bin holds fewer value-derived labels than bound-derived ones,
    only as many as exist can be matched; both sides are then cut to that number, so
    the contrast stays like for like, and the shortfall is reported.
    """
    import numpy as np
    lg = np.log10(lab)
    edges = np.arange(math.floor(lg.min() / width) * width, lg.max() + width, width)
    b_idx, v_idx = np.flatnonzero(bound), np.flatnonzero(~bound)
    per_bin, unmatched = [], 0
    for lo in edges:
        bb = b_idx[(lg[b_idx] >= lo) & (lg[b_idx] < lo + width)]
        vv = v_idx[(lg[v_idx] >= lo) & (lg[v_idx] < lo + width)]
        k = min(len(bb), len(vv))
        unmatched += len(bb) - k
        if k:
            per_bin.append((bb, vv, k))
    draws = {"bound": {m: [] for m in ("pearson", "spearman", "rmse")},
             "value_matched": {m: [] for m in ("pearson", "spearman", "rmse")}}
    for _ in range(DRAWS):
        for side, pick in (("bound", 0), ("value_matched", 1)):
            keep = np.ones(len(lab), bool)
            for triple in per_bin:
                pool, k = triple[pick], triple[2]
                keep[rng.choice(pool, k, replace=False)] = False
            mm = metrics(pred[keep], lab[keep])
            for m in draws[side]:
                draws[side][m].append(mm[m])
    out = {"bin_width_log10": width,
           "matched_n": sum(k for _, _, k in per_bin),
           "bound_labels_with_no_value_derived_label_at_their_magnitude": unmatched,
           "note": "bound-derived labels whose magnitude bin has no value-derived supply cannot be matched"}
    for m in draws["bound"]:
        b, v = np.array(draws["bound"][m]), np.array(draws["value_matched"][m])
        out[m] = {"remove_bound_median": float(np.median(b)),
                  "remove_value_matched_median": float(np.median(v)),
                  "difference_of_medians": float(np.median(b) - np.median(v)),
                  "remove_bound_p2.5": float(np.percentile(b, 2.5)),
                  "remove_bound_p97.5": float(np.percentile(b, 97.5)),
                  "remove_value_matched_p2.5": float(np.percentile(v, 2.5)),
                  "remove_value_matched_p97.5": float(np.percentile(v, 97.5)),
                  "share_of_draws_bound_removal_lower": float(np.mean(b < v))}
    return out


def analyse() -> None:
    import numpy as np  # analyse runs in the re-run environment (scipy); classes in the project's
    cls = json.loads(CLASSES.read_text(encoding="utf-8"))["test"]
    rerun = json.loads(RERUN.read_text(encoding="utf-8"))
    rows = list(csv.DictReader(open(PRED, encoding="utf-8")))
    rng = np.random.default_rng(SEED)
    result = {}
    for variant in sorted({r["variant"] for r in rows}):
        per = {}
        for split in range(5):
            rs = [r for r in rows if r["variant"] == variant and int(r["split"]) == split]
            pred = np.array([float(r["pred_log10"]) for r in rs])
            lab = np.array([float(r["label_um"]) for r in rs])
            k = [cls[r["id"]] for r in rs]
            bound = np.array([x == "pure_bound" for x in k])
            full = metrics(pred, lab)
            ref = rerun["variants"][variant]["qmap_computed"][split]
            for m in METRICS:   # our formulas == QMAP's on the same predictions
                assert abs(full[m] - ref[m]) < 1e-9, (variant, split, m, full[m], ref[m])
            drop = metrics(pred[~bound], lab[~bound])
            n_b = int(bound.sum())
            null = {m: [] for m in ("pearson", "spearman", "rmse", "r2")}
            for _ in range(DRAWS):
                keep = np.ones(len(rs), bool)
                keep[rng.choice(len(rs), n_b, replace=False)] = False
                mm = metrics(pred[keep], lab[keep])
                for m in null:
                    null[m].append(mm[m])
            err = pred - np.log10(lab)
            matched = matched_null(pred, lab, bound, rng)
            # The primary table is three correlations measured on three disjoint
            # label sets, not a difference: a difference between "all" and
            # "all minus the bound-derived" mixes the change in what is scored
            # with the change in the range being scored over. value_only is the
            # labels backed by a real measurement, so it excludes the unjoined
            # and no-MIC-row labels that drop_bound still carries.
            value = np.array([x in VALUE_DERIVED for x in k])
            per[split] = {
                "class_counts": dict(Counter(k)),
                "all": full,
                "bound_only": metrics(pred[bound], lab[bound]) if n_b > 2 else None,
                "value_only": metrics(pred[value], lab[value]) if value.sum() > 2 else None,
                "drop_bound": drop,
                "delta_drop_minus_all": {m: drop[m] - full[m] for m in METRICS if m != "n"},
                "random_drop_null": {m: {"p2.5": float(np.percentile(v, 2.5)), "p50": float(np.median(v)),
                                         "p97.5": float(np.percentile(v, 97.5)),
                                         "share_of_draws_at_or_beyond_observed":
                                             float(np.mean(np.array(v) >= drop[m])) if drop[m] >= np.median(v)
                                             else float(np.mean(np.array(v) <= drop[m]))}
                                     for m, v in null.items()},
                "magnitude_matched": matched,
                "signed_error_log10": {"bound_derived_mean": float(err[bound].mean()),
                                       "other_mean": float(err[~bound].mean()),
                                       "bound_derived_mean_abs": float(np.abs(err[bound]).mean()),
                                       "other_mean_abs": float(np.abs(err[~bound]).mean())},
                "label_log10_mean": {"bound_derived": float(np.log10(lab[bound]).mean()),
                                     "other": float(np.log10(lab[~bound]).mean())},
            }
        result[variant] = {"per_split": per,
                           "mean_over_splits": {f"{g}_{m}": float(np.mean([per[s][g][m] for s in range(5)]))
                                                for g in ("all", "bound_only", "value_only", "drop_bound")
                                                for m in ("pearson", "spearman", "rmse", "r2")}}
        print(variant, json.dumps(result[variant]["mean_over_splits"]))
        for s in range(5):
            p = per[s]
            print(f"   primary split {s}: all r={p['all']['pearson']:.4f} (n={p['all']['n']}) | "
                  f"bound-only r={p['bound_only']['pearson']:.4f} (n={p['bound_only']['n']}) | "
                  f"value-only r={p['value_only']['pearson']:.4f} (n={p['value_only']['n']})")
        for s in range(5):
            p = per[s]
            print(f"  split {s}: n={p['all']['n']} bound={p['class_counts'].get('pure_bound', 0)} "
                  f"pearson all={p['all']['pearson']:.4f} drop={p['drop_bound']['pearson']:.4f} "
                  f"null[{p['random_drop_null']['pearson']['p2.5']:.4f},{p['random_drop_null']['pearson']['p97.5']:.4f}] "
                  f"rmse all={p['all']['rmse']:.4f} drop={p['drop_bound']['rmse']:.4f}")
    with atomic_open(OUT / "qmap_metric_effect.json") as fh:
        json.dump(stamped({"method": "QMAP 'Linear' baseline (ESM2-650M mean embedding + OLS), E. coli",
                           "population": "QMAP test splits 0-4, E. coli labels, QMAP Linear filters",
                           "join_key": "(DBAASP numeric id, sequence check, canonical species)",
                           "null": f"random removal of the same number of labels, {DRAWS} draws, seed {SEED}",
                           "reproduction": rerun["reproduction"], "variants": result}), fh, indent=2)
    print("-> ref3_orgmap/qmap_metric_effect.json")


if __name__ == "__main__":
    {"classes": classes, "analyse": analyse}[sys.argv[1]]()
