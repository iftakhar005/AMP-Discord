"""Stamp and decompose the top leaderboard entry's repeated fits.

`Antimicrobial-Peptides` (Witten & Witten's CNN as QMAP packaged it) is QMAP's
top entry for E. coli MIC: published mean Pearson 0.5228 against `Linear`'s
0.3607. Unlike `Linear` it fixes no seed, so it is fitted repeatedly and every
quantity carries its across-seed spread.

The fitting happens in `../AMP-Discord-ext/antimicrobial_peptides/fit_qmap.py`,
which must run with that directory as its working directory: the method ships a
package also called `src`, so inside this repository its modules are
unreachable. That harness follows the method's own `train_model_qmap` branch
with its defaults (train_mode=None, negatives_ratio=0, epochs=5), its own
multi-database training corpus filtered by its own label `'E. coli'`, the same
`get_train_mask` exclusion, and QMAP's `compute_metrics`; it reads the splits
from our hashed copies rather than re-downloading, and keeps the per-label
predictions. This module reads what it wrote and adds:

  * **reproduction** — the published mean against the re-run mean, with the
    across-seed spread. Nothing below is trustworthy if this fails.
  * **seed variance against the leaderboard gap** — the published gap between
    the top two entries is 0.0044. If the spread of this one method's mean
    across seeds exceeds that, the top ordering is inside training noise, which
    is a statement about the benchmark that needs no artefact of ours.
  * **the same decomposition applied to `Linear`** — between-group share of
    cov(prediction, label), partial correlation controlling for the
    bound-derived indicator, and corr(prediction, indicator), each as a mean
    over seeds with its spread.

    .venv\\Scripts\\python.exe -m src.validate.qmap_convnet_rerun
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np

from ..utils.atomic import atomic_open
from ..utils.config import resolve_path
from ..utils.provenance import stamped

OUT = resolve_path("tables") / "ref3_orgmap"
EXT = Path(__file__).resolve().parents[2].parent / "AMP-Discord-ext"
FITS = EXT / "convnet_out"
CLASSES = OUT / "qmap_ecoli_label_classes.json"
VALUE_DERIVED = ("values_only", "coexisting", "bound_and_higher_values")
PUBLISHED_MEAN = 0.5228
TOP_TWO_GAP = 0.0044


def decompose(pred, lab_log, bound):
    """cov(prediction, label) = within + between, over the two label groups."""
    n = len(pred)
    p_bar, y_bar = pred.mean(), lab_log.mean()
    total = float(np.cov(pred, lab_log, ddof=0)[0, 1])
    within = between = 0.0
    for m in (bound, ~bound):
        if m.sum() < 2:
            continue
        w = m.sum() / n
        within += w * float(np.cov(pred[m], lab_log[m], ddof=0)[0, 1])
        between += w * (pred[m].mean() - p_bar) * (lab_log[m].mean() - y_bar)
    return total, within, between


def partial_r(pred, lab_log, bound):
    import math
    b = bound.astype(float)
    r_py = float(np.corrcoef(pred, lab_log)[0, 1])
    r_pb = float(np.corrcoef(pred, b)[0, 1])
    r_yb = float(np.corrcoef(lab_log, b)[0, 1])
    den = math.sqrt((1 - r_pb ** 2) * (1 - r_yb ** 2))
    return r_py, r_pb, ((r_py - r_pb * r_yb) / den if den else None)


def spread(v) -> dict:
    a = np.asarray(v, float)
    return {"mean": float(a.mean()), "sd": float(a.std(ddof=1)) if len(a) > 1 else None,
            "min": float(a.min()), "max": float(a.max()), "n": int(len(a))}


def main() -> None:
    fits = json.loads((FITS / "qmap_convnet_fits.json").read_text(encoding="utf-8"))
    cls = json.loads(CLASSES.read_text(encoding="utf-8"))["test"]
    rows = list(csv.DictReader(open(FITS / "qmap_convnet_predictions.csv", encoding="utf-8")))
    seeds = sorted({int(r["seed"]) for r in rows})
    per_fit = {(m["split"], m["seed"]): m for m in fits["per_fit_metrics"]}

    # reproduction: the mean over splits, once per seed
    seed_means = [float(np.mean([per_fit[(s, sd)]["pearson"] for s in range(5)])) for sd in seeds]
    repro = {
        "published_mean_pearson": PUBLISHED_MEAN,
        "rerun": spread(seed_means),
        "published_top_two_gap": TOP_TWO_GAP,
        "seed_sd_exceeds_top_two_gap": bool(np.std(seed_means, ddof=1) > TOP_TWO_GAP),
        "per_split": {str(s): spread([per_fit[(s, sd)]["pearson"] for sd in seeds])
                      for s in range(5)},
    }

    # decomposition, per fit, then summarised across seeds
    shares, partials, r_pys, r_pbs = [], [], [], []
    per_seed = {}
    for sd in seeds:
        sh, pa, py, pb = [], [], [], []
        for s in range(5):
            rs = [r for r in rows if int(r["seed"]) == sd and int(r["split"]) == s]
            pred = np.array([float(r["pred_log10"]) for r in rs])
            lab = np.log10(np.array([float(r["label_um"]) for r in rs]))
            bound = np.array([cls[r["id"]] == "pure_bound" for r in rs])
            total, within, between = decompose(pred, lab, bound)
            r_py, r_pb, r_part = partial_r(pred, lab, bound)
            sh.append(between / total)
            pa.append(r_part)
            py.append(r_py)
            pb.append(r_pb)
        per_seed[sd] = {"between_share": float(np.mean(sh)), "partial_r": float(np.mean(pa)),
                        "r_prediction_label": float(np.mean(py)),
                        "r_prediction_indicator": float(np.mean(pb))}
        shares.append(np.mean(sh)); partials.append(np.mean(pa))
        r_pys.append(np.mean(py)); r_pbs.append(np.mean(pb))

    drop = [py - pa for py, pa in zip(r_pys, partials)]
    summary = {
        "method": fits["method"], "qmap_commit": fits["qmap_commit"],
        "training_corpus": fits["training_corpus"],
        "train_bacterium_filter": fits.get("train_bacterium_filter"),
        "epochs": fits["epochs"], "seeds": len(seeds), "seeding": fits["seeding"],
        "environment": fits["environment"],
        "reproduction": repro,
        "decomposition_over_seeds": {
            "between_group_share_of_covariance": spread(shares),
            "r_prediction_label": spread(r_pys),
            "partial_r_controlling_for_bound_indicator": spread(partials),
            "drop_from_r_to_partial_r": spread(drop),
            "r_prediction_bound_indicator": spread(r_pbs),
        },
        "comparison_with_linear": {
            "linear_between_share": 0.284, "linear_partial_r": 0.295,
            "linear_r": 0.3607, "linear_drop": 0.0657,
            "note": "Linear is deterministic, so its figures carry no seed spread",
        },
        "per_seed": per_seed,
    }
    with atomic_open(OUT / "qmap_convnet_rerun.json") as fh:
        json.dump(stamped(summary), fh, indent=2, ensure_ascii=False)
    r = repro["rerun"]
    print(f"reproduction: published {PUBLISHED_MEAN:.4f} | re-run {r['mean']:.4f} "
          f"sd {r['sd']:.4f} [{r['min']:.4f}, {r['max']:.4f}] over {r['n']} seeds")
    print(f"seed sd {r['sd']:.4f} vs published top-two gap {TOP_TWO_GAP}: "
          f"{'EXCEEDS IT' if repro['seed_sd_exceeds_top_two_gap'] else 'below it'}")
    d = summary["decomposition_over_seeds"]
    for k, v in d.items():
        print(f"  {k}: {v['mean']:.4f} sd {v['sd']:.4f} [{v['min']:.4f}, {v['max']:.4f}]")
    print("-> ref3_orgmap/qmap_convnet_rerun.json")


if __name__ == "__main__":
    main()
