"""Re-run QMAP's "Linear" leaderboard baseline for E. coli, keeping per-label predictions.

QMAP's eval_prev_works/Linear/main.py (commit 76f251a) fits ordinary least
squares on mean-pooled ESM2-650M embeddings, once per test split, on the DBAASP
E. coli labels whose peptide is below the 60% identity threshold to that split's
test set (QMAPBenchmark.get_train_mask). Nothing is random and no weights are
trained: the only learned parameters are the public ESM2 checkpoint's, so the
published numbers reproduce and any difference between scorings is not noise.

We follow main.py's default branch (no --train_* / --rnd flags) with the same
filters, and change only what the audit needs:
  * per-label predictions are written out, which QMAP's run does not keep;
  * a second variant, train_drop_bound, refits after removing the TRAINING
    labels our audit classes as bound-derived; train_all is QMAP's model as
    published. Test labels are untouched in both: the scorings happen in
    qmap_metric_effect.analyse.
Data come from our hashed local copies in data/raw/qmap/ rather than a fresh
download, so the labels are the ones the audit classified.

Needs the separate environment (../AMP-Discord-ext/venv: Python 3.12, torch CPU,
transformers, qmap-benchmark 0.1.1), because the project venv has neither torch
nor scipy.

    ..\\AMP-Discord-ext\\venv\\Scripts\\python.exe -m src.validate.qmap_linear_rerun
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
import platform
from importlib.metadata import version
from pathlib import Path

import numpy as np
import torch
from qmap.benchmark import DBAASPDataset, QMAPBenchmark
from sklearn.linear_model import LinearRegression
from transformers import EsmModel, EsmTokenizer

from ..utils.atomic import atomic_open
from ..utils.config import resolve_path
from ..utils.provenance import stamped

RAW = resolve_path("raw") / "qmap"
OUT = resolve_path("tables") / "ref3_orgmap"
EXT = Path(__file__).resolve().parents[2].parent / "AMP-Discord-ext"
SPECIES = "Escherichia coli"
ESM = "facebook/esm2_t33_650M_UR50D"
# eval_prev_works/Linear/results/full.csv, QMAP commit 76f251a
PUBLISHED_PEARSON = [0.34853131564907436, 0.4091894219476366, 0.32756815919901666,
                     0.39792470211928926, 0.32044639409101977]
PUBLISHED_N = [971, 1158, 1082, 1100, 1127]


def local(name: str):
    """Our hashed copy of a released QMAP file."""
    man = json.loads((RAW / "manifest.json").read_text(encoding="utf-8"))["files"][name]
    b = (RAW / name).read_bytes()
    assert hashlib.sha256(b).hexdigest() == man["sha256"], name
    return json.loads(b)


def filters(ds):
    """main.py's filter chain, identical for the dataset and every benchmark split."""
    return (ds.with_bacterial_targets([SPECIES]).with_canonical_only().with_l_aa_only()
              .with_terminal_modification(False, False))


def embed(seqs: list[str], cache: Path) -> np.ndarray:
    """generate_esm2_embeddings: mean over residue states, special tokens removed."""
    if cache.exists():
        return np.load(cache)
    tok, model = EsmTokenizer.from_pretrained(ESM), EsmModel.from_pretrained(ESM)
    model.eval()
    out = []
    for i in range(0, len(seqs), 128):
        batch = tok(seqs[i:i + 128], return_tensors="pt", padding=True, truncation=True, max_length=1024)
        with torch.no_grad():
            h = model(**batch).last_hidden_state
        for j in range(len(seqs[i:i + 128])):
            e = h[j][batch["attention_mask"][j].bool()][1:-1]
            out.append(e.mean(dim=0).numpy())
        print(f"  embedded {min(i + 128, len(seqs))}/{len(seqs)}", flush=True)
    arr = np.array(out)
    cache.parent.mkdir(parents=True, exist_ok=True)
    np.save(cache, arr)
    return arr


def main() -> None:
    cls = json.loads((OUT / "qmap_ecoli_label_classes.json").read_text(encoding="utf-8"))
    dataset = filters(DBAASPDataset(local("dbaasp.json")))
    tab = dataset.tabular(["id", "sequence", SPECIES])
    seqs = tab["sequence"].tolist()
    ids = [str(x) for x in tab["id"].tolist()]
    targets = np.log10(tab[SPECIES].values)
    bound_train = np.array([cls["dataset"].get(i) == "pure_bound" for i in ids])
    X = embed(seqs, EXT / "cache" / "embeddings_dataset.npy")
    print(f"dataset after filters: {len(seqs)} labels, {int(bound_train.sum())} bound-derived", flush=True)

    rows, qmap_computed = [], {"train_all": [], "train_drop_bound": []}
    for split in range(5):
        bench = filters(DBAASPDataset(local(f"benchmark_split_{split}.json"))).with_length_range(None, 100)
        mask = bench.get_train_mask(seqs, show_progress=False)
        tseqs = bench.tabular(["id", "sequence"])
        Xt = embed(tseqs["sequence"].tolist(), EXT / "cache" / f"embeddings_split_{split}.npy")
        for variant in ("train_all", "train_drop_bound"):
            keep = mask & ~bound_train if variant == "train_drop_bound" else mask
            model = LinearRegression().fit(X[keep], targets[keep])
            pred = model.predict(Xt)
            m = bench.compute_metrics([{SPECIES: float(v)} for v in pred], mean_metrics=False)[SPECIES]
            qmap_computed[variant].append(m.dict())
            print(f"split {split} {variant}: n_train={int(keep.sum())} n={m.n} "
                  f"pearson={m.pearson:.6f} rmse={m.rmse:.6f}", flush=True)
            for i, (pid, p) in enumerate(zip(tseqs["id"].tolist(), pred)):
                rows.append({"variant": variant, "split": split, "id": str(pid),
                             "label_um": bench.samples[i].targets[SPECIES].consensus,
                             "pred_log10": float(p)})
    reproduction = [{"split": s, "published_pearson": PUBLISHED_PEARSON[s], "published_n": PUBLISHED_N[s],
                     "rerun_pearson": qmap_computed["train_all"][s]["pearson"],
                     "rerun_n": qmap_computed["train_all"][s]["n"]} for s in range(5)]
    with atomic_open(OUT / "qmap_linear_predictions.csv", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    with atomic_open(OUT / "qmap_linear_rerun.json") as fh:
        json.dump(stamped({
            "method": "QMAP eval_prev_works/Linear (ESM2-650M mean embedding + OLS), E. coli",
            "qmap_commit": "76f251a1227bd38cedff518f429bc71c44f460e9",
            "source": "github.com/anthol42/QMAP (MIT); data from our hashed data/raw/qmap/ copies",
            "deterministic": "no random state; ESM2 frozen, OLS closed form",
            "environment": {"python": platform.python_version(), "torch": version("torch"),
                            "transformers": version("transformers"), "sklearn": version("scikit-learn"),
                            "qmap_benchmark": version("qmap-benchmark"),
                            "device": "cpu", "threads": os.cpu_count()},
            "reproduction": reproduction,
            "variants": {k: {"qmap_computed": v} for k, v in qmap_computed.items()}}), fh, indent=2)
    print(json.dumps(reproduction, indent=1))
    print("-> ref3_orgmap/qmap_linear_rerun.json, qmap_linear_predictions.csv")


if __name__ == "__main__":
    main()
