"""Do both neural leaderboard entries train on bound-valued labels?

`Antimicrobial-Peptides`, QMAP's top E. coli entry, trains on a corpus built by its own
loader from the `.data` files (Witten & Witten): every record of a sequence from every
database, converted to log10 µM, then MEANED per sequence by `get_bacterium_df`. This
module takes that corpus as the method builds it (export_corpus.py, run in the method's
own directory with its own functions: 3,401 rows from 6,956 records) and asks, for the
rows that sit on a DBAASP pure-bound E. coli pair (our V4 snapshot holds only `>X` rows
for the sequence and species):

  * what share of the corpus is that, overall and in each split's training set (the rows
    surviving QMAP's own get_train_mask);
  * what share of those rows carry the bound as the training label. A label is the mean
    over ALL records of the sequence, so the clean test is the rows whose records all come
    from DBAASP; rows that also draw on other databases are reported separately, because a
    mean over several databases is not expected to equal the bound even when DBAASP's own
    record does;
  * the record-level version: of the DBAASP-origin records on those pairs, how many store
    the bound.

A label "carries the bound" when 10**label is within 5% of a bound in µM (our average-mass
weight for µg/ml) or of the geometric mean of the bounds, which is what the method's mean of
log10 values produces from several bounds. The null permutes the labels among the same rows.

    .venv\\Scripts\\python.exe -m src.validate.amp_corpus_bound_check <corpus_export.json>
"""

from __future__ import annotations

import hashlib
import json
import math
import statistics as st
import sys
from collections import Counter
from pathlib import Path

import numpy as np

from ..utils.atomic import atomic_open
from ..utils.config import resolve_path
from ..utils.provenance import stamped

OUT = resolve_path("tables") / "ref3_orgmap"
TOL = 0.05
SEED = 20261216
KEY_SPECIES = "escherichia coli"


def host(url: str) -> str:
    u = (url or "").lower()
    for tag, name in (("dbaasp", "DBAASP"), ("unmc", "APD"), ("dramp", "DRAMP"), ("yadamp", "YADAMP"),
                      ("dadp", "DADP"), ("pep", "PEP_LIFE"), ("camp", "CAMP")):
        if tag in u:
            return name
    return "other:" + u[:40]


def candidates(seq, rows):
    """µM values a bound-valued label could take: each bound, and their geometric mean."""
    b = []
    for k, x, u in rows:
        if k == "bound_gt":
            v = to_um(x, u, seq)
            if v and v > 0:
                b.append(v)
    return (b + [math.exp(st.mean(math.log(v) for v in b))]) if b else []


def near(label_um, cands):
    return any(abs(label_um / c - 1) <= TOL for c in cands)


def main() -> None:
    from ..utils.provenance import require_fixed_map
    from .recompute_orgmap import patch
    patch()                       # species keys come from the organism map: use the fixed one
    require_fixed_map(__name__)
    global dbaasp_pairs, pair_class, to_um      # imported after patch(): this module pulls in silent_resolution
    from .ampbench_bound_scan import dbaasp_pairs, pair_class, to_um
    path = Path(sys.argv[1])
    ex = json.loads(path.read_text(encoding="utf-8"))
    records, corpus, masks = ex["records"], ex["corpus"], ex["masks"]
    assert len(corpus) == 3401, len(corpus)
    pairs = dbaasp_pairs()

    by_seq = {}
    for seq, strain, url, val in records:
        by_seq.setdefault(seq, []).append((host(url), val))

    rows = []
    for i, (seq, val) in enumerate(corpus):
        v4 = pairs.get((seq, KEY_SPECIES))
        cls = pair_class(v4) if v4 else "no_v4_ecoli_pair"
        dbs = sorted({h for h, _ in by_seq.get(seq, [])})
        c = candidates(seq, v4) if cls == "pure_bound" else []
        rows.append({"i": i, "seq": seq, "label_um": 10 ** val, "class": cls, "dbs": dbs,
                     "dbaasp_only": dbs == ["DBAASP"], "cands": c,
                     "carries_bound": bool(c) and near(10 ** val, c)})

    def summarise(sel):
        n = len(sel)
        pb = [r for r in sel if r["class"] == "pure_bound"]
        pb_c = [r for r in pb if r["cands"]]
        only = [r for r in pb_c if r["dbaasp_only"]]
        mixed = [r for r in pb_c if not r["dbaasp_only"]]
        return {"corpus_rows": n, "classes": dict(Counter(r["class"] for r in sel)),
                "pure_bound_rows": len(pb), "pure_bound_share_of_corpus": len(pb) / n,
                "dbaasp_only_pure_bound": {"n": len(only), "carry_bound": sum(r["carries_bound"] for r in only),
                                           "rate": (sum(r["carries_bound"] for r in only) / len(only)) if only else None},
                "mixed_source_pure_bound": {"n": len(mixed), "carry_bound": sum(r["carries_bound"] for r in mixed),
                                            "rate": (sum(r["carries_bound"] for r in mixed) / len(mixed)) if mixed else None},
                "all_pure_bound_with_candidates": {"n": len(pb_c), "carry_bound": sum(r["carries_bound"] for r in pb_c),
                                                   "rate": (sum(r["carries_bound"] for r in pb_c) / len(pb_c)) if pb_c else None}}

    full = summarise(rows)
    per_split = {s: summarise([r for r in rows if m[r["i"]]]) for s, m in masks.items()}

    # null: permute the labels among the pure-bound rows (all of them, and the DBAASP-only subset)
    rng = np.random.default_rng(SEED)

    def null_rate(sel):
        labels = np.array([r["label_um"] for r in sel])
        out = []
        for _ in range(2000):
            p = rng.permutation(labels)
            out.append(sum(near(p[k], sel[k]["cands"]) for k in range(len(sel))) / len(sel))
        return {"null_mean": float(np.mean(out)), "null_p97.5": float(np.percentile(out, 97.5)),
                "null_max": float(np.max(out)), "draws": 2000, "seed": SEED}

    pb_all = [r for r in rows if r["class"] == "pure_bound" and r["cands"]]
    pb_only = [r for r in pb_all if r["dbaasp_only"]]
    nulls = {"all_pure_bound": null_rate(pb_all), "dbaasp_only_pure_bound": null_rate(pb_only)}

    # record level: DBAASP-origin records on those pairs, do they store the bound?
    pb_seqs = {r["seq"]: r for r in pb_all}
    rec_n = rec_hit = 0
    for seq, strain, url, val in records:
        if seq in pb_seqs and host(url) == "DBAASP" and val is not None:
            rec_n += 1
            rec_hit += near(10 ** val, pb_seqs[seq]["cands"][:-1] or pb_seqs[seq]["cands"])
    out = {
        "input": {"file": path.name, "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                  "records": len(records), "corpus_rows": len(corpus),
                  "record_databases": dict(Counter(host(u) for _, _, u, _ in records))},
        "method": "QMAP eval_prev_works/Antimicrobial-Peptides, its own load_df_from_dbs + get_bacterium_df('E. coli')",
        "join": "(uppercase sequence, escherichia coli) against our V4 snapshot; tolerance 5%",
        "whole_corpus": full, "per_split_training_sets": per_split, "nulls": nulls,
        "dbaasp_records_on_pure_bound_pairs": {"n": rec_n, "store_the_bound": rec_hit,
                                               "rate": rec_hit / rec_n if rec_n else None},
    }
    with atomic_open(OUT / "amp_corpus_bound_check.json") as fh:
        json.dump(stamped(out), fh, indent=2, ensure_ascii=False)
    print(json.dumps({k: v for k, v in out.items() if k != "per_split_training_sets"}, indent=1)[:5000])
    for s, v in per_split.items():
        print(f"split {s}: train rows {v['corpus_rows']} pure-bound {v['pure_bound_rows']} "
              f"({v['pure_bound_share_of_corpus']:.1%}) | DBAASP-only carry bound "
              f"{v['dbaasp_only_pure_bound']['carry_bound']}/{v['dbaasp_only_pure_bound']['n']}")
    print("-> amp_corpus_bound_check.json")


if __name__ == "__main__":
    main()
