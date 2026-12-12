"""Does the EC-SA collection hold DBAASP bounds as values?

The "EC-SA 2025 AMP regression collection" is a named source in AMPBench-MT, and its
E. coli file (`AMP_regression_EC_SA/data/EC.csv` in QMAP's repository, QMAP commit
76f251a) is also what the BERT-AmPEP60 baseline trains on: one row per DBAASP
peptide, columns ID (the DBAASP numeric id), SEQUENCE, EC_MIC (µM), EC_pMIC.

For every row whose DBAASP *E. coli* evidence is bounds only (class pure_bound in our
snapshot), does EC_MIC equal the bound? Compared at ±5% against the bound converted
to µM with our average-mass molecular weight, with a null that shuffles EC_MIC among
those rows. The control is the rows whose DBAASP evidence is real values, against the
geometric mean of those values (the collection does not say how it pools).

    .venv\\Scripts\\python.exe -m src.validate.ecsa_bound_check <EC.csv>
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import statistics as st
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

from ..conflict.organism import normalise
from ..utils.atomic import atomic_open
from ..utils.config import resolve_path
from ..utils.provenance import stamped
from .ampbench_bound_scan import VALUE_KINDS, pair_class, to_um
from .silent_resolution import parse_conc

RAW = resolve_path("raw")
OUT = resolve_path("tables") / "ref3_orgmap"
TOL = 0.05
SEED = 20261213


def main() -> None:
    path = Path(sys.argv[1])
    rows = list(csv.DictReader(open(path, encoding="utf-8")))
    by_id = defaultdict(list)          # DBAASP numeric id -> E. coli MIC rows
    seqs = {}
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
            seqs[rec.get("id")] = seq
            for a in rec.get("targetActivities") or []:
                if (a.get("activityMeasureGroup") or {}).get("name") != "MIC":
                    continue
                o = normalise((a.get("targetSpecies") or {}).get("name"))
                if o.rank != "species" or o.canonical != "escherichia coli":
                    continue
                kind, vals = parse_conc(a.get("concentration"))
                if kind:
                    by_id[rec["id"]].append((kind, vals[0], (a.get("unit") or {}).get("name")))

    def um_list(pid, kinds):
        return [to_um(x, u, seqs[pid]) for k, x, u in by_id[pid] if k in kinds]

    cls_count = defaultdict(int)
    pb_target, pb_bound, ctl_target, ctl_pool = [], [], [], []
    for r in rows:
        pid = int(r["ID"])
        if pid not in by_id:
            cls_count["no_dbaasp_ecoli_mic"] += 1
            continue
        c = pair_class(by_id[pid])
        cls_count[c] += 1
        mic = float(r["EC_MIC"])
        if c == "pure_bound":
            b = [v for v in um_list(pid, ("bound_gt",)) if v]
            if b:
                pb_target.append(mic)
                pb_bound.append(st.median(b))
        elif c == "values_only":
            v = [x for x in um_list(pid, VALUE_KINDS) if x and x > 0]
            if v:
                ctl_target.append(mic)
                ctl_pool.append(math.exp(st.mean(math.log(x) for x in v)))

    def within(t, b):
        t, b = np.asarray(t), np.asarray(b)
        return np.abs(t / b - 1) <= TOL

    hit = within(pb_target, pb_bound)
    rng = np.random.default_rng(SEED)
    null = [float(within(rng.permutation(pb_target), pb_bound).mean()) for _ in range(2000)]
    ctl = within(ctl_target, ctl_pool)
    out = {
        "input": {"file": path.name, "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                  "rows": len(rows), "source": "QMAP eval_prev_works/AMP_regression_EC_SA/data/EC.csv"},
        "join": "DBAASP numeric id; E. coli (canonical species) MIC rows of our V4 snapshot",
        "tolerance_relative": TOL,
        "rows_by_dbaasp_ecoli_evidence": dict(cls_count),
        "pure_bound_rows": {"n": len(pb_target), "ec_mic_equals_the_bound": int(hit.sum()),
                            "rate": float(hit.mean()) if len(hit) else None,
                            "null_mean": float(np.mean(null)), "null_p97.5": float(np.percentile(null, 97.5)),
                            "null_max": float(np.max(null)), "draws": 2000, "seed": SEED},
        "control_values_only_rows": {"n": len(ctl_target), "within_tolerance": int(ctl.sum()),
                                     "rate": float(ctl.mean()) if len(ctl) else None},
    }
    with atomic_open(OUT / "ecsa_bound_check.json") as fh:
        json.dump(stamped(out), fh, indent=2, ensure_ascii=False)
    print(json.dumps(out, indent=1))
    print("-> ecsa_bound_check.json")


if __name__ == "__main__":
    main()
