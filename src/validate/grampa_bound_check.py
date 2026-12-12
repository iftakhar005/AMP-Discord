"""Does GRAMPA's released table (`data/grampa.csv`) hold DBAASP bounds as values?

§0 first said GRAMPA drops `>X` rows because its notebook parses concentrations with
`float()`. That was read from a notebook, not from the table. Three things now
contradict it, from the repository itself (zswitten/Antimicrobial-Peptides, master,
`data/grampa.csv`, a regular 7,830,941-byte blob; its git blob sha is checked
against the repository tree before it is used):

  scraper   `data/DBAASP.ipynb`, cell 3: the Activity cell is read with
            `re.search('[0-9]+\\.?[0-9]*', ...)`, which returns the first number and
            discards the rest. `>128` becomes `128`, `<2` becomes `2`, `16-128`
            becomes `16`. The `>` never reaches the loader's `float()`.
  raw data  data/DBAASP.data holds no value string with a `>` or `<` (witten_bound_check).
  table     this module: for the pairs where our DBAASP snapshot holds only bounds, does
            GRAMPA's table carry the bound?

GRAMPA's rows are one per (sequence, bacterium, strain), `value` is log10 of the MIC in
µM, `url_source` is the DBAASP peptide-card URL for DBAASP-origin rows, `database`
names the origin. Join: DBAASP numeric id, species by initial + epithet. A stored value
matches when it is within 5% of a bound converted to µM with our average-mass weight
(the same tolerance and test as the QMAP audit), against a null that shuffles the
stored values among the pure-bound pairs.

    .venv\\Scripts\\python.exe -m src.validate.grampa_bound_check <grampa.csv>
"""

from __future__ import annotations

import csv
import hashlib
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from ..utils.atomic import atomic_open
from ..utils.config import resolve_path
from .ampbench_bound_scan import to_um
from ..utils.provenance import stamped
from .ampbench_bound_scan import pair_class
from .witten_bound_check import v4_context

OUT = resolve_path("tables") / "ref3_orgmap"
TOL = 0.05
SEED = 20261215
GIT_BLOB_SHA = "f9fe90dbe3c07b0c4d9bdd9550ce6071dc9db908"      # data/grampa.csv in the repository tree


def git_blob_sha(b: bytes) -> str:
    return hashlib.sha1(b"blob %d\0" % len(b) + b).hexdigest()


def main() -> None:
    path = Path(sys.argv[1])
    raw = path.read_bytes()
    assert git_blob_sha(raw) == GIT_BLOB_SHA, "grampa.csv is not the blob the repository tree lists"
    rows = list(csv.DictReader(raw.decode("utf-8").splitlines()))
    v4, species_of = v4_context()

    # V4 side in µM (needs the sequence for ug/ml)
    seq_of = {}
    with open(resolve_path("raw") / "dbaasp" / "peptides_detail.jsonl", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if line:
                try:
                    r = json.loads(line)
                except json.JSONDecodeError:
                    continue
                seq_of[r["id"]] = str(r.get("sequence") or "").strip().upper()
    unit_name = {"uM": "µM", "ug": "µg/ml"}

    by_db = Counter(r["database"] for r in rows)
    stored = defaultdict(list)                  # (id, canonical species) -> [µM]
    n_dbaasp = n_unjoined = n_noval = 0
    for r in rows:
        if r["database"] != "DBAASP":
            continue
        n_dbaasp += 1
        m = re.search(r"id=(\d+)", r["url_source"] or "")
        sp = species_of(r["bacterium"])
        try:
            um = 10 ** float(r["value"])
        except (TypeError, ValueError):
            n_noval += 1
            continue
        if not m or not sp:
            n_unjoined += 1
            continue
        stored[(int(m.group(1)), sp)].append(um)

    def bound_um(key, kinds):
        pid = key[0]
        out = []
        for k, x, u in v4[key]:
            if k in kinds and u:
                v = to_um(x, unit_name[u], seq_of.get(pid, ""))
                if v and v > 0:
                    out.append(v)
        return out

    def near(a, b):
        return abs(a / b - 1) <= TOL

    cls_n = Counter()
    pb, ctl_hit, ctl_n = [], 0, 0
    for key, vals in stored.items():
        rows_v4 = v4.get(key)
        if not rows_v4:
            cls_n["no_v4_mic_pair"] += 1
            continue
        c = pair_class(rows_v4)
        cls_n[c] += 1
        if c == "pure_bound":
            b = bound_um(key, ("bound_gt",))
            if b:
                pb.append((vals, b))
        elif c == "values_only":
            v = bound_um(key, ("value", "range", "bound_lt"))
            if v:
                ctl_n += 1
                ctl_hit += any(near(s, x) for s in vals for x in v)
    hit = sum(any(near(s, x) for s in vals for x in b) for vals, b in pb)
    rng = np.random.default_rng(SEED)
    stored_lists = [p[0] for p in pb]
    null = []
    for _ in range(2000):
        perm = rng.permutation(len(pb))
        null.append(sum(any(near(s, x) for s in stored_lists[j] for x in pb[i][1])
                        for i, j in enumerate(perm)) / len(pb))
    pb_rows = sum(len(p[0]) for p in pb)
    out = {
        "input": {"file": "data/grampa.csv", "repo": "zswitten/Antimicrobial-Peptides (master)",
                  "bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest(),
                  "git_blob_sha1_verified_against_repository_tree": GIT_BLOB_SHA,
                  "rows": len(rows), "rows_by_database": dict(by_db),
                  "dbaasp_origin_rows": n_dbaasp, "dbaasp_rows_with_unmapped_species_or_id": n_unjoined},
        "join": "DBAASP numeric id from url_source; species by initial + epithet; value = 10**value µM",
        "tolerance_relative": TOL,
        "dbaasp_origin_pairs_by_v4_class": dict(cls_n),
        "pure_bound_pairs": {"n": len(pb), "stored_value_within_5pct_of_a_bound": hit, "rate": hit / len(pb),
                             "grampa_rows_on_these_pairs": pb_rows,
                             "share_of_all_grampa_rows": pb_rows / len(rows),
                             "share_of_dbaasp_origin_rows": pb_rows / n_dbaasp,
                             "null_mean": float(np.mean(null)), "null_p97.5": float(np.percentile(null, 97.5)),
                             "null_max": float(np.max(null)), "draws": 2000, "seed": SEED},
        "control_values_only_pairs": {"n": ctl_n, "within_5pct_of_a_value": ctl_hit, "rate": ctl_hit / ctl_n},
    }
    with atomic_open(OUT / "grampa_bound_check.json") as fh:
        json.dump(stamped(out), fh, indent=2, ensure_ascii=False)
    print(json.dumps(out, indent=1))
    print("-> grampa_bound_check.json")


if __name__ == "__main__":
    main()
