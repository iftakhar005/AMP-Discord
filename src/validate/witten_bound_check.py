"""What did Witten & Witten's raw DBAASP.data store where DBAASP holds only a bound?

GRAMPA's pipeline is the one in `Antimicrobial-Peptides` (Witten & Witten 2019), which
QMAP vendors as `eval_prev_works/Antimicrobial-Peptides` (commit 76f251a): scraper
outputs `data/*.data` (Python literals: sequence -> {'bacteria': {(species, strain):
{'value': str, 'unit': str}}, 'url_sources': [.../peptide-card?id=N]}), then
`src/load_data.py`. The loader converts each value with `float()` inside a
try/except that returns None, which is why §0 said a `>X` value "fails float() and is
dropped". That depends on whether the stored strings still carry the `>`.

They do not: 43,034 of 43,036 value strings in DBAASP.data are plain numbers and none
starts with `>` or `<`. So the question becomes what number was stored for the pairs
where our DBAASP snapshot holds only bounds. Joined on the DBAASP numeric id (from
`url_sources`) and the species, compared in the row's own unit (no molecular weight
involved), with a null that shuffles the stored values among those pairs.

    .venv\\Scripts\\python.exe -m src.validate.witten_bound_check <DBAASP.data>
"""

from __future__ import annotations

import ast
import hashlib
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from ..conflict.organism import normalise
from ..utils.atomic import atomic_open
from ..utils.config import resolve_path
from ..utils.provenance import stamped
from .ampbench_bound_scan import pair_class
from .silent_resolution import parse_conc

RAW = resolve_path("raw")
OUT = resolve_path("tables") / "ref3_orgmap"
SEED = 20261214
UNIT = {"µM": "uM", "μM": "uM", "µg/ml": "ug", "μg/ml": "ug"}


def unit_key(u):
    return UNIT.get((u or "").strip())


def v4_context():
    """(DBAASP id, canonical species) -> [(kind, x, unit key)] for our V4 snapshot, and a function
    mapping a scraped species name ('E. coli' or a full name) to the canonical species or None.
    Shared by the Witten raw-data check and the grampa.csv check so the two cannot drift."""
    v4 = defaultdict(list)           # (dbaasp id, canonical species) -> [(kind, x, unit key)]
    canon_species = set()
    with open(RAW / "dbaasp" / "peptides_detail.jsonl", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue
            for a in rec.get("targetActivities") or []:
                if (a.get("activityMeasureGroup") or {}).get("name") != "MIC":
                    continue
                o = normalise((a.get("targetSpecies") or {}).get("name"))
                if o.rank != "species":
                    continue
                canon_species.add(o.canonical)
                kind, vals = parse_conc(a.get("concentration"))
                if kind:
                    v4[(rec["id"], o.canonical)].append((kind, vals[0], unit_key((a.get("unit") or {}).get("name"))))

    # 'E. coli' -> 'escherichia coli', only where the initial + epithet is unambiguous
    abbr = defaultdict(set)
    for c in canon_species:
        g, _, s = c.partition(" ")
        if s and " " not in s:
            abbr[(g[:1], s)].add(c)
    amap = {k: next(iter(v)) for k, v in abbr.items() if len(v) == 1}

    def species_of(name):
        m = re.match(r"^([A-Za-z])\. ?([a-z]+)$", name.strip())
        if m:
            return amap.get((m.group(1).lower(), m.group(2)))
        o = normalise(name)
        return o.canonical if o.rank == "species" else None
    return v4, species_of


def main() -> None:
    path = Path(sys.argv[1])
    data = ast.literal_eval(path.read_text(encoding="utf-8"))      # literals only

    v4, species_of = v4_context()

    stored = defaultdict(list)       # (id, canonical species) -> [(value float, unit key)]
    n_rows = n_unjoined = 0
    for seq, e in data.items():
        urls = e.get("url_sources") or []
        m = re.search(r"id=(\d+)", urls[0]) if urls else None
        if not m:
            continue
        pid = int(m.group(1))
        for (bact, strain), v in (e.get("bacteria") or {}).items():
            n_rows += 1
            sp = species_of(bact)
            try:
                val = float(str(v["value"]).strip().rstrip("."))
            except ValueError:
                continue
            if sp:
                stored[(pid, sp)].append((val, unit_key(v["unit"])))
            else:
                n_unjoined += 1

    def eq(a, b):
        return abs(a / b - 1) < 1e-9 if b else a == b

    cls_n = Counter()
    pb_hit, pb_pairs, pb_rows = 0, [], 0
    ctl_hit = ctl_n = 0
    for key, st_rows in stored.items():
        rows = v4.get(key)
        if not rows:
            cls_n["no_v4_mic_pair"] += 1
            continue
        c = pair_class(rows)
        cls_n[c] += 1
        if c == "pure_bound":
            bounds = {(x, u) for k, x, u in rows if k == "bound_gt" and u}
            same_unit = [(v, u) for v, u in st_rows if u]
            pb_rows += len(st_rows)
            if same_unit and bounds:
                pb_pairs.append((same_unit, bounds))
                pb_hit += any(any(u == bu and eq(v, bx) for bx, bu in bounds) for v, u in same_unit)
        elif c == "values_only":
            vals = [(x, u) for k, x, u in rows if k == "value" and u]
            same_unit = [(v, u) for v, u in st_rows if u]
            if vals and same_unit:
                ctl_n += 1
                ctl_hit += any(any(u == vu and eq(v, vx) for vx, vu in vals) for v, u in same_unit)

    # null: give each pure-bound pair another pair's stored values
    rng = np.random.default_rng(SEED)
    stored_lists = [p[0] for p in pb_pairs]
    null = []
    for _ in range(2000):
        perm = rng.permutation(len(pb_pairs))
        h = 0
        for i, j in enumerate(perm):
            sv, bounds = stored_lists[j], pb_pairs[i][1]
            h += any(any(u == bu and eq(v, bx) for bx, bu in bounds) for v, u in sv)
        null.append(h / len(pb_pairs))
    out = {
        "input": {"file": path.name, "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                  "source": "QMAP eval_prev_works/Antimicrobial-Peptides/data/DBAASP.data (Witten & Witten)",
                  "peptide_entries": len(data), "activity_rows": n_rows,
                  "rows_with_unmapped_species": n_unjoined},
        "join": "DBAASP numeric id from url_sources; species by initial+epithet; compared in the row's own unit",
        "stored_pairs_by_v4_class": dict(cls_n),
        "pure_bound_pairs": {"n": len(pb_pairs), "stored_value_equals_a_bound": pb_hit,
                             "rate": pb_hit / len(pb_pairs) if pb_pairs else None,
                             "activity_rows_on_these_pairs": pb_rows,
                             "null_mean": float(np.mean(null)), "null_p97.5": float(np.percentile(null, 97.5)),
                             "null_max": float(np.max(null)), "draws": 2000, "seed": SEED},
        "control_values_only_pairs": {"n": ctl_n, "stored_value_equals_a_value": ctl_hit,
                                     "rate": ctl_hit / ctl_n if ctl_n else None},
    }
    with atomic_open(OUT / "witten_bound_check.json") as fh:
        json.dump(stamped(out), fh, indent=2, ensure_ascii=False)
    print(json.dumps(out, indent=1))
    print("-> witten_bound_check.json")


if __name__ == "__main__":
    main()
