"""Partition contradictions by whether their evidence predates the oldest snapshot.

Replaces the propagation-failure framing, which is not measurable: DBAASP was
only ever pulled live, so its 2024 state is unknown. What IS measurable is
whether the evidence on both sides of a contradiction was published before the
oldest snapshot in the study, dbAMP's 2024-09-02 build. A contradiction whose
evidence all predates it rests on evidence available to every source for years
and is immune to the snapshot-age objection.

Dating: every PMID on either side of a contradiction is dated from NCBI PubMed
(E-utilities esummary, cached), one authority for all three sources. A side
with no PMID cannot be dated (dbAMP assertions carry none in the bulk data).

  Type A   the typer records the PMIDs of the matched positive/negative pair
  Type B/U the typer records none; the union of PMIDs over each side's
           assertions for that sequence and activity is used instead and
           labelled as the looser measure

Partitions:
  pre_snapshot     every PMID on both sides published before 2024-09
  post_snapshot    some PMID on some side published 2024-09 or later
  undatable        a side has no PMID, or a PMID has no resolvable date

Run against a chosen DRAMP snapshot (default: Phase 1).

    .venv\\Scripts\\python.exe -m src.validate.evidence_dating [snapshot-date]
"""

from __future__ import annotations

import json
import re
import sys
import time
from collections import Counter, defaultdict

import requests

from ..conflict import typed_conflicts as tc
from ..utils.config import resolve_path
from ..utils.provenance import stamped
from .dramp_snapshot_conflicts import REAL_RAW, _RawWithDrampSnapshot

OUT = resolve_path("tables")
CACHE = resolve_path("raw") / "ncbi" / "pubmed_dates.json"
CUTOFF = (2024, 9)          # dbAMP build 2024-09-02, the oldest snapshot
MONTHS = {m: i for i, m in enumerate(
    ["jan", "feb", "mar", "apr", "may", "jun", "jul", "aug", "sep", "oct", "nov", "dec"], 1)}


def pub_dates(pmids: set[str]) -> dict:
    cache = json.loads(CACHE.read_text(encoding="utf-8")) if CACHE.exists() else {}
    todo = sorted(p for p in pmids if p not in cache)
    sess = requests.Session()
    for i in range(0, len(todo), 200):
        batch = todo[i:i + 200]
        r = sess.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
                     params={"db": "pubmed", "id": ",".join(batch), "retmode": "json",
                             "tool": "amp-discord"}, timeout=60)
        r.raise_for_status()
        res = r.json().get("result", {})
        for p in batch:
            cache[p] = (res.get(p) or {}).get("pubdate") or ""
        time.sleep(0.4)
        CACHE.parent.mkdir(parents=True, exist_ok=True)
        CACHE.write_text(json.dumps(cache), encoding="utf-8")
    return cache


def ym(pubdate: str):
    m = re.match(r"(\d{4})(?:\s+([A-Za-z]{3}))?", pubdate or "")
    if not m:
        return None
    return (int(m.group(1)), MONTHS.get((m.group(2) or "").lower(), 1))


def main() -> None:
    date = sys.argv[1] if len(sys.argv) > 1 else None
    tc.RAW = _RawWithDrampSnapshot(REAL_RAW / "dramp_snapshots" / date) if date else REAL_RAW
    sources = {"dramp": tc.assertions_dramp(), "dbamp": tc.assertions_dbamp(),
               "dbaasp": tc.assertions_dbaasp()}
    tc.RAW = REAL_RAW
    distinct = {}
    for c in tc.type_conflicts(sources):
        distinct.setdefault((c.sequence, c.activity, c.matched_organism,
                             c.negative_measurement), c)

    def side_pmids(db, seq, act, state):
        return {p for a in sources[db].get(seq, []) if a.activity == act and a.state == state
                for p in a.pmids}

    sides = []
    for c in distinct.values():
        if c.kind == "A_same_organism":
            pos, neg, basis = set(c.positive_pmids), set(c.negative_pmids), "matched_pair"
        else:
            pos = side_pmids(c.positive_db, c.sequence, c.activity, "positive")
            neg = side_pmids(c.negative_db, c.sequence, c.activity, "negative")
            basis = "union_of_side_assertions"
        sides.append((c, pos, neg, basis))

    dates = pub_dates({p for _, a, b, _ in sides for p in a | b})
    part = defaultdict(Counter)
    cells = defaultdict(Counter)
    for c, pos, neg, basis in sides:
        if not pos or not neg:
            k = "undatable"
        else:
            ds = [ym(dates.get(p, "")) for p in pos | neg]
            if any(d is None for d in ds):
                k = "undatable"
            elif all(d < CUTOFF for d in ds):
                k = "pre_snapshot"
            else:
                k = "post_snapshot"
        part[c.kind][k] += 1
        cells[f"{c.kind}|{k}"][f"{c.positive_db}(+) vs {c.negative_db}(-)"] += 1

    print(f"DRAMP snapshot: {date or 'Phase 1 (2026-08-16)'}; cut-off {CUTOFF[0]}-{CUTOFF[1]:02d}")
    for kind in ("A_same_organism", "B_different_organism", "U_undetermined"):
        print(f"  {kind:<22} {dict(part[kind])}")
    with open(OUT / f"evidence_dating{'_' + date if date else ''}.json", "w",
              encoding="utf-8") as fh:
        json.dump(stamped({
            "cutoff": "published before 2024-09 (dbAMP build 2024-09-02, the oldest snapshot)",
            "dramp_snapshot": date or "phase1-2026-08-16",
            "dating_authority": "NCBI PubMed esummary pubdate",
            "type_a_basis": "PMIDs of the matched positive/negative pair",
            "type_b_u_basis": "union of PMIDs over each side's assertions (looser)",
            "by_kind": {k: dict(v) for k, v in part.items()},
            "by_kind_partition_pair": {k: dict(v) for k, v in cells.items()},
            "pmids_dated": len(dates)}), fh, indent=2)
    print("-> outputs/tables/evidence_dating.json")


if __name__ == "__main__":
    main()
