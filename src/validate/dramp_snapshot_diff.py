"""Diff two DRAMP snapshots record by record.

Phase 1 cache: data/raw/dramp/ (2026-08-16). Re-pull: data/raw/dramp_snapshots/<date>/.
Reports, per file: column changes (a new structured-activity column would
appear here), DRAMP IDs added and removed, and for IDs present in both, which
fields changed. Field-level changes to Activity, Target_Organism,
Hemolytic_activity, Cytotoxicity and Sequence are the ones the conflict table
reads.

    .venv\\Scripts\\python.exe -m src.validate.dramp_snapshot_diff <snapshot-date>
"""

from __future__ import annotations

import json
import sys
from collections import Counter

import openpyxl

from ..utils.config import resolve_path
from ..utils.provenance import stamped

RAW = resolve_path("raw")
OUT = resolve_path("tables")
FILES = ["general_amps.xlsx", "clinical_amps.xlsx", "patent_amps.xlsx"]
READ_FIELDS = ["Sequence", "Activity", "Target_Organism", "Hemolytic_activity",
               "Cytotoxicity", "Pubmed_ID"]


def load(path):
    wb = openpyxl.load_workbook(path, read_only=True)
    ws = wb[wb.sheetnames[0]]
    it = ws.iter_rows(values_only=True)
    header = [str(h) if h is not None else "" for h in next(it)]
    rows = {}
    for row in it:
        rid = row[header.index("DRAMP_ID")] if "DRAMP_ID" in header else None
        if rid:
            rows[str(rid).strip()] = {h: ("" if v is None else str(v)) for h, v in zip(header, row)}
    wb.close()
    return header, rows


def main() -> None:
    date = sys.argv[1]
    new_dir = RAW / "dramp_snapshots" / date
    result = {}
    for f in FILES:
        h0, r0 = load(RAW / "dramp" / f)
        h1, r1 = load(new_dir / f)
        added = sorted(set(r1) - set(r0))
        removed = sorted(set(r0) - set(r1))
        changed = Counter()
        changed_ids = {k: [] for k in READ_FIELDS}
        for rid in set(r0) & set(r1):
            for col in set(h0) | set(h1):
                if r0[rid].get(col, "") != r1[rid].get(col, ""):
                    changed[col] += 1
                    if col in changed_ids and len(changed_ids[col]) < 15:
                        changed_ids[col].append(rid)
        result[f] = {
            "records_phase1": len(r0), "records_snapshot": len(r1),
            "columns_added": [c for c in h1 if c not in h0],
            "columns_removed": [c for c in h0 if c not in h1],
            "ids_added": len(added), "ids_removed": len(removed),
            "ids_added_range": [added[0], added[-1]] if added else None,
            "ids_removed_list": removed[:50],
            "fields_changed_on_shared_ids": dict(changed.most_common()),
            "example_ids_changed": {k: v for k, v in changed_ids.items() if v},
        }
        print(f"\n{f}: {len(r0):,} -> {len(r1):,} records; +{len(added):,} / -{len(removed):,} ids")
        print(f"  columns added {result[f]['columns_added']}  removed {result[f]['columns_removed']}")
        print(f"  fields changed on shared ids: {dict(changed.most_common(12))}")
    with open(OUT / "dramp_snapshot_diff.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({"phase1": "data/raw/dramp/ (2026-08-16)",
                           "snapshot": f"data/raw/dramp_snapshots/{date}/",
                           "files": result}), fh, indent=2, ensure_ascii=False)
    print("\n-> outputs/tables/dramp_snapshot_diff.json")


if __name__ == "__main__":
    main()
