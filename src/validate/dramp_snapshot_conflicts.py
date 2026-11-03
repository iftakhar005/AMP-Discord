"""Conflict cells added, removed or changed between two DRAMP snapshots.

The ref-2 typer is run twice, unchanged, with only DRAMP's source directory
swapped: data/raw/dramp/ (Phase 1, 2026-08-16) vs data/raw/dramp_snapshots/
<date>/. dbAMP and DBAASP are read from the same files both times, so every
difference is attributable to DRAMP's update.

A cell is identified as in the typer's own dedupe: (sequence, activity,
matched organism, negative measurement). Reported per kind (A/B/U):
  added    present only with the new snapshot
  removed  present only with the Phase 1 snapshot
  changed  present in both, but its kind or positive/negative source differs

    .venv\\Scripts\\python.exe -m src.validate.dramp_snapshot_conflicts <snapshot-date>
"""

from __future__ import annotations

import json
import sys
from collections import Counter
from pathlib import Path

from ..conflict import typed_conflicts as tc
from ..utils.config import resolve_path
from ..utils.provenance import stamped

OUT = resolve_path("tables")
REAL_RAW = resolve_path("raw")


class _RawWithDrampSnapshot:
    """RAW / "dramp" -> the snapshot directory; anything else -> the real RAW."""

    def __init__(self, snap: Path):
        self.snap = snap

    def __truediv__(self, name):
        return self.snap if name == "dramp" else REAL_RAW / name


def table(raw) -> dict:
    tc.RAW = raw
    sources = {"dramp": tc.assertions_dramp(), "dbamp": tc.assertions_dbamp(),
               "dbaasp": tc.assertions_dbaasp()}
    out = {}
    for c in tc.type_conflicts(sources):
        k = (c.sequence, c.activity, c.matched_organism, repr(c.negative_measurement))
        out.setdefault(k, (c.kind, c.positive_db, c.negative_db))
    return out


def main() -> None:
    date = sys.argv[1]
    old = table(REAL_RAW)
    new = table(_RawWithDrampSnapshot(REAL_RAW / "dramp_snapshots" / date))
    tc.RAW = REAL_RAW
    added = Counter(new[k][0] for k in set(new) - set(old))
    removed = Counter(old[k][0] for k in set(old) - set(new))
    changed = Counter(f"{old[k][0]}->{new[k][0]}" for k in set(old) & set(new) if old[k] != new[k])
    by_kind = {"phase1": dict(Counter(v[0] for v in old.values())),
               "snapshot": dict(Counter(v[0] for v in new.values()))}
    added_cells = Counter(f"{new[k][0]}|{new[k][1]}(+) vs {new[k][2]}(-)|{k[1]}"
                          for k in set(new) - set(old))
    removed_cells = Counter(f"{old[k][0]}|{old[k][1]}(+) vs {old[k][2]}(-)|{k[1]}"
                            for k in set(old) - set(new))
    print(f"by kind  Phase 1: {by_kind['phase1']}")
    print(f"by kind  {date}: {by_kind['snapshot']}")
    print(f"added {dict(added)}  removed {dict(removed)}  changed {dict(changed)}")
    print("added cells:", dict(added_cells.most_common(12)))
    print("removed cells:", dict(removed_cells.most_common(12)))
    with open(OUT / "dramp_snapshot_conflicts.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({"phase1": "data/raw/dramp/ (2026-08-16)",
                           "snapshot": f"data/raw/dramp_snapshots/{date}/",
                           "typer": "ref-2, unchanged; only DRAMP's directory swapped",
                           "by_kind": by_kind, "added": dict(added), "removed": dict(removed),
                           "changed": dict(changed), "added_cells": dict(added_cells),
                           "removed_cells": dict(removed_cells)}), fh, indent=2)
    print("-> outputs/tables/dramp_snapshot_conflicts.json")


if __name__ == "__main__":
    main()
