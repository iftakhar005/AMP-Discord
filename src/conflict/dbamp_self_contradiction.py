"""Check 3 — how often does dbAMP contradict itself?

dbAMP asserts activity two ways, and they are not reconciled:

  * membership in a per-activity FASTA file  -> "this peptide is antibacterial"
  * an inline value in the bulk Targets cell -> "MIC = >64 ug/ml against E. coli"

A peptide can be listed in `dbAMP_Antibacterial.fasta` while dbAMP's own Targets
column records no inhibition for it. That is a single database disagreeing with
itself, using data it already holds.

It matters for two reasons. It is the cleanest possible demonstration that a
curated activity label and the measurement behind it can come apart — no
cross-database comparison, no organism matching, no interpretation. And it means
any pipeline that reads dbAMP's FASTA files (which is what most consumers do)
inherits labels the same database's own measurements do not support.

Run:  .venv\\Scripts\\python.exe -m src.conflict.dbamp_self_contradiction
"""

from __future__ import annotations

import io
import json
import zipfile
from collections import Counter, defaultdict

import openpyxl

from ..utils.provenance import require_fixed_map, stamped
from ..utils.config import REPO_ROOT, resolve_path
from .axes import activity_state, target_axis
from .typed_conflicts import (
    ACTIVITY_FILE_MAP,
    _read_fasta_seqs,
    measurement_key,
    parse_dbamp_measurement,
)

RAW = resolve_path("raw")
OUT = resolve_path("tables")


def main() -> None:
    require_fixed_map(__name__)
    base = RAW / "dbamp"

    # 1. Which sequences does each activity FASTA claim?
    claimed: dict[str, set[str]] = defaultdict(set)
    for fname, activity in ACTIVITY_FILE_MAP.items():
        path = base / "activity" / fname
        if not path.exists():
            continue
        for seq in _read_fasta_seqs(path):
            if seq:
                claimed[activity].add(seq)

    # 2. What do dbAMP's own Targets measurements say per (sequence, activity)?
    positive: dict[tuple[str, str], list[str]] = defaultdict(list)
    negative: dict[tuple[str, str], list[str]] = defaultdict(list)

    with zipfile.ZipFile(base / "dbAMP2024.zip") as zf:
        data = zf.read("dbAMP2024/dbAMP3_pepinfo.xlsx")
    wb = openpyxl.load_workbook(io.BytesIO(data), read_only=True)
    ws = wb[wb.sheetnames[0]]
    it = ws.iter_rows(values_only=True)
    header = list(next(it))
    i_seq, i_tgt, i_id = (header.index("Seq"), header.index("Targets"),
                          header.index("dbAMP_ID"))

    for row in it:
        if not row[i_seq] or not row[i_tgt]:
            continue
        seq = str(row[i_seq]).strip()
        for part in str(row[i_tgt]).split("&&"):
            if not part.strip():
                continue
            axis = target_axis(part)
            if axis in {"mammalian", "unknown"}:
                continue
            measure, value, unit = parse_dbamp_measurement(part)
            if measure is None:
                continue
            st = activity_state(value, None, unit)
            if st is None:
                continue
            bucket = positive if st == "positive" else negative
            bucket[(seq, axis)].append(f"{row[i_id]}: {part.strip()[:80]}")
    wb.close()

    # 3. Self-contradiction: claimed active in a FASTA, own measurements all
    #    say no inhibition for that same activity.
    strict: list[dict] = []          # every measurement negative
    mixed: list[dict] = []           # some negative, some positive
    per_activity = Counter()

    for activity, seqs in claimed.items():
        for seq in seqs:
            neg = negative.get((seq, activity))
            if not neg:
                continue
            pos = positive.get((seq, activity))
            row = {
                "sequence": seq,
                "activity": activity,
                "n_negative_measurements": len(neg),
                "n_positive_measurements": len(pos or []),
                "evidence": neg[:3],
            }
            if pos:
                mixed.append(row)
            else:
                strict.append(row)
                per_activity[activity] += 1

    strict_seqs = {r["sequence"] for r in strict}
    mixed_seqs = {r["sequence"] for r in mixed}
    total_claimed = len({s for seqs in claimed.values() for s in seqs})

    print("=" * 78)
    print("CHECK 3 — dbAMP self-contradiction")
    print("=" * 78)
    print(f"\n  sequences claimed active by at least one dbAMP activity FASTA : "
          f"{total_claimed:,}")
    print(f"\n  STRICT self-contradictions (every dbAMP measurement for that")
    print(f"  activity says no inhibition, yet the FASTA lists it as active):")
    print(f"      {len(strict):,} (sequence, activity) pairs")
    print(f"      {len(strict_seqs):,} distinct sequences "
          f"({len(strict_seqs)/max(total_claimed,1)*100:.2f}% of claimed)")
    for act, n in per_activity.most_common():
        print(f"        {act:<16} {n:,}")

    print(f"\n  MIXED (dbAMP holds both an active and an inactive measurement")
    print(f"  for the same peptide and activity):")
    print(f"      {len(mixed):,} pairs, {len(mixed_seqs):,} distinct sequences")

    print("\n  examples of strict self-contradiction:")
    for r in strict[:6]:
        print(f"    [{r['activity']}] {r['sequence'][:44]}")
        for e in r["evidence"][:2]:
            print(f"        {e}")

    report = {
        "sequences_claimed_active": total_claimed,
        "strict_self_contradictions": len(strict),
        "strict_distinct_sequences": len(strict_seqs),
        "strict_pct_of_claimed": len(strict_seqs) / max(total_claimed, 1) * 100,
        "strict_by_activity": dict(per_activity),
        "mixed_pairs": len(mixed),
        "mixed_distinct_sequences": len(mixed_seqs),
        "examples_strict": strict[:40],
        "examples_mixed": mixed[:20],
    }
    out_path = OUT / "dbamp_self_contradiction.json"
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(stamped(report), fh, indent=2, ensure_ascii=False)
    print(f"\n  full report -> {out_path.relative_to(REPO_ROOT)}")


if __name__ == "__main__":
    main()
