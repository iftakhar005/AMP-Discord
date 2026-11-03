"""Our DBAASP hemolysis rule vs QMAP's, and which of our verdicts would change.

OURS (ref-2, axes.hemolysis_state): every DBAASP erythrocyte row of ANY species
(the erythrocyte selection is reviewed and correct, but it includes fish,
chicken, lizard and other non-mammalian red cells). Per row: a ">X" dose or a
"not active" note -> negative; 0% lysis -> negative; >= 50% lysis at a numeric
dose -> positive; anything between -> no verdict. Rows are separate assertions.

QMAP (Lavertu et al., Sci Rep 16:25387, 2026): HC50 measurements on MAMMALIAN
erythrocytes only. If a human-erythrocyte measurement exists it is used
directly; otherwise IQR-filtered averaging of the other mammalian values. Bounds
are treated as measurements. Mapped onto our threshold, per sequence: any
numeric HC50 among the selected rows -> positive (50% lysis was reached); every
selected row a ">X" bound -> negative; no HC50 row -> no verdict.

Reported:
  - where the two definitions differ, by sequence:
      non_mammalian_only        our verdict rests only on non-mammalian red cells
      non_hc50_only             our verdict rests only on rows QMAP ignores
                                (sub-50% or 0% readings at a dose, notes)
      human_vs_other_mammal     human and other-mammal rows disagree: QMAP takes
                                the human value
  - per-sequence verdict under each rule, and the cross-tabulation
  - for every hemolytic conflict cell with DBAASP on one side, whether the
    DBAASP-side polarity survives QMAP's rule

    .venv\\Scripts\\python.exe -m src.validate.hemolysis_vs_qmap
"""

from __future__ import annotations

import json
import re
from collections import Counter, defaultdict

from ..conflict import typed_conflicts as tc
from ..conflict.axes import ERYTHROCYTE, hemolysis_state
from ..utils.config import resolve_path
from ..utils.provenance import stamped

RAW = resolve_path("raw")
OUT = resolve_path("tables")
NON_MAMMAL = re.compile(r"chicken|fish|tilapia|trout|salmon|cod\b|bass|croaker|hagfish|"
                        r"lizard|bird|duck|frog|carp|turkey", re.I)
HUMAN = re.compile(r"\bhuman\b", re.I)
HC50 = re.compile(r"^\s*50\s*%", re.I)


def per_sequence():
    seqs = defaultdict(list)
    with open(RAW / "dbaasp" / "peptides_detail.jsonl", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue
            seq = str(rec.get("sequence") or "").strip()
            for h in rec.get("hemoliticCytotoxicActivities") or []:
                cell = str((h.get("targetCell") or {}).get("name") or "")
                if not ERYTHROCYTE.search(cell):
                    continue
                seqs[seq].append({
                    "cell": cell, "ours": hemolysis_state(h),
                    "hc50": bool(HC50.match(str(h.get("activityMeasureForLysisValue") or ""))),
                    "bound": str(h.get("concentration") or "").strip().startswith(">"),
                    "mammal": not NON_MAMMAL.search(cell), "human": bool(HUMAN.search(cell))})
    return seqs


def ours_of(rows):
    v = {r["ours"] for r in rows} - {None}
    return "both" if v == {"positive", "negative"} else (v.pop() if v else "none")


def qmap_of(rows):
    sel = [r for r in rows if r["mammal"] and r["hc50"]]
    hum = [r for r in sel if r["human"]]
    sel = hum or sel
    if not sel:
        return "none"
    return "negative" if all(r["bound"] for r in sel) else "positive"


def main() -> None:
    seqs = per_sequence()
    cross, flags = Counter(), Counter()
    q_of = {}
    for seq, rows in seqs.items():
        o, q = ours_of(rows), qmap_of(rows)
        q_of[seq] = q
        cross[f"ours={o}|qmap={q}"] += 1
        verdict_rows = [r for r in rows if r["ours"]]
        if verdict_rows and all(not r["mammal"] for r in verdict_rows):
            flags["non_mammalian_only"] += 1
        if verdict_rows and all(not r["hc50"] for r in verdict_rows):
            flags["non_hc50_only"] += 1
        hum = {r["ours"] for r in rows if r["human"] and r["ours"]}
        oth = {r["ours"] for r in rows if r["mammal"] and not r["human"] and r["ours"]}
        if hum and oth and hum != oth:
            flags["human_vs_other_mammal"] += 1

    # Hemolytic conflict cells with DBAASP on one side: does that side survive?
    sources = {"dramp": tc.assertions_dramp(), "dbamp": tc.assertions_dbamp(),
               "dbaasp": tc.assertions_dbaasp()}
    seen = {}
    for c in tc.type_conflicts(sources):
        seen.setdefault((c.sequence, c.activity, c.matched_organism, c.negative_measurement), c)
    cells = Counter()
    for c in seen.values():
        if c.activity != "hemolytic" or "dbaasp" not in (c.positive_db, c.negative_db):
            continue
        side = "positive" if c.positive_db == "dbaasp" else "negative"
        q = q_of.get(c.sequence, "none")
        status = "survives" if q == side else "removed" if q == "none" else "flips"
        cells[f"{c.kind}|dbaasp side {side}|{status}"] += 1

    agree = sum(v for k, v in cross.items()
                if k.split("|")[0][5:] == k.split("|")[1][5:])
    print(f"DBAASP sequences with erythrocyte rows: {len(seqs):,}  same verdict under both: {agree:,}")
    for k, v in cross.most_common():
        print(f"  {v:>6,}  {k}")
    print(f"definition differences (sequences): {dict(flags)}")
    print(f"hemolytic conflict cells with a DBAASP side: {dict(cells)}")
    with open(OUT / "hemolysis_vs_qmap.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({"sequences": len(seqs), "same_verdict": agree,
                           "cross_tab": dict(cross), "definition_differences": dict(flags),
                           "conflict_cells_dbaasp_side": dict(cells)}), fh, indent=2)
    print("-> outputs/tables/hemolysis_vs_qmap.json")


if __name__ == "__main__":
    main()
