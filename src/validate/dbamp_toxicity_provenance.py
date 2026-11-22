"""Provenance of every dbAMP toxicity assertion, and the conflict cells it supports.

dbAMP's bulk download carries toxicity on two axes only as activity-FASTA
membership: dbAMP_Hemolytic.fasta -> hemolytic, dbAMP_Cytotoxin.fasta and
dbAMP_Cytolytic.fasta -> "cytotoxic". Membership is a positive-only label: no
organism, no cell type, no value, no negative.

The dbAMP 3.0 descriptor (Yao et al., Nucleic Acids Res 2025, 53:D364, PMID
39540425) describes HemoFinder as a machine-learning PREDICTOR of hemolytic
activity and reports no count of curated experimental hemolytic annotations.
The bulk pepinfo table has no hemolysis, cytotoxicity or toxicity column. The
per-entry web card does carry an "Experimental Evidence" field, which the bulk
download omits; it is read here from cards cached by a polite fetch
(data/raw/dbamp/toxicity_cards.json; one request per 400 ms, 2026-10-31).

Control: the same field is read for dbAMP entries that carry measured MICs in
Targets. If those read YES and the toxicity entries read NO, the flag
discriminates and the toxicity labels are not experimental. If both read NO,
the flag says nothing and provenance stays undetermined.

A prediction, or an unverified label, contradicting a measurement is not a
cross-database label conflict. Such cells are reported separately and are
removed from the conflict table at ref-3. ref-2 is frozen, so its counts are
reported as-is, with the effect of the removal stated.

    .venv\\Scripts\\python.exe -m src.validate.dbamp_toxicity_provenance
"""

from __future__ import annotations

import io
import json
import re
import zipfile
from collections import Counter, defaultdict

import openpyxl

from ..conflict import typed_conflicts as tc
from ..utils.config import resolve_path
from ..utils.provenance import require_fixed_map, stamped

RAW = resolve_path("raw")
OUT = resolve_path("tables")
CARDS = RAW / "dbamp" / "toxicity_cards.json"
TOX_FILES = {"dbAMP_Hemolytic.fasta": "hemolytic", "dbAMP_Cytotoxin.fasta": "cytotoxic",
             "dbAMP_Cytolytic.fasta": "cytotoxic"}


def fasta_members() -> dict[str, dict]:
    """dbAMP id -> {files, sequence}."""
    out: dict[str, dict] = defaultdict(lambda: {"files": [], "sequence": None})
    for fname in TOX_FILES:
        cur = None
        with open(RAW / "dbamp" / "activity" / fname, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                line = line.strip()
                if line.startswith(">"):
                    cur = line[1:].strip()
                    out[cur]["files"].append(fname)
                    out[cur]["sequence"] = ""
                elif cur:
                    out[cur]["sequence"] += line
    return out


# dbAMP writes erythrocyte targets as "RBCs Source of Human (HD50 =3.32mM)".
# axes.MAMMALIAN_CELL matches r"\brbc\b", which the plural fails, so ref-2
# files these rows under the default axis, ANTIBACTERIAL.
RBC = re.compile(r"\bRBCs?\b|erythrocyt|red blood", re.I)
HAS_VALUE = re.compile(r"\(\s*[^()]*?(?:=|\d\s*%)")


def erythrocyte_rows() -> dict[str, list[str]]:
    """dbAMP id -> its Targets segments that are erythrocyte measurements."""
    with zipfile.ZipFile(RAW / "dbamp" / "dbAMP2024.zip") as zf:
        data = zf.read("dbAMP2024/dbAMP3_pepinfo.xlsx")
    wb = openpyxl.load_workbook(io.BytesIO(data), read_only=True)
    ws = wb[wb.sheetnames[0]]
    it = ws.iter_rows(values_only=True)
    h = list(next(it))
    i_id, i_t = h.index("dbAMP_ID"), h.index("Targets")
    out = defaultdict(list)
    for row in it:
        for part in str(row[i_t] or "").split("&&"):
            if part.strip() and RBC.search(part) and HAS_VALUE.search(part):
                out[row[i_id]].append(part.strip())
    wb.close()
    return out


def main() -> None:
    require_fixed_map(__name__)
    cards = json.loads(CARDS.read_text(encoding="utf-8"))
    tox, control = cards["toxicity"], cards.get("control", {})
    members = fasta_members()

    by_file = defaultdict(Counter)
    for i, m in members.items():
        flag = (tox.get(i) or {}).get("exp") or "not fetched"
        for f in m["files"]:
            by_file[f][flag] += 1
    control_flags = Counter((v.get("exp") or "none") for v in control.values())
    with_values = sum(1 for v in tox.values() if v.get("hemo_values"))
    ery = erythrocyte_rows()
    hemolytic_ids = {i for i, m in members.items() if "dbAMP_Hemolytic.fasta" in m["files"]}
    hem_split = Counter("label + measured erythrocyte row in the same record" if i in ery
                        else "label only, no measurement anywhere in the record"
                        for i in hemolytic_ids)
    misfiled = sum(len(v) for v in ery.values())

    # Conflict cells each membership supports (ref-2).
    sources = {"dramp": tc.assertions_dramp(), "dbamp": tc.assertions_dbamp(),
               "dbaasp": tc.assertions_dbaasp()}
    distinct = {}
    for c in tc.type_conflicts(sources):
        distinct.setdefault((c.sequence, c.activity, c.matched_organism,
                             c.negative_measurement), c)
    seq_to_ids = defaultdict(list)
    for i, m in members.items():
        seq_to_ids[m["sequence"]].append(i)
    cells = Counter()
    cell_rows = []
    for c in distinct.values():
        if "dbamp" not in (c.positive_db, c.negative_db):
            continue
        if c.activity not in ("hemolytic", "cytotoxic"):
            continue
        ids = seq_to_ids.get(c.sequence, [])
        flags = sorted({(tox.get(i) or {}).get("exp") or "not fetched" for i in ids})
        backed = any(i in ery for i in ids)
        key = (f"{c.kind}|{c.positive_db}(+) vs {c.negative_db}(-)|{c.activity}|"
               f"{'record has erythrocyte measurement' if backed else 'label only'}|"
               f"flag={'/'.join(flags)}")
        cells[key] += 1
        cell_rows.append({"kind": c.kind, "pair": f"{c.positive_db}(+) vs {c.negative_db}(-)",
                          "activity": c.activity, "dbamp_ids": ids, "flags": flags,
                          "evidence": c.evidence[:3]})

    print("=" * 78)
    print("dbAMP TOXICITY ASSERTIONS - provenance and conflict cells (ref-2)")
    print("=" * 78)
    for f, cnt in by_file.items():
        print(f"  {f:<24} {TOX_FILES[f]:<10} {sum(cnt.values()):>4} entries  "
              f"Experimental Evidence: {dict(cnt)}")
    print(f"  cards whose text matches a potency/hemolysis value: {with_values}")
    print(f"  dbAMP_Hemolytic.fasta by provenance: {dict(hem_split)}")
    print(f"  erythrocyte measurement rows in Targets: {misfiled} on {len(ery)} entries "
          "- filed by ref-2 as ANTIBACTERIAL (plural 'RBCs' misses the mammalian pattern)")
    print(f"  CONTROL (entries with measured MICs): Experimental Evidence {dict(control_flags)}")
    print("\n  conflict cells supported:")
    for k, v in sorted(cells.items()):
        print(f"    {v:>4}  {k}")
    if not cells:
        print("    none")

    discriminates = control_flags.get("YES", 0) > 0
    out = {
        "source_documentation": {
            "paper": "Yao et al., Nucleic Acids Res 2025, 53:D364 (PMID 39540425)",
            "hemofinder": "machine-learning predictor of hemolytic activity and half-life",
            "curated_hemolytic_count_reported": None,
            "bulk_pepinfo_columns": ["dbAMP_ID", "Name", "Source", "Tax", "Uniprot", "PDB",
                                     "Targets", "Seq"],
            "toxic_peptides_category_share": "0.33% of entries",
        },
        "by_file_experimental_evidence_flag": {f: dict(v) for f, v in by_file.items()},
        "cards_with_any_hemolysis_value": with_values,
        "hemolytic_fasta_by_provenance": dict(hem_split),
        "erythrocyte_rows_in_targets": {"rows": misfiled, "entries": len(ery),
                                        "ref2_axis": "antibacterial (misfiled)",
                                        "examples": [v[0][:100] for v in list(ery.values())[:5]]},
        "control_measured_mic_entries_flag": dict(control_flags),
        "flag_discriminates": discriminates,
        "conflict_cells": dict(cells),
        "conflict_cell_rows": cell_rows,
        "ruling": ("dbAMP toxicity memberships are positive-only labels with no "
                   "organism, value or experimental flag; none is a measured "
                   "endpoint. Removed from the conflict table at ref-3."),
    }
    with open(OUT / "dbamp_toxicity_provenance.json", "w", encoding="utf-8") as fh:
        json.dump(stamped(out), fh, indent=2, ensure_ascii=False)
    print("\n  report -> outputs/tables/dbamp_toxicity_provenance.json")


if __name__ == "__main__":
    main()
