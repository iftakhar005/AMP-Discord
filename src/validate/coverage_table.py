"""Per-axis, per-database coverage: what each source can express, and where from.

Every count in the paper depends on what each database is ABLE to say on each
axis. A database that records a label but no measurement cannot contradict a
measurement on the same footing. One that cannot express a negative can only
ever be the positive side. A prediction contradicting a measurement is model
error, not a label conflict. This table makes those limits explicit.

For each database (DRAMP primary, DBAASP, dbAMP) and each axis (antibacterial,
hemolytic, cytotoxic), counted per ENTRY (record):

    organism_level_measurement  >= 1 measured value or bound against a named
                                organism / cell type on that axis
    label_only                  an activity label on the axis with no such
                                measurement
    carries_negative            entries actually carrying a negative on the
                                axis (a bound, a 0% / sub-threshold reading, a
                                denial), by the pinned ref-2 rules
    format_can_express_negative whether the source's format can say "inactive"
                                on that axis at all
    in_conflict_table           whether ref-2 emits the axis for this source
    provenance                  measured / predicted / re-published, as far as
                                the source documents it

    .venv\\Scripts\\python.exe -m src.validate.coverage_table
"""

from __future__ import annotations

import io
import json
import re
import zipfile
from collections import Counter

import openpyxl

from ..conflict import dramp_terms
from ..conflict.axes import ERYTHROCYTE, MAMMALIAN_CELL, activity_state, hemolysis_state, target_axis
from ..conflict.dramp_evidence import axis_measurements, parse
from ..conflict.typed_conflicts import ACTIVITY_FILE_MAP, _read_fasta_seqs
from ..utils.config import load_config, resolve_path
from ..utils.provenance import require_fixed_map, stamped

RAW = resolve_path("raw")
OUT = resolve_path("tables")
AXES = ("antibacterial", "hemolytic", "cytotoxic")


def dramp() -> dict:
    cfg = load_config()["strata"]["dramp"]
    files = {"general": "general_amps.xlsx", "clinical": "clinical_amps.xlsx"}
    c = {a: Counter() for a in AXES}
    n = 0
    for stratum in cfg["primary"]:
        wb = openpyxl.load_workbook(RAW / "dramp" / files[stratum], read_only=True)
        ws = wb[wb.sheetnames[0]]
        it = ws.iter_rows(values_only=True)
        h = list(next(it))
        ix = {k: h.index(k) for k in h if k}

        def col(row, name):
            return row[ix[name]] if name in ix else None

        for row in it:
            if not row[ix["DRAMP_ID"]] or not row[ix["Sequence"]]:
                continue
            n += 1
            act = str(col(row, "Activity") or "")
            entries = parse(col(row, "Target_Organism"))
            # antibacterial
            st = dramp_terms.dramp_activity_states(act).get("antibacterial")
            ms = axis_measurements(entries, "antibacterial")
            if ms:
                c["antibacterial"]["organism_level_measurement"] += 1
            elif st == "positive":
                c["antibacterial"]["label_only"] += 1
            if st == "negative" or any(m.kind == "bound" for m in ms):
                c["antibacterial"]["carries_negative"] += 1
            # hemolytic: a curated free-text reading of a published measurement
            hs = dramp_terms.dramp_hemolysis_state(col(row, "Hemolytic_activity"))
            if hs != "unlabelled":
                c["hemolytic"]["organism_level_measurement"] += 1
            if hs == "negative":
                c["hemolytic"]["carries_negative"] += 1
            # cytotoxic
            cs_col = dramp_terms.dramp_cytotoxicity_state(col(row, "Cytotoxicity"))
            cs = dramp_terms.dramp_cytotoxic_state(act, col(row, "Cytotoxicity"))
            if cs_col != "unlabelled":
                c["cytotoxic"]["organism_level_measurement"] += 1
            elif cs == "positive":
                c["cytotoxic"]["label_only"] += 1
            if cs == "negative":
                c["cytotoxic"]["carries_negative"] += 1
        wb.close()
    return {"entries": n, "axes": {a: dict(v) for a, v in c.items()}}


def dbaasp() -> dict:
    c = {a: Counter() for a in AXES}
    n = 0
    with open(RAW / "dbaasp" / "peptides_detail.jsonl", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue
            n += 1
            bact = [a for a in rec.get("targetActivities") or []
                    if target_axis((a.get("targetSpecies") or {}).get("name")) == "antibacterial"]
            if bact:
                c["antibacterial"]["organism_level_measurement"] += 1
                if any(activity_state(a.get("concentration"), a.get("note"),
                                      (a.get("unit") or {}).get("name")) == "negative"
                       for a in bact):
                    c["antibacterial"]["carries_negative"] += 1
            hc = rec.get("hemoliticCytotoxicActivities") or []
            ery = [h for h in hc if ERYTHROCYTE.search(str((h.get("targetCell") or {}).get("name") or ""))]
            other = [h for h in hc if h not in ery
                     and MAMMALIAN_CELL.search(str((h.get("targetCell") or {}).get("name") or "cells"))]
            if ery:
                c["hemolytic"]["organism_level_measurement"] += 1
                if any(hemolysis_state(h) == "negative" for h in ery):
                    c["hemolytic"]["carries_negative"] += 1
            if other:
                c["cytotoxic"]["organism_level_measurement"] += 1
                # No pinned cytotoxic rule for DBAASP rows (not ingested by
                # ref-2); a ">X" dose is counted as a negative, approximately.
                if any(str(h.get("concentration") or "").lstrip().startswith(">")
                       for h in other):
                    c["cytotoxic"]["carries_negative_approx"] += 1
    return {"entries": n, "axes": {a: dict(v) for a, v in c.items()}}


def dbamp() -> dict:
    zp = RAW / "dbamp" / "dbAMP2024.zip"
    with zipfile.ZipFile(zp) as zf:
        data = zf.read("dbAMP2024/dbAMP3_pepinfo.xlsx")
    wb = openpyxl.load_workbook(io.BytesIO(data), read_only=True)
    ws = wb[wb.sheetnames[0]]
    it = ws.iter_rows(values_only=True)
    h = list(next(it))
    i_id, i_t, i_seq = h.index("dbAMP_ID"), h.index("Targets"), h.index("Seq")
    seq_of, targets = {}, {}
    for row in it:
        if row[i_id]:
            seq_of[row[i_id]] = str(row[i_seq] or "").strip()
            targets[row[i_id]] = str(row[i_t] or "")
    wb.close()

    def fasta_ids(axis):
        ids = set()
        for fname, a in ACTIVITY_FILE_MAP.items():
            if a != axis:
                continue
            with open(RAW / "dbamp" / "activity" / fname, encoding="utf-8", errors="replace") as fh:
                ids |= {l[1:].strip() for l in fh if l.startswith(">")}
        return ids

    c = {a: Counter() for a in AXES}
    ab_label = fasta_ids("antibacterial")
    for i, t in targets.items():
        parts = [p for p in t.split("&&") if p.strip()]
        bact = [p for p in parts if target_axis(p) == "antibacterial"]
        measured = [p for p in bact if re.search(r"\(\s*\w+\s*=", p)]
        if measured:
            c["antibacterial"]["organism_level_measurement"] += 1
            if any(re.search(r"=\s*>|>\s*\d", p) for p in measured):
                c["antibacterial"]["carries_negative"] += 1
        elif bact:
            c["antibacterial"]["organism_listed_no_value"] += 1
        if i in ab_label and not measured:
            c["antibacterial"]["label_only"] += 1
    c["hemolytic"]["label_only"] = len(fasta_ids("hemolytic"))
    c["cytotoxic"]["label_only_toxicity_category"] = len(fasta_ids("cytotoxic"))

    # Mammalian-cell endpoints that sit inside Targets. ref-2 drops every
    # segment target_axis() calls "mammalian", so none is ingested. Counted so
    # "no cytotoxicity field" is not read as "no mammalian-cell data".
    cancer = re.compile(r"cancer|carcinom|tumou?r|leukemi|lymphom|melanom|sarcom"
                        r"|hela|mcf|a549|jurkat|hl-?60|k562|hepg2", re.I)
    has_val = re.compile(r"\(\s*[^()]*?(?:=|\d\s*%)")
    ery_ids, other_ids, cancer_ids = set(), set(), set()
    # Erythrocyte rows are matched directly, NOT through target_axis(): dbAMP
    # writes "RBCs Source of Human (...)", the plural fails axes' \brbc\b, and
    # ref-2 files these rows as antibacterial (see dbamp_toxicity_provenance).
    rbc = re.compile(r"\bRBCs?\b|erythrocyt|red blood", re.I)
    for i, t in targets.items():
        for part in t.split("&&"):
            if not part.strip() or not has_val.search(part):
                continue
            if rbc.search(part):
                ery_ids.add(i)
                continue
            if target_axis(part) != "mammalian":
                continue
            if cancer.search(part):
                cancer_ids.add(i)
            else:
                other_ids.add(i)
    c["hemolytic"]["targets_erythrocyte_measurement_misfiled_antibacterial"] = len(ery_ids)
    c["cytotoxic"]["targets_noncancer_mammalian_measurement_not_ingested"] = len(other_ids)
    c["cytotoxic"]["targets_cancer_line_measurement_not_ingested"] = len(cancer_ids)
    return {"entries": len(targets), "axes": {a: dict(v) for a, v in c.items()},
            "entries_with_any_target_value": sum(
                1 for t in targets.values() if re.search(r"\(\s*\w+\s*=", t))}


PROVENANCE = {
    ("dramp", "antibacterial"): "curated label (Activity) + re-published literature values (Target_Organism); assignment rule undocumented",
    ("dramp", "hemolytic"): "curated free text re-publishing literature measurements",
    ("dramp", "cytotoxic"): "curated free text re-publishing literature measurements; Activity terms are labels",
    ("dbaasp", "antibacterial"): "curated measurement rows from literature",
    ("dbaasp", "hemolytic"): "curated measurement rows from literature",
    ("dbaasp", "cytotoxic"): "curated measurement rows from literature (non-erythrocyte cells); not ingested by ref-2",
    ("dbamp", "antibacterial"): "activity-FASTA labels + Targets values, 99.1% of shared-sequence values mirrored verbatim from DBAASP (re-published)",
    ("dbamp", "hemolytic"): "activity-FASTA label only; per-entry 'Experimental Evidence' flag on the web card (see dbamp_toxicity_provenance.json); HemoFinder is a separate predictor",
    ("dbamp", "cytotoxic"): "NO cytotoxicity field; Cytotoxin/Cytolytic FASTAs are toxicity-category labels, not endpoints",
}
FORMAT_NEGATIVE = {
    ("dramp", "antibacterial"): "yes: Activity negation (rare) and bounds in Target_Organism (not ingested)",
    ("dramp", "hemolytic"): "yes", ("dramp", "cytotoxic"): "yes",
    ("dbaasp", "antibacterial"): "yes", ("dbaasp", "hemolytic"): "yes",
    ("dbaasp", "cytotoxic"): "yes",
    ("dbamp", "antibacterial"): "yes, Targets bounds only; FASTA labels are positive-only",
    ("dbamp", "hemolytic"): "NO: positive-only FASTA label",
    ("dbamp", "cytotoxic"): "NO field",
}
IN_TABLE = {
    ("dramp", "antibacterial"): "yes (label)", ("dramp", "hemolytic"): "yes",
    ("dramp", "cytotoxic"): "no (deferred)", ("dbaasp", "antibacterial"): "yes",
    ("dbaasp", "hemolytic"): "yes", ("dbaasp", "cytotoxic"): "no",
    ("dbamp", "antibacterial"): "yes", ("dbamp", "hemolytic"): "yes (label vs measurement; Type U only)",
    ("dbamp", "cytotoxic"): "ingested, emits 0 conflicts; remove at ref-3",
}


def main() -> None:
    require_fixed_map(__name__)
    res = {"dramp": dramp(), "dbaasp": dbaasp(), "dbamp": dbamp()}
    print("=" * 96)
    print("COVERAGE - entries per database and axis")
    print("=" * 96)
    for db, r in res.items():
        extra = (f"; with any Targets value {r['entries_with_any_target_value']:,}"
                 if "entries_with_any_target_value" in r else "")
        print(f"\n  {db}  ({r['entries']:,} entries{extra})")
        for a in AXES:
            v = r["axes"][a]
            print(f"    {a:<14} {json.dumps(v)}")
            print(f"    {'':<14} negative expressible: {FORMAT_NEGATIVE[(db, a)]}")
            print(f"    {'':<14} in table: {IN_TABLE[(db, a)]}; provenance: {PROVENANCE[(db, a)]}")
    with open(OUT / "coverage_table.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({"counts": res,
                           "source_provenance": {f"{d}|{a}": v for (d, a), v in PROVENANCE.items()},
                           "format_can_express_negative": {f"{d}|{a}": v for (d, a), v in FORMAT_NEGATIVE.items()},
                           "in_conflict_table_ref2": {f"{d}|{a}": v for (d, a), v in IN_TABLE.items()}}),
                  fh, indent=2, ensure_ascii=False)
    print("\n  report -> outputs/tables/coverage_table.json")


if __name__ == "__main__":
    main()
