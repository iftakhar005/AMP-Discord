"""Clipped evidence fields: unbalanced brackets and unit-less measurements.

Found on DRAMP18491, whose Target_Organism reads
    Gram-positive bacteria: Staphylococcus aureus (MIC= 1.81
with no unit and no closing bracket. The clip is in DRAMP itself: the bulk xlsx
cell is 57 characters, and DRAMP's own record page ends at the same point. Our
sheet writers copy the field verbatim (checked here for every sheet).

A value cut before its unit can parse as a different magnitude: with no unit
the negative floor falls back to its unit-less default, and "1.81" could be µM
or µg/ml. So this counts, corpus-wide:

    unbalanced      '(' and ')' counts differ
    clipped         unbalanced AND the field ends inside a measurement
                    ("= 1.81", ">64", "MIC=")
    unitless        a potency measurement (MIC=4, IC50>32) with no unit

per source and field: DRAMP general / clinical / patent, and dbAMP Targets.

    .venv\\Scripts\\python.exe -m src.validate.field_integrity
"""

from __future__ import annotations

import csv
import io
import json
import re
import zipfile
from collections import defaultdict

import openpyxl

from ..utils.config import resolve_path
from ..utils.provenance import stamped

RAW = resolve_path("raw")
LOGS = resolve_path("logs")
OUT = resolve_path("tables")

DRAMP_FILES = {"general": "general_amps.xlsx", "clinical": "clinical_amps.xlsx",
               "patent": "patent_amps.xlsx"}
DRAMP_FIELDS = ["Activity", "Target_Organism", "Hemolytic_activity", "Cytotoxicity"]
_MEAS = re.compile(
    r"\b(?:MIC|MBC|MFC|MLC|MEC|IC|EC|LC|LD|ED|HC|MHC|HD)\d{0,2}\s*"
    r"(?:=\s*(?:>=|<=|>|<|≥|≤|~)?|>=|<=|>|<|≥|≤)\s*\d+(?:[.,]\d+)?"
    r"(?:\s*(?:-|–|~|to)\s*\d+(?:\.\d+)?)?"          # a range: 8-16
    r"(?:\s*(?:±|\+/-)\s*\d+(?:\.\d+)?)?\s*"         # an error bar
    r"((?:[µμunpm]|mi?cro)?(?:g|mol|M)(?:/(?:m?l|L|g|kg))?\b|%|ppm|[UI]+/m?l)?",
    re.I)
_CLIPPED_END = re.compile(r"(?:[=<>≥≤]\s*\d*(?:\.\d*)?|\d)\s*$")


def check(text: str) -> dict:
    t = str(text or "")
    unbalanced = t.count("(") != t.count(")")
    meas = list(_MEAS.finditer(t))
    return {"unbalanced": unbalanced,
            "clipped": unbalanced and bool(_CLIPPED_END.search(t)),
            "unitless": sum(1 for m in meas if not m.group(1)),
            "measurements": len(meas)}


def scan(rows, source: str, tally, examples) -> None:
    for rid, fieldname, text in rows:
        if not text:
            continue
        r = check(text)
        k = f"{source}|{fieldname}"
        tally[k]["fields"] += 1
        tally[k]["measurements"] += r["measurements"]
        for flag in ("unbalanced", "clipped"):
            if r[flag]:
                tally[k][flag] += 1
                if len(examples[f"{k}|{flag}"]) < 5:
                    examples[f"{k}|{flag}"].append(f"{rid}: ...{str(text)[-60:]}")
        if r["unitless"]:
            tally[k]["fields_with_unitless_measurement"] += 1
            tally[k]["unitless_measurements"] += r["unitless"]
            if len(examples[f"{k}|unitless"]) < 5:
                examples[f"{k}|unitless"].append(f"{rid}: {str(text)[:90]}")


def dramp_rows(stratum: str):
    wb = openpyxl.load_workbook(RAW / "dramp" / DRAMP_FILES[stratum], read_only=True)
    ws = wb[wb.sheetnames[0]]
    it = ws.iter_rows(values_only=True)
    h = list(next(it))
    ix = {c: h.index(c) for c in h if c}
    raw = {}
    for row in it:
        rid = row[ix["DRAMP_ID"]]
        if not rid:
            continue
        for f in DRAMP_FIELDS:
            if f in ix and row[ix[f]] is not None:
                raw[(str(rid).strip(), f)] = str(row[ix[f]])
    wb.close()
    return raw


def dbamp_rows():
    zp = RAW / "dbamp" / "dbAMP2024.zip"
    with zipfile.ZipFile(zp) as zf:
        data = zf.read("dbAMP2024/dbAMP3_pepinfo.xlsx")
    wb = openpyxl.load_workbook(io.BytesIO(data), read_only=True)
    ws = wb[wb.sheetnames[0]]
    it = ws.iter_rows(values_only=True)
    h = list(next(it))
    i_id, i_t = h.index("dbAMP_ID"), h.index("Targets")
    out = [(row[i_id], "Targets", row[i_t]) for row in it if row[i_t]]
    wb.close()
    return out


def sheet_fidelity(raw: dict) -> dict:
    """Every evidence field on every sheet we wrote equals the raw DRAMP text."""
    colmap = {"activity_raw": "Activity", "target_organism_raw": "Target_Organism",
              "hemolytic_raw": "Hemolytic_activity", "cytotoxicity_raw": "Cytotoxicity"}
    out = {}
    for path in sorted(LOGS.glob("*sheet*.csv")) + sorted(LOGS.glob("*human*.csv")):
        with open(path, encoding="utf-8-sig") as fh:
            body = "".join(l for l in fh if not l.startswith("#"))
        rows = list(csv.DictReader(io.StringIO(body)))
        if not rows or "dramp_id" not in rows[0]:
            continue
        checked = mismatched = 0
        bad = []
        for r in rows:
            for col, f in colmap.items():
                if col not in r:
                    continue
                want = raw.get((r["dramp_id"], f))
                if want is None and not r[col]:
                    continue
                checked += 1
                if (want or "") != r[col]:
                    mismatched += 1
                    if len(bad) < 5:
                        bad.append(f"{r['dramp_id']}:{f}")
        out[path.name] = {"fields_checked": checked, "mismatched": mismatched,
                          "examples": bad}
    return out


def main() -> None:
    tally = defaultdict(lambda: defaultdict(int))
    examples = defaultdict(list)
    all_raw = {}
    for stratum in DRAMP_FILES:
        raw = dramp_rows(stratum)
        all_raw.update(raw)
        scan(((rid, f, t) for (rid, f), t in raw.items()), f"dramp_{stratum}",
             tally, examples)
    scan(dbamp_rows(), "dbamp", tally, examples)
    fidelity = sheet_fidelity(all_raw)

    print("=" * 78)
    print("FIELD INTEGRITY - unbalanced brackets, clipped values, unit-less measurements")
    print("=" * 78)
    print(f"  {'source|field':<34}{'fields':>8}{'unbal':>7}{'clipped':>8}"
          f"{'unitless(fields)':>18}{'unitless/meas':>16}")
    for k in sorted(tally):
        t = tally[k]
        print(f"  {k:<34}{t['fields']:>8,}{t['unbalanced']:>7,}{t['clipped']:>8,}"
              f"{t['fields_with_unitless_measurement']:>18,}"
              f"{t['unitless_measurements']:>8,}/{t['measurements']:<7,}")
    print("\n  sheet fidelity (sheet text == raw DRAMP text):")
    for name, v in fidelity.items():
        print(f"    {name:<44} {v['fields_checked']:>5} fields, {v['mismatched']} mismatched")

    with open(OUT / "field_integrity.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({"by_source_field": {k: dict(v) for k, v in tally.items()},
                           "examples": dict(examples),
                           "sheet_fidelity": fidelity}), fh, indent=2, ensure_ascii=False)
    print("\n  report -> outputs/tables/field_integrity.json")


if __name__ == "__main__":
    main()
