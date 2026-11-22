"""Does any source use ">" in the EUCAST / ECOFF sense?

In this study ">X" is read as "no inhibition up to the highest concentration
tested, X". In EUCAST usage a value can also be reported relative to an
epidemiological cut-off (ECOFF) or a clinical breakpoint. If a record used ">"
that way, the bound reading behind nearly all of Type A would be wrong for it.

Population: every DBAASP activity row (concentration, note, medium), every
DRAMP primary record (Target_Organism, Activity, Comments), every dbAMP
Targets segment. A record is flagged if its text names ECOFF, an
epidemiological cut-off, EUCAST or CLSI, a (clinical) breakpoint, wild type, or
S/I/R interpretation. Flagged records are split by whether a ">" value sits in
the same field. Every flagged record is listed for reading.

    .venv\\Scripts\\python.exe -m src.validate.ecoff_audit
"""

from __future__ import annotations

import csv
import io
import json
import re
import zipfile
from collections import Counter

import openpyxl

from ..utils.config import load_config, resolve_path
from ..utils.provenance import require_fixed_map, stamped

OUT = resolve_path("tables")
RAW = resolve_path("raw")
# Strong: terms that only appear in cut-off / breakpoint interpretation.
STRONG = re.compile(
    r"ECOFF|epidemiolog\w*\s+cut[- ]?off|\bEUCAST\b|\bCLSI\b|breakpoint|"
    r"\bS\s*/\s*I\s*/\s*R\b|\bresistant\s*\(\s*[>≥]", re.I)
# Weak: also used as ordinary strain or stereo designations; read by hand.
WEAK = re.compile(r"wild[- ]type\b|\(S\)|\(R\)", re.I)
TERMS = re.compile(STRONG.pattern + "|" + WEAK.pattern, re.I)
GT = re.compile(r"[>≥]\s*=?\s*\d")


def main() -> None:
    require_fixed_map(__name__)
    hits, c = [], Counter()

    def check(source, ident, field, text):
        text = str(text or "")
        if not text:
            return
        c[f"{source}|fields"] += 1
        c[f"{source}|fields_with_gt"] += bool(GT.search(text))
        m = TERMS.search(text)
        if not m:
            return
        gt = bool(GT.search(text))
        strength = "strong" if STRONG.search(text) else "weak"
        c[f"{source}|flagged_{strength}"] += 1
        c[f"{source}|flagged_{strength}_with_gt"] += gt
        hits.append([source, ident, field, strength, m.group(0), gt, text[:240]])

    with open(RAW / "dbaasp" / "peptides_detail.jsonl", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue
            acc = rec.get("dbaaspId") or rec.get("id")
            for a in (rec.get("targetActivities") or []) + (rec.get("hemoliticCytotoxicActivities") or []):
                med = (a.get("medium") or {}).get("name") if isinstance(a.get("medium"), dict) else a.get("medium")
                check("dbaasp", acc, "concentration+note+medium",
                      " | ".join(str(x) for x in (a.get("concentration"), a.get("note"), med) if x))

    files = {"general": "general_amps.xlsx", "clinical": "clinical_amps.xlsx"}
    for stratum in load_config()["strata"]["dramp"]["primary"]:
        wb = openpyxl.load_workbook(RAW / "dramp" / files[stratum], read_only=True)
        it = wb[wb.sheetnames[0]].iter_rows(values_only=True)
        h = list(next(it))
        ix = {k: h.index(k) for k in ("DRAMP_ID", "Target_Organism", "Activity", "Comments") if k in h}
        for row in it:
            if not row[ix["DRAMP_ID"]]:
                continue
            for f in ("Target_Organism", "Activity", "Comments"):
                if f in ix:
                    check("dramp", row[ix["DRAMP_ID"]], f, row[ix[f]])
        wb.close()

    with zipfile.ZipFile(RAW / "dbamp" / "dbAMP2024.zip") as zf:
        data = zf.read("dbAMP2024/dbAMP3_pepinfo.xlsx")
    wb = openpyxl.load_workbook(io.BytesIO(data), read_only=True)
    it = wb[wb.sheetnames[0]].iter_rows(values_only=True)
    h = list(next(it))
    i_id, i_t = h.index("dbAMP_ID"), h.index("Targets")
    for row in it:
        for part in str(row[i_t] or "").split("&&"):
            check("dbamp", row[i_id], "Targets segment", part)
    wb.close()

    with open(OUT / "ecoff_audit_hits.csv", "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["source", "id", "field", "strength", "term", "gt_in_same_field", "text"])
        w.writerows(hits)
    terms = Counter((h[0], h[3], h[4].strip().lower()) for h in hits)
    print(dict(c))
    print(terms.most_common(20))
    with open(OUT / "ecoff_audit.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({"counts": dict(c),
                           "terms": {f"{s}|{st}|{t}": n for (s, st, t), n in terms.most_common()},
                           "hits_listed_in": "ecoff_audit_hits.csv"}), fh, indent=2, ensure_ascii=False)
    print("-> ecoff_audit.json, ecoff_audit_hits.csv")


if __name__ == "__main__":
    main()
