"""Human audit on a non-circular frame: does this record hold a measurement for
this organism?

The existing human audit bounded the hemolytic and cytotoxic axes (0.886 each),
which contribute no Type A cell. Nothing load-bearing has a human bound. This
sheet targets what carries the result: the parser's claim, per same-organism
cell, about whether the POSITIVE side's record holds an organism-level
measurement. That claim decides (a) vs (b) vs (c).

Strata (ref-3 candidate configuration; hidden from the auditor, kept in the
manifest):  (a) antibacterial, (b), (c) DRAMP, (c) dbAMP; 30 rows each, seeded.

Per row the auditor sees the record's full organism field (DRAMP
Target_Organism, dbAMP Targets, or every DBAASP activity row of the entry),
the organism, and the PMIDs where the source has them. Parser verdicts and
strata are withheld. Two questions:
  q1  does this record contain a measurement for this organism?
      value | bound_only | none | unclear
  q2  does the cited article report a measurement for this organism?
      yes | no | not_checked | no_pmid
q2 separates "not in the database" from "not in the literature". One human
auditor.

    .venv\\Scripts\\python.exe -m src.validate.organism_measurement_audit draw
"""

from __future__ import annotations

import csv
import io
import json
import random
import re
import sys
import zipfile
from collections import defaultdict

import openpyxl

from ..conflict import typed_conflicts as tc
from ..utils.config import REPO_ROOT, resolve_path
from ..utils.provenance import stamp
from .hard_case_sheet import load_primary
from .same_paper_partition import dramp_pmids
from .type_a_kinds import make_kind
from .type_a_partition import CONFIGS, configure
from .type_a_sensitivity import b2_checker, distinct_type_a

LOGS = resolve_path("logs")
RAW = resolve_path("raw")
SEED = 20261117
PER = 30
SHEET = LOGS / "organism_measurement_audit_sheet.csv"
MANIFEST = LOGS / "organism_measurement_audit_manifest.json"

HEADER = """# ORGANISM-MEASUREMENT AUDIT  (human; one auditor)  seed {seed}
#
# For each row: the record's organism field is shown in full, and one organism.
# Answer from the record text and, where a PMID is given, the cited article.
# Parser verdicts are not shown. Do not use the other databases.
#
# q1_measurement_in_record: does THIS RECORD contain an activity measurement
#   for THIS ORGANISM (a value such as MIC=4, or a bound such as MIC>64)?
#     value       at least one numeric value (or range, or <X) for the organism
#     bound_only  only '>X' bounds or 'not active up to X' for the organism
#     none        the organism is named with no measurement, or not named at all
#     unclear     cannot tell (say why in note)
# q2_measurement_in_cited_article: does the CITED ARTICLE report a measurement
#   for this organism?  yes | no | not_checked | no_pmid
#
"""


def record_ids(c) -> str:
    pos = next((e for e in c.evidence if e.startswith("POS ")), "")
    m = re.match(r"POS (\S+?):", pos)
    return m.group(1) if m else ""


def main() -> None:
    prov = stamp()        # before any file is written, so the stamp sees a clean tree
    configure(**dict(CONFIGS)["C6_species_match"])
    src = {"dramp": tc.assertions_dramp(), "dbamp": tc.assertions_dbamp(),
           "dbaasp": tc.assertions_dbaasp()}
    kind = make_kind(src)
    b2 = b2_checker()
    cells = [c for c in distinct_type_a(src) if b2(c) is None]
    strata = defaultdict(list)
    for c in cells:
        k = kind(c)
        if k == "a" and c.activity == "antibacterial":
            strata["a_antibacterial"].append(c)
        elif k == "b":
            strata["b"].append(c)
        elif k == "c":
            strata[f"c_{c.positive_db}"].append(c)

    dramp = {r["dramp_id"]: r for r in load_primary()}
    pm = dramp_pmids()
    with zipfile.ZipFile(RAW / "dbamp" / "dbAMP2024.zip") as zf:
        data = zf.read("dbAMP2024/dbAMP3_pepinfo.xlsx")
    wb = openpyxl.load_workbook(io.BytesIO(data), read_only=True)
    it = wb[wb.sheetnames[0]].iter_rows(values_only=True)
    h = list(next(it))
    dbamp = {str(r[h.index("dbAMP_ID")]): str(r[h.index("Targets")] or "") for r in it}
    wb.close()
    dbaasp = {}
    with open(RAW / "dbaasp" / "peptides_detail.jsonl", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue
            acc = str(rec.get("dbaaspId") or rec.get("id"))
            rows = [f"{(a.get('targetSpecies') or {}).get('name')} | "
                    f"{(a.get('activityMeasureGroup') or {}).get('name')} {a.get('concentration')} "
                    f"{(a.get('unit') or {}).get('name') or ''}" for a in rec.get("targetActivities") or []]
            pmids = sorted({str((x.get("pubmed") or {}).get("pubmedId")) for x in rec.get("articles") or []
                            if (x.get("pubmed") or {}).get("pubmedId")})
            dbaasp[acc] = (" ;; ".join(rows), pmids)

    rng = random.Random(SEED)
    drawn = []
    for name in ("a_antibacterial", "b", "c_dramp", "c_dbamp"):
        pool = sorted(strata.get(name, []), key=lambda c: (c.sequence, c.activity, c.matched_organism))
        for c in rng.sample(pool, min(PER, len(pool))):
            drawn.append((name, c))
    rng.shuffle(drawn)
    items, out = {}, []
    for n, (name, c) in enumerate(drawn, 1):
        rid = record_ids(c)
        if c.positive_db == "dramp":
            text, pmids = dramp.get(rid, {}).get("target_organism_raw", ""), sorted(pm.get(rid, ()))
        elif c.positive_db == "dbamp":
            text, pmids = dbamp.get(rid, ""), []
        else:
            text, pmids = dbaasp.get(rid, ("", []))
        iid = f"H{n:03d}"
        items[iid] = {"stratum": name, "parser_kind": kind(c), "positive_db": c.positive_db,
                      "record_id": rid, "axis": c.activity, "organism": c.matched_organism,
                      "negative_db": c.negative_db}
        out.append({"item_id": iid, "source": c.positive_db, "record_id": rid,
                    "organism": c.matched_organism, "pmids": ";".join(pmids) or "no_pmid",
                    "q1_measurement_in_record": "", "q2_measurement_in_cited_article": "",
                    "note": "", "record_text": text})
    if SHEET.exists() and "--force" not in sys.argv:
        raise SystemExit(f"{SHEET.name} exists; refusing to redraw")
    with open(SHEET, "w", encoding="utf-8-sig", newline="") as fh:
        fh.write(HEADER.format(seed=SEED))
        w = csv.DictWriter(fh, fieldnames=list(out[0]), quoting=csv.QUOTE_ALL)
        w.writeheader()
        w.writerows(out)
    MANIFEST.write_text(json.dumps({"provenance": prov, "seed": SEED,
                                    "population": {k: len(v) for k, v in strata.items()},
                                    "items": items}, indent=2, ensure_ascii=False), encoding="utf-8")
    print({k: len(v) for k, v in strata.items()}, f"-> {len(items)} rows, {SHEET.relative_to(REPO_ROOT)}")


if __name__ == "__main__":
    {"draw": main}[sys.argv[1] if len(sys.argv) > 1 else "draw"]()
