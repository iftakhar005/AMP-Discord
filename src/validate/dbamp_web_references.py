"""Do dbAMP's web records carry references that its bulk file omits?

dbAMP's bulk distribution (dbAMP3_pepinfo.xlsx: dbAMP_ID, Name, Source, Tax,
Uniprot, PDB, Targets, Seq) has no reference or PMID column. 35 of the 36
organism-measurement audit rows that could not be given an article passage
are dbAMP rows for that reason. Before calling the provenance of those labels
untraceable, check the web record (information.php?db=<id>) for references.

Population: the 35 dbAMP audit rows, plus a seeded random control of 40 other
dbAMP entries, so the answer is not specific to the audit sample. Each card is
fetched once (one request per 400 ms), kept under data/raw/dbamp/web_cards/
(git-ignored), and scanned for PubMed IDs, PubMed / DOI links and a
"Reference" section.

    .venv\\Scripts\\python.exe -m src.validate.dbamp_web_references
"""

from __future__ import annotations

import io
import json
import random
import re
import time
import zipfile

import openpyxl
import requests

from ..utils.config import load_config, resolve_path
from ..utils.http import LegacyTLSAdapter
from ..utils.provenance import stamped

OUT = resolve_path("tables")
RAW = resolve_path("raw")
LOGS = resolve_path("logs")
CARDS = RAW / "dbamp" / "web_cards"
URL = "https://ycclab.cuhk.edu.cn/dbAMP/information.php?db={}"
UA = {"User-Agent": "amp-discord/0.1 (research audit)"}
SEED = 20261118
# The dbAMP server needs OpenSSL SECLEVEL 1 (config sources.dbamp.tls_security_level),
# as the acquisition step does; certificate verification is unchanged.
SESSION = requests.Session()
SESSION.headers.update(UA)
SESSION.mount("https://", LegacyTLSAdapter(load_config()["sources"]["dbamp"]["tls_security_level"]))


def card(dbamp_id: str) -> str:
    CARDS.mkdir(parents=True, exist_ok=True)
    f = CARDS / f"{dbamp_id}.html"
    if f.exists():
        return f.read_text(encoding="utf-8", errors="replace")
    r = SESSION.get(URL.format(dbamp_id), timeout=60)
    time.sleep(0.4)
    text = r.text if r.status_code == 200 else ""
    f.write_text(text, encoding="utf-8")
    return text


def scan(html_text: str) -> dict:
    t = re.sub(r"\s+", " ", re.sub(r"<script.*?</script>|<style.*?</style>", " ", html_text, flags=re.S))
    plain = re.sub(r"<[^>]+>", " ", t)
    # The card's "PubMed" row: <td>PubMed</td><td><a href='...pubmed/?term=9781840'>9781840</a>...</td>
    cell = re.search(r"<td>\s*PubMed\s*</td>\s*<td>(.*?)</td>", html_text, re.S | re.I)
    pmids = set(re.findall(r"\b(\d{6,9})\b", re.sub(r"<[^>]+>", " ", cell.group(1)))) if cell else set()
    dois = set(re.findall(r"\b10\.\d{4,9}/[^\s\"'<>]+", t))
    # A literature field, not the "PPI Reference" column header of the interaction table.
    ref_section = bool(cell)
    return {"fetched": bool(html_text), "pmids": sorted(pmids), "dois": sorted(dois)[:5],
            "pubmed_field_present": ref_section, "chars": len(plain)}


def main() -> None:
    man = json.loads((LOGS / "organism_measurement_audit_manifest.json").read_text(encoding="utf-8"))["items"]
    audit_ids = sorted({v["record_id"] for v in man.values() if v["positive_db"] == "dbamp"})
    with zipfile.ZipFile(RAW / "dbamp" / "dbAMP2024.zip") as zf:
        data = zf.read("dbAMP2024/dbAMP3_pepinfo.xlsx")
    wb = openpyxl.load_workbook(io.BytesIO(data), read_only=True)
    it = wb[wb.sheetnames[0]].iter_rows(values_only=True)
    h = list(next(it))
    bulk_cols = h
    all_ids = [str(r[h.index("dbAMP_ID")]) for r in it if r[h.index("dbAMP_ID")]]
    wb.close()
    rng = random.Random(SEED)
    control = sorted(rng.sample(sorted(set(all_ids) - set(audit_ids)), 40))
    res = {"audit": {}, "control": {}}
    for group, ids in (("audit", audit_ids), ("control", control)):
        for i in ids:
            res[group][i] = scan(card(i))
    summary = {
        "bulk_columns": bulk_cols,
        "bulk_has_reference_column": any(re.search(r"ref|pmid|pubmed|doi|citation", c or "", re.I) for c in bulk_cols),
        "card_url": URL.format("<id>"),
        **{f"{g}_cards": len(v) for g, v in res.items()},
        **{f"{g}_fetched": sum(x["fetched"] for x in v.values()) for g, v in res.items()},
        **{f"{g}_with_pmid": sum(bool(x["pmids"]) for x in v.values()) for g, v in res.items()},
        **{f"{g}_with_doi": sum(bool(x["dois"]) for x in v.values()) for g, v in res.items()},
        **{f"{g}_with_pubmed_field": sum(x["pubmed_field_present"] for x in v.values()) for g, v in res.items()},
        "per_card": res,
    }
    print(json.dumps({k: v for k, v in summary.items() if k != "per_card"}, indent=1))
    with open(OUT / "dbamp_web_references.json", "w", encoding="utf-8") as fh:
        json.dump(stamped(summary), fh, indent=2, ensure_ascii=False)
    print("-> dbamp_web_references.json")


if __name__ == "__main__":
    main()
