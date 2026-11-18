"""Pre-fetch the article-level evidence for the organism-measurement audit, so the
auditor judges a passage instead of searching for one.

For every sheet row with a PMID:
  1. Europe PMC: open-access full text (fullTextXML) where it exists, else the
     abstract. Sentences / table cells naming the organism (full binomial,
     abbreviated binomial, or genus) are cut out, up to four per article.
  2. DBAASP records in our snapshot that cite the same PMID and name the
     organism: their activity rows.
A row with nothing obtainable is marked "unavailable", never left blank; dbAMP
rows carry no PMID in dbAMP's bulk file and are marked accordingly.

The record-level question stays unaided (the sheet already carries the record
text). Parser verdicts and strata stay withheld; passages are source text only.

Copyright: passages are written to a git-ignored sheet
(data/raw/audit/organism_measurement_audit_sheet_with_passages.csv). The
committed manifest lists only what was found per row (sources, PMCIDs, counts).

    .venv\\Scripts\\python.exe -m src.validate.organism_audit_passages
"""

from __future__ import annotations

import csv
import html
import io
import json
import re
import time

import requests

from ..utils.config import resolve_path
from ..utils.provenance import stamp
from .headline_split import org_match

LOGS = resolve_path("logs")
RAW = resolve_path("raw")
SHEET = LOGS / "organism_measurement_audit_sheet.csv"
OUT_SHEET = RAW / "audit" / "organism_measurement_audit_sheet_with_passages.csv"
MANIFEST = LOGS / "organism_measurement_audit_passages_manifest.json"
CACHE = RAW / "literature" / "europepmc_cache"
UA = {"User-Agent": "amp-discord/0.1 (research audit)"}


def cached_get(key: str, url: str, params=None) -> str:
    CACHE.mkdir(parents=True, exist_ok=True)
    f = CACHE / f"{re.sub(r'[^A-Za-z0-9_.-]', '_', key)}.txt"
    if f.exists():
        return f.read_text(encoding="utf-8")
    r = requests.get(url, params=params, headers=UA, timeout=60)
    time.sleep(0.4)
    text = r.text if r.status_code == 200 else ""
    f.write_text(text, encoding="utf-8")
    return text


def article(pmid: str) -> dict:
    meta = cached_get(f"search_{pmid}", "https://www.ebi.ac.uk/europepmc/webservices/rest/search",
                      {"query": f"EXT_ID:{pmid} AND SRC:MED", "format": "json", "resultType": "core"})
    try:
        res = (json.loads(meta).get("resultList", {}).get("result") or [{}])[0]
    except ValueError:
        res = {}
    out = {"pmid": pmid, "pmcid": res.get("pmcid"), "open_access": res.get("isOpenAccess") == "Y",
           "abstract": re.sub(r"<[^>]+>", " ", res.get("abstractText") or ""), "fulltext": ""}
    if out["pmcid"] and out["open_access"]:
        x = cached_get(f"fulltext_{out['pmcid']}",
                       f"https://www.ebi.ac.uk/europepmc/webservices/rest/{out['pmcid']}/fullTextXML")
        if x.strip().startswith("<"):
            out["fulltext"] = re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", x)))
    return out


def patterns(organism: str) -> list[re.Pattern]:
    parts = organism.split()
    pats = []
    if len(parts) >= 2:
        g, sp = parts[0], parts[1]
        pats.append(re.compile(rf"\b{g}\s+{sp}\b", re.I))
        pats.append(re.compile(rf"\b{g[0]}\.\s?{sp}\b", re.I))
    if parts:
        pats.append(re.compile(rf"\b{parts[0]}\b", re.I))
    return pats


def snippets(text: str, organism: str, n=4, width=320) -> list[str]:
    out, seen = [], set()
    for pat in patterns(organism):
        for m in pat.finditer(text):
            a = max(0, m.start() - width // 2)
            frag = text[a:a + width].strip()
            key = a // 100
            if key in seen:
                continue
            seen.add(key)
            out.append(frag)
            if len(out) >= n:
                return out
        if out:
            return out
    return out


def dbaasp_by_pmid() -> dict:
    idx = {}
    with open(RAW / "dbaasp" / "peptides_detail.jsonl", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue
            arts = [str((a.get("pubmed") or {}).get("pubmedId") or "") for a in rec.get("articles") or []]
            acc = rec.get("dbaaspId") or rec.get("id")
            for a in rec.get("targetActivities") or []:
                try:
                    i = int(str(a.get("reference")).strip()) - 1
                    pms = [arts[i]] if 0 <= i < len(arts) and arts[i] else [p for p in arts if p]
                except (TypeError, ValueError):
                    pms = [p for p in arts if p]
                sp = str((a.get("targetSpecies") or {}).get("name") or "")
                line_ = (f"{acc}: {sp} | {(a.get('activityMeasureGroup') or {}).get('name')} "
                         f"{a.get('concentration')} {(a.get('unit') or {}).get('name') or ''}")
                for p in pms:
                    idx.setdefault(p, []).append((sp, line_))
    return idx


def main() -> None:
    with open(SHEET, encoding="utf-8-sig") as fh:
        lines = fh.readlines()
    header = [l for l in lines if l.startswith("#")]
    rows = list(csv.DictReader(io.StringIO("".join(l for l in lines if not l.startswith("#")))))
    db = dbaasp_by_pmid()
    # dbAMP's bulk file carries no PMIDs; its web record does (dbamp_web_references.py).
    webref = json.loads((resolve_path("tables") / "dbamp_web_references.json").read_text(encoding="utf-8"))
    dbamp_web = {i: v["pmids"] for g in ("audit", "control") for i, v in webref["per_card"][g].items()}
    manifest, out = {}, []
    for r in rows:
        pmids = [] if r["pmids"] == "no_pmid" else r["pmids"].split(";")
        pmid_origin = "record"
        if not pmids and r["source"] == "dbamp" and dbamp_web.get(r["record_id"]):
            pmids, pmid_origin = dbamp_web[r["record_id"]], "dbamp_web_record"
        parts, sources = [], []
        for pm in pmids:
            a = article(pm)
            if a["fulltext"]:
                sn = snippets(a["fulltext"], r["organism"])
                if sn:
                    parts.append(f"[open-access full text, {a['pmcid']}, PMID {pm}] " + " … ".join(sn))
                    sources.append({"pmid": pm, "kind": "oa_fulltext", "pmcid": a["pmcid"], "snippets": len(sn)})
                    continue
            if a["abstract"]:
                sn = snippets(a["abstract"], r["organism"], n=2)
                parts.append(f"[abstract, PMID {pm}] " + (" … ".join(sn) if sn else a["abstract"][:600]))
                sources.append({"pmid": pm, "kind": "abstract", "organism_named": bool(sn)})
            hits = [ln for sp, ln in db.get(pm, []) if org_match(sp, r["organism"])]
            if hits:
                parts.append(f"[DBAASP records citing PMID {pm}] " + " ;; ".join(hits[:12]))
                sources.append({"pmid": pm, "kind": "dbaasp_same_pmid", "rows": len(hits)})
        if not pmids:
            passage, src = ("unavailable: no PMID (dbAMP: none in the bulk file or on the web record)"
                            if r["source"] == "dbamp" else "unavailable: no PMID in the record"), "unavailable"
        elif not parts:
            passage, src = "unavailable: no open-access text, abstract or DBAASP record found", "unavailable"
        else:
            passage, src = "\n".join(parts), ";".join(sorted({s["kind"] for s in sources}))
        if pmid_origin == "dbamp_web_record" and parts:
            passage = "[PMIDs from dbAMP's web record; the bulk file carries none]\n" + passage
        manifest[r["item_id"]] = {"pmids": pmids, "pmid_origin": pmid_origin, "sources": sources,
                                  "article_source": src}
        out.append({**{k: v for k, v in r.items() if k != "record_text"},
                    "pmids": ";".join(pmids) or r["pmids"],
                    "article_source": src, "article_passage": passage, "record_text": r["record_text"]})
    OUT_SHEET.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_SHEET, "w", encoding="utf-8-sig", newline="") as fh:
        fh.writelines(header)
        fh.write("# article_passage: pre-fetched text for q2 (open-access full text, abstract, or DBAASP\n"
                 "#   records citing the same PMID). Judge the passage; 'unavailable' rows: answer q2 = no_pmid\n"
                 "#   or not_checked as appropriate.\n#\n")
        w = csv.DictWriter(fh, fieldnames=list(out[0]), quoting=csv.QUOTE_ALL)
        w.writeheader()
        w.writerows(out)
    from collections import Counter
    tally = Counter(v["article_source"] for v in manifest.values())
    MANIFEST.write_text(json.dumps({"provenance": stamp(), "sheet_with_passages": str(OUT_SHEET.name),
                                    "location": "data/raw/audit/ (git-ignored: copyrighted text)",
                                    "coverage": dict(tally), "rows": manifest}, indent=2, ensure_ascii=False),
                        encoding="utf-8")
    print(dict(tally))


if __name__ == "__main__":
    main()
