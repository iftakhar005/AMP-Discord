"""Verify every citation against its registry record, and read the open-access
full texts the methods note relies on.

For each citation: the DOI (or arXiv ID / PMID) is looked up in Crossref,
arXiv or Europe PMC, and the stated title words, first author, journal, year,
volume and pages are compared with the record. A citation is admitted only if
the identifier resolves to the stated paper.

Full texts (open access only, via Europe PMC's fullTextXML, or arXiv's HTML
rendering) are saved under data/raw/literature/ (not redistributed) and
searched for the phrases the note would quote. Only short snippets are kept.

No bot check is bypassed: a source that refuses is recorded as unreadable.

    .venv\\Scripts\\python.exe -m src.validate.literature_check
"""

from __future__ import annotations

import html
import json
import re
import time
import xml.etree.ElementTree as ET

import requests

from ..utils.config import resolve_path
from ..utils.provenance import stamped

OUT = resolve_path("tables")
LIT = resolve_path("raw") / "literature"
UA = {"User-Agent": "amp-discord/0.1 (research audit)"}
PAUSE = 0.5

# What the user's sources state about each citation. Checked, never assumed.
CITATIONS = [
    {"key": "dbaasp_v4", "doi": "10.1093/nar/gkag1050", "pmid": "42963942",
     "first_author": "Pirtskhalava", "journal": "Nucleic Acids", "year": 2026},
    {"key": "ventura_2026", "doi": "10.3390/biom16101445", "first_author": "Ventura",
     "journal": "Biomolecules", "year": 2026, "volume": "16", "issue": "10", "page": "1445"},
    {"key": "puxeddu_2025", "doi": "10.3390/antibiotics14080848", "first_author": "Puxeddu",
     "journal": "Antibiotics", "year": 2025, "volume": "14", "issue": "8", "page": "848"},
    {"key": "cisterna_garcia_2026", "doi": "10.1021/acs.jcim.6c02141",
     "first_author": "Cisterna", "journal": "Chemical Information", "year": 2026},
    {"key": "wan_2024", "doi": "10.1038/s44222-024-00152-x", "first_author": "Wan",
     "journal": "Bioengineering", "year": 2024, "volume": "2", "issue": "5", "page": "392"},
    {"key": "sidorczuk_2022", "doi": "10.1093/bib/bbac343", "first_author": "Sidorczuk",
     "journal": "Briefings in Bioinformatics", "year": 2022, "volume": "23", "issue": "5"},
    {"key": "wiegand_2008", "doi": "10.1038/nprot.2007.521", "first_author": "Wiegand",
     "journal": "Nature Protocols", "year": 2008, "volume": "3", "issue": "2", "page": "163"},
    {"key": "hammel_2006", "doi": "10.1128/AAC.50.1.62-67.2006", "first_author": "Hammel",
     "journal": "Antimicrobial Agents", "year": 2006, "volume": "50", "issue": "1", "page": "62"},
    {"key": "annis_craig_2005", "doi": "10.1002/sim.2207", "first_author": "Annis",
     "journal": "Statistics in Medicine", "year": 2005},
    {"key": "apd6_2026", "doi": "10.1093/nar/gkaf860", "first_author": "Wang",
     "journal": "Nucleic Acids", "year": 2026, "volume": "54", "page": "D363"},
    {"key": "grampa_2019", "doi": "10.1101/692681", "first_author": "Witten",
     "journal": "bioRxiv", "year": 2019},
    {"key": "yan_2023", "doi": "10.1128/msystems.00345-23", "first_author": "Yan",
     "journal": "mSystems", "year": 2023, "volume": "8"},
    {"key": "ampbench_mt", "arxiv": "2607.25518", "title_words": ["AMPBench"]},
    {"key": "pathomic", "arxiv": "2608.26228", "title_words": ["PathoMIC"]},
    {"key": "battle_amp", "doi": "10.64898/2026.06.19.733349", "title_words": ["BATTLE"],
     "journal": "bioRxiv", "year": 2026},
    # already in the note
    {"key": "qmap_2026", "doi": "10.1038/s41598-026-56004-8", "first_author": "Lavertu",
     "journal": "Scientific Reports", "year": 2026},
    {"key": "escape_2025", "arxiv": "2511.04814", "title_words": ["Multilabel", "Antimicrobial"]},
    {"key": "dramp5_2026", "doi": "10.1093/nar/gkag989", "first_author": "Ma",
     "journal": "Nucleic Acids", "year": 2026},
]

# Phrases to look for in each full text: (label, regex). Snippets only.
PHRASES = {
    "dbaasp_v4": [
        ("preserved as published", r"preserved\s+as\s+published"),
        ("may coexist ... different conditions", r"may\s+coexist\s+when\s+they\s+were\s+ob-?\s*tained\s+under\s+different\s+conditions"),
        ("not inferred, averaged ..., or converted into synthetic labels", r"not\s+inferred,\s+averaged\s+across\s+experimental\s+conditions,\s+or\s+converted\s+into\s+synthetic\s+labels"),
        ("inactive observations are retained", r"inactive\s+observations\s+are\s+retained"),
        ("August 2026 release snapshot", r"August\s+2026\s+release\s+snapshot"),
        ("field list: medium; inoculum; pH; salt concentration", r"growth\s+medium;\s+inoculum;\s+pH;\s+salt\s+concentration"),
        ("v3 entry count", r"15\s?700\s+entries"),
        ("ionic strength", r"ionic\s+strength"),
        ("serum", r"\bserum\b"),
        ("CC BY licence", r"Creative\s+Commons\s+Attribution\s+License"),
    ],
    "ventura_2026": [
        ("pooling condition-specific values", r"pool"),
        ("arbitrary point value / sensitivity analysis", r"arbitrary\s+point|sensitivity\s+analysis"),
        ("no universal inactive peptide", r"universal\s+inactive"),
        ("critical narrative, not a systematic review", r"narrative|systematic\s+review"),
    ],
    "puxeddu_2025": [
        ("off-scale / on-scale", r"off-scale|on-scale|off\s+scale|on\s+scale"),
        ("inactive at highest concentration by disk diffusion", r"even\s+at\s+the\s+highest\s+concentration\s+tested"),
        ("over 20-fold higher by disk diffusion", r"over\s+20-fold\s+higher"),
        ("discrepancies likely not artifacts", r"likely\s+not\s+artifacts"),
    ],
}


def get(url, **kw):
    r = requests.get(url, headers=UA, timeout=60, **kw)
    time.sleep(PAUSE)
    return r


def crossref(doi):
    r = get(f"https://api.crossref.org/works/{doi}")
    if r.status_code != 200:
        return {"resolved": False, "http": r.status_code}
    m = r.json()["message"]
    year = None
    for k in ("published-print", "published-online", "issued", "posted"):
        if m.get(k, {}).get("date-parts"):
            year = m[k]["date-parts"][0][0]
            break
    online = (m.get("published-online") or m.get("posted") or {}).get("date-parts", [[None]])[0]
    return {"resolved": True, "title": (m.get("title") or [""])[0],
            "journal": (m.get("container-title") or [""])[0] or m.get("institution", [{}])[0].get("name", ""),
            "publisher": m.get("publisher", ""), "type": m.get("type", ""),
            "year": year, "online_date": "-".join(str(x) for x in online if x),
            "volume": m.get("volume", ""), "issue": m.get("issue", ""), "page": m.get("page", "") or m.get("article-number", ""),
            "authors": [a.get("family", "") for a in m.get("author", [])][:6]}


def arxiv(aid):
    r = get(f"http://export.arxiv.org/api/query?id_list={aid}")
    if r.status_code != 200:
        return {"resolved": False, "http": r.status_code}
    ns = {"a": "http://www.w3.org/2005/Atom"}
    root = ET.fromstring(r.text)
    e = root.find("a:entry", ns)
    if e is None or e.find("a:title", ns) is None or "Error" in (e.findtext("a:title", "", ns)):
        return {"resolved": False, "http": 200}
    return {"resolved": True, "title": " ".join(e.findtext("a:title", "", ns).split()),
            "authors": [a.findtext("a:name", "", ns) for a in e.findall("a:author", ns)][:6],
            "online_date": e.findtext("a:published", "", ns)[:10],
            "year": int(e.findtext("a:published", "0000", ns)[:4])}


def doi_target(doi: str) -> dict:
    """Where doi.org sends the identifier (the registrant's landing host)."""
    try:
        r = requests.head(f"https://doi.org/{doi}", headers=UA, timeout=60, allow_redirects=False)
        time.sleep(PAUSE)
        loc = r.headers.get("Location", "")
        return {"http": r.status_code, "location": loc,
                "host": re.sub(r"^https?://([^/]+).*$", r"\1", loc) if loc else ""}
    except requests.RequestException as e:
        return {"error": str(e)}


def check(c, rec) -> dict:
    if not rec.get("resolved"):
        return {"admitted": False, "why": "identifier does not resolve"}
    bad = []
    if c.get("first_author") and not any(c["first_author"].lower() in a.lower() for a in rec.get("authors", [])[:1]):
        bad.append(f"first author {rec.get('authors', [''])[:1]} != {c['first_author']}")
    if c.get("journal") and c["journal"].lower() not in (rec.get("journal", "") + " " + rec.get("publisher", "")).lower():
        bad.append(f"journal {rec.get('journal')!r} != {c['journal']!r}")
    if c.get("year") and rec.get("year") and abs(int(rec["year"]) - c["year"]) > 0:
        bad.append(f"year {rec['year']} != {c['year']}")
    for f in ("volume", "issue"):
        if c.get(f) and rec.get(f) and str(rec[f]) != c[f]:
            bad.append(f"{f} {rec[f]} != {c[f]}")
    if c.get("page") and rec.get("page") and not str(rec["page"]).startswith(c["page"]):
        bad.append(f"page {rec['page']} != {c['page']}")
    for w in c.get("title_words", []):
        if w.lower() not in rec.get("title", "").lower():
            bad.append(f"title lacks {w!r}")
    return {"admitted": not bad, "mismatches": bad}


def europepmc_fulltext(c) -> tuple[str | None, dict]:
    q = f"EXT_ID:{c['pmid']} AND SRC:MED" if c.get("pmid") else f'DOI:"{c["doi"]}"'
    r = get("https://www.ebi.ac.uk/europepmc/webservices/rest/search",
            params={"query": q, "format": "json", "resultType": "core"})
    res = (r.json().get("resultList", {}).get("result") or [{}])[0] if r.status_code == 200 else {}
    info = {"pmid": res.get("pmid"), "pmcid": res.get("pmcid"), "isOpenAccess": res.get("isOpenAccess"),
            "firstPublicationDate": res.get("firstPublicationDate"), "title": res.get("title")}
    if not res.get("pmcid"):
        return None, info
    r = get(f"https://www.ebi.ac.uk/europepmc/webservices/rest/{res['pmcid']}/fullTextXML")
    info["fulltext_http"] = r.status_code
    if r.status_code != 200 or not r.text.strip().startswith("<"):
        return None, info
    (LIT / f"{c['key']}.xml").write_text(r.text, encoding="utf-8")
    text = re.sub(r"<[^>]+>", " ", r.text)
    return html.unescape(re.sub(r"\s+", " ", text)), info


def arxiv_fulltext(c) -> tuple[str | None, dict]:
    r = get(f"https://arxiv.org/html/{c['arxiv']}")
    info = {"html_http": r.status_code}
    if r.status_code != 200:
        return None, info
    (LIT / f"{c['key']}.html").write_text(r.text, encoding="utf-8")
    text = re.sub(r"<script.*?</script>|<style.*?</style>", " ", r.text, flags=re.S)
    return html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", text))), info


def snippets(text, pattern, n=3, width=110) -> list[str]:
    out = []
    for m in re.finditer(pattern, text, re.I):
        a = max(0, m.start() - width // 2)
        out.append(text[a:a + width].strip())
        if len(out) >= n:
            break
    return out


def main() -> None:
    LIT.mkdir(parents=True, exist_ok=True)
    results = {}
    for c in CITATIONS:
        rec = arxiv(c["arxiv"]) if c.get("arxiv") else crossref(c["doi"])
        v = check(c, rec)
        entry = {"stated": c, "registry": rec, **v}
        if c.get("doi"):
            entry["doi_org"] = doi_target(c["doi"])
            if entry["doi_org"].get("http") not in (301, 302, 303, 307, 308):
                entry["admitted"] = False
                entry.setdefault("mismatches", []).append(f"doi.org did not redirect: {entry['doi_org']}")
        if c["key"] in PHRASES or c["key"].startswith(("ampbench", "pathomic", "battle", "grampa", "yan_")):
            if c.get("arxiv"):
                text, info = arxiv_fulltext(c)
            else:
                text, info = europepmc_fulltext(c)
            pdf = LIT / f"{c['key']}.pdf"
            if text is None and pdf.exists():
                # Supplied by the study lead: the publisher page is behind a bot check.
                import hashlib
                from pypdf import PdfReader
                raw = "\n".join(pg.extract_text() or "" for pg in PdfReader(pdf).pages)
                text = re.sub(r"\s+", " ", re.sub(r"-\n", "", raw))
                info["local_pdf"] = {"file": pdf.name,
                                     "sha256": hashlib.sha256(pdf.read_bytes()).hexdigest()}
            entry["fulltext"] = info
            entry["fulltext_read"] = text is not None
            if text is not None:
                entry["fulltext_chars"] = len(text)
                entry["phrases"] = {label: {"hits": len(re.findall(pat, text, re.I)),
                                            "snippets": snippets(text, pat)}
                                    for label, pat in PHRASES.get(c["key"], [])}
        results[c["key"]] = entry
        print(f"{c['key']:<22} admitted={entry['admitted']!s:<5} {entry.get('mismatches') or entry.get('why') or ''}"
              f"  fulltext={entry.get('fulltext_read', '-')}")
    with open(OUT / "literature_check.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({"citations": results}), fh, indent=2, ensure_ascii=False)
    print("-> outputs/tables/literature_check.json")


if __name__ == "__main__":
    main()
