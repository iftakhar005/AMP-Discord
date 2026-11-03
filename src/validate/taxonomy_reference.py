"""Independent kingdom reference for every target string, from NCBI Taxonomy.

The classifier cannot audit itself: counting erythrocyte rows through
target_axis() reported zero because target_axis() misfiled them. This module
builds a reference that does not use any project pattern:

  1. each distinct target string is reduced to a lookup key:
       a capitalised first word        -> genus key ("Candida")
       an abbreviated binomial "S. aureus"
                                        -> expanded through the binomials the
                                           corpus itself writes in full
                                           ("Staphylococcus aureus"); unexpanded
                                           if no unique expansion exists
       anything else                    -> its first token ("HIV-1", "MCF-7")
  2. every key is looked up in NCBI Taxonomy (E-utilities esearch + efetch,
     one request per 0.4 s, cached), genus keys as [Scientific Name], other
     keys as [All Names] so common names and acronyms resolve
  3. the lineage is mapped to a reference kingdom:
       Bacteria, Archaea, Fungi, Viruses, Metazoa/Mammalia, Metazoa/other
       (insects, nematodes, ...), Viridiplantae, other Eukaryota (protists)
     A key that resolves to several taxa in different kingdoms is a HOMONYM
     ("Bacillus" is also a stick-insect genus) and is reported as such.
     A key NCBI does not resolve stays UNRESOLVED; it is not guessed.

Second pass, for what the first pass cannot settle:
  4. HOMONYM genera are re-resolved at the binomial ("Bacillus subtilis"),
     which is unambiguous.
  5. UNRESOLVED strings are looked up by their core name ("Hepatitis C virus",
     first four words, then first two) as [All Names].
  6. Cell-line-shaped tokens ("MCF-7", "HepG2", "MRC-5") are looked up in
     Cellosaurus by exact identifier or synonym; the cell line's species
     (an NCBI taxid) gives the reference kingdom, reported as cell_line.
Precedence: binomial > genus/token > core name > Cellosaurus.

Abbreviations: "S. aureus" expands to the corpus's DOMINANT full form when
that form carries >= 90% of the occurrences with the same initial and
epithet (misspelt full forms otherwise make every common abbreviation
ambiguous). The expansion table is written out for review.

Caches: data/raw/ncbi/taxonomy_cache.json, data/raw/cellosaurus/cache.json
(git-ignored, hashes in their manifests).

    .venv\\Scripts\\python.exe -m src.validate.taxonomy_reference
"""

from __future__ import annotations

import csv
import json
import re
import time
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict

import requests

from ..utils.config import resolve_path
from ..utils.provenance import stamped

OUT = resolve_path("tables")
CACHE = resolve_path("raw") / "ncbi" / "taxonomy_cache.json"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
PAUSE = 0.4
HDR = re.compile(r"^\s*[^:()]{2,60}:\s*")


def core_name(source: str, string: str, context: str) -> str:
    s = context if source == "dbamp_segment" else string
    s = re.sub(r"\[Ref[^\]]*\]", "", s)
    if source == "dbamp_segment":
        s = HDR.sub("", s)
    s = re.sub(r"\([^()]*\)?", " ", s).strip()
    s = re.sub(r"^(?:MIC|IC50|MBC|LC50|EC50)\s+against\s+", "", s, flags=re.I)
    s = re.sub(r"^(?:and|or)\s+", "", s)
    return re.sub(r"\s+", " ", s).strip()


def lookup_key(core: str, expansions: dict) -> tuple[str, str]:
    m = re.match(r"^([A-Z][a-z]{2,})\b", core)
    if m:
        return "genus", m.group(1)
    m = re.match(r"^([A-Z])\.\s?([a-z]{3,})", core)
    if m:
        g = expansions.get((m.group(1), m.group(2)))
        return ("genus", g) if g else ("abbrev_unexpanded", f"{m.group(1)}. {m.group(2)}")
    t = re.split(r"[\s,;]", core)[0] if core else ""
    return ("token", t) if t else ("empty", "")


def kingdom(lineage: str, name: str) -> str:
    L = lineage + "; " + name
    if "Bacteria" in L.split("; ")[:2] or lineage.startswith("cellular organisms; Bacteria"):
        return "Bacteria"
    if "Archaea" in L:
        return "Archaea"
    if "Viruses" in L or "Riboviria" in L or "Duplodnaviria" in L:
        return "Viruses"
    if "Fungi" in L:
        return "Fungi"
    if "Metazoa" in L:
        return "Metazoa/Mammalia" if "Mammalia" in L else "Metazoa/other"
    if "Viridiplantae" in L:
        return "Viridiplantae"
    if "Eukaryota" in L:
        return "Eukaryota/protist"
    return "unclassified"


def load_cache() -> dict:
    if CACHE.exists():
        return json.loads(CACHE.read_text(encoding="utf-8"))
    return {"search": {}, "taxa": {}}


def save_cache(c: dict) -> None:
    CACHE.parent.mkdir(parents=True, exist_ok=True)
    CACHE.write_text(json.dumps(c, ensure_ascii=False), encoding="utf-8")


def esearch(sess, term: str) -> list[str]:
    r = sess.get(f"{EUTILS}/esearch.fcgi", params={
        "db": "taxonomy", "term": term, "retmode": "json", "retmax": 20,
        "tool": "amp-discord"}, timeout=30)
    r.raise_for_status()
    time.sleep(PAUSE)
    return r.json().get("esearchresult", {}).get("idlist", [])


def efetch(sess, ids: list[str]) -> dict:
    r = sess.get(f"{EUTILS}/efetch.fcgi", params={
        "db": "taxonomy", "id": ",".join(ids), "retmode": "xml", "tool": "amp-discord"},
        timeout=60)
    r.raise_for_status()
    time.sleep(PAUSE)
    out = {}
    for t in ET.fromstring(r.content).findall("Taxon"):
        tid = t.findtext("TaxId")
        out[tid] = {"name": t.findtext("ScientificName"), "rank": t.findtext("Rank"),
                    "lineage": t.findtext("Lineage") or ""}
    return out


CELLO = resolve_path("raw") / "cellosaurus" / "cache.json"


def _norm_id(x: str) -> str:
    return re.sub(r"[\s\-_/.]", "", x).lower()


def cellosaurus(sess, token: str) -> list[str]:
    """NCBI taxids of the cell line(s) whose identifier or synonym IS token."""
    # Identifier first: an OR query ranks variant lines ("MCF-7/Vector") above
    # the base line and pushes it out of the result page.
    want = _norm_id(token)
    queries = [f'id:"{token}"', f'sy:"{token}"']
    # "K562" is a synonym of base line "K-562" and of 200+ variants; try the
    # identifier with a hyphen at the first letter-digit boundary as well.
    hyph = re.sub(r"^([A-Za-z]+)(\d)", r"\1-\2", token)
    if hyph != token:
        queries.append(f'id:"{hyph}"')
    for q in queries:
        r = sess.get("https://api.cellosaurus.org/search/cell-line", params={
            "q": q, "fields": "id,sy,ox", "format": "json", "rows": 200}, timeout=60)
        r.raise_for_status()
        time.sleep(PAUSE)
        taxids = set()
        for cl in r.json().get("Cellosaurus", {}).get("cell-line-list", []):
            names = [n.get("value", "") for n in cl.get("name-list", [])]
            if any(_norm_id(n) == want for n in names):
                for sp in cl.get("species-list", []):
                    if sp.get("accession"):
                        taxids.add(sp["accession"])
        if taxids:
            return sorted(taxids)
    return []


def main() -> None:
    rows = list(csv.DictReader(open(OUT / "classifier_audit_strings.csv", encoding="utf-8")))
    # Expansions for "S. aureus": binomials the corpus writes in full.
    full = Counter()
    for r in rows:
        c = core_name(r["source"], r["string"], r["context"])
        m = re.match(r"^([A-Z][a-z]{2,}) ([a-z]{3,})\b", c)
        if m:
            full[(m.group(1)[0], m.group(2), m.group(1))] += int(r["occurrences"])
    cand = defaultdict(Counter)
    for (ini, ep, g), n in full.items():
        cand[(ini, ep)][g] += n
    expansions = {}
    for k, gs in cand.items():
        g, n = gs.most_common(1)[0]
        if n >= 0.9 * sum(gs.values()):
            expansions[k] = g

    keyed = []
    for r in rows:
        c = core_name(r["source"], r["string"], r["context"])
        kind, key = lookup_key(c, expansions)
        keyed.append((r, c, kind, key))

    cache = load_cache()
    sess = requests.Session()
    todo = sorted({(kind, key) for _, _, kind, key in keyed
                   if kind in ("genus", "token") and key}
                  - {tuple(k.split("|", 1)) for k in cache["search"]})
    print(f"keys to look up: {len(todo)} (cached {len(cache['search'])})", flush=True)
    for i, (kind, key) in enumerate(todo, 1):
        field = "[Scientific Name]" if kind == "genus" else "[All Names]"
        try:
            cache["search"][f"{kind}|{key}"] = esearch(sess, f'"{key}"{field}')
        except Exception as e:  # recorded, retried on the next run
            print(f"  search failed {key}: {e}", flush=True)
            continue
        if i % 100 == 0:
            save_cache(cache)
            print(f"  {i}/{len(todo)}", flush=True)
    save_cache(cache)
    need = sorted({t for ids in cache["search"].values() for t in ids} - set(cache["taxa"]))
    for j in range(0, len(need), 150):
        cache["taxa"].update(efetch(sess, need[j:j + 150]))
        save_cache(cache)
    print(f"taxa fetched: {len(cache['taxa'])}", flush=True)

    # ---- second pass ------------------------------------------------------
    def kings_of(ids):
        return sorted({kingdom(cache["taxa"][t]["lineage"], cache["taxa"][t]["name"])
                       for t in ids if t in cache["taxa"]})

    first = {}
    for r, c, kind, key in keyed:
        ids = cache["search"].get(f"{kind}|{key}", []) if kind in ("genus", "token") else []
        first[id(r)] = kings_of(ids)
    second_terms = set()
    for r, c, kind, key in keyed:
        k1 = first[id(r)]
        if len(k1) > 1:
            m = re.match(r"^([A-Z][a-z]+ [a-z]{3,})", c)
            if m:
                second_terms.add(("binomial", m.group(1)))
        elif not k1 and c:
            words = re.split(r"\s+", re.sub(r"[,;].*", "", c).strip())
            if words and words[0]:
                second_terms.add(("core4", " ".join(words[:4])))
                second_terms.add(("core2", " ".join(words[:2])))
    todo2 = sorted(t for t in second_terms if f"{t[0]}|{t[1]}" not in cache["search"])
    print(f"second-pass terms: {len(second_terms)} (to fetch {len(todo2)})", flush=True)
    for i, (kind, term) in enumerate(todo2, 1):
        field = "[Scientific Name]" if kind == "binomial" else "[All Names]"
        try:
            cache["search"][f"{kind}|{term}"] = esearch(sess, f'"{term}"{field}')
        except Exception as e:
            print(f"  search failed {term}: {e}", flush=True)
            continue
        if i % 200 == 0:
            save_cache(cache)
            print(f"  {i}/{len(todo2)}", flush=True)
    save_cache(cache)
    need = sorted({t for ids in cache["search"].values() for t in ids} - set(cache["taxa"]))
    for j in range(0, len(need), 150):
        cache["taxa"].update(efetch(sess, need[j:j + 150]))
        save_cache(cache)

    # Cellosaurus for cell-line-shaped tokens of still-unresolved strings.
    cello = json.loads(CELLO.read_text(encoding="utf-8")) if CELLO.exists() else {}
    cell_tokens = set()
    for r, c, kind, key in keyed:
        if first[id(r)] or not c:
            continue
        tok = re.split(r"[\s,;]", c)[0]
        if re.search(r"\d", tok) or re.match(r"^[A-Z][A-Za-z]{1,5}$", tok):
            cell_tokens.add(tok)
    todo3 = sorted(cell_tokens - set(cello))
    print(f"Cellosaurus tokens: {len(cell_tokens)} (to fetch {len(todo3)})", flush=True)
    for i, tok in enumerate(todo3, 1):
        try:
            cello[tok] = cellosaurus(sess, tok)
        except Exception as e:
            print(f"  cellosaurus failed {tok}: {e}", flush=True)
            continue
        if i % 100 == 0:
            CELLO.parent.mkdir(parents=True, exist_ok=True)
            CELLO.write_text(json.dumps(cello, ensure_ascii=False), encoding="utf-8")
            print(f"  {i}/{len(todo3)}", flush=True)
    CELLO.parent.mkdir(parents=True, exist_ok=True)
    CELLO.write_text(json.dumps(cello, ensure_ascii=False), encoding="utf-8")
    need = sorted({t for v in cello.values() for t in v} - set(cache["taxa"]))
    for j in range(0, len(need), 150):
        cache["taxa"].update(efetch(sess, need[j:j + 150]))
        save_cache(cache)

    def reference(r, c, kind, key):
        """(kingdom, status, via) by the documented precedence."""
        k1 = first[id(r)]
        if len(k1) > 1:
            m = re.match(r"^([A-Z][a-z]+ [a-z]{3,})", c)
            kb = kings_of(cache["search"].get(f"binomial|{m.group(1)}", [])) if m else []
            if len(kb) == 1:
                return kb[0], "resolved", "binomial"
            return "/".join(k1), "homonym", "genus"
        if len(k1) == 1:
            return k1[0], "resolved", kind
        if c:
            words = re.split(r"\s+", re.sub(r"[,;].*", "", c).strip())
            for tag, n in (("core4", 4), ("core2", 2)):
                kc = kings_of(cache["search"].get(f"{tag}|{' '.join(words[:n])}", []))
                if len(kc) == 1:
                    return kc[0], "resolved", tag
                if len(kc) > 1:
                    return "/".join(kc), "homonym", tag
            tok = re.split(r"[\s,;]", c)[0]
            kz = kings_of(cello.get(tok, []))
            if len(kz) == 1:
                return f"cell_line:{kz[0]}", "resolved", "cellosaurus"
        return "", "unresolved", ""

    out_rows, agree = [], Counter()
    verdict_to_ref = {"antibacterial": {"Bacteria"}, "antifungal": {"Fungi"},
                      "antiviral": {"Viruses"},
                      "antiparasitic": {"Eukaryota/protist", "Metazoa/other"},
                      "mammalian": {"Metazoa/Mammalia", "cell_line:Metazoa/Mammalia"},
                      "other": None, "erythrocyte": None, "other_cell": None}
    for r, c, kind, key in keyed:
        ref, status, via = reference(r, c, kind, key)
        v = r["verdict"]
        if status == "resolved":
            ok = verdict_to_ref.get(v)
            agreement = ("n/a" if ok is None else "agree" if ref in ok else "DISAGREE")
        else:
            agreement = status
        agree[(r["source"], agreement)] += 1
        out_rows.append([r["source"], r["context"], r["string"], r["occurrences"], v,
                         r["rule"], c, kind, key, ref, status, via, agreement])

    with open(OUT / "classifier_audit_reference.csv", "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["source", "context", "string", "occurrences", "verdict", "rule", "core_name",
                    "key_kind", "key", "ncbi_kingdom", "ncbi_status", "resolved_via",
                    "agreement"])
        w.writerows(out_rows)
    print("\nverdict vs NCBI reference (distinct strings):")
    for k, v in sorted(agree.items()):
        print(f"  {v:>7,}  {k}")
    with open(OUT / "classifier_audit_reference_summary.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({"by_source_agreement": {f"{s}|{a}": n for (s, a), n in agree.items()},
                           "expansion_table": {f"{i}. {e}": g for (i, e), g in sorted(expansions.items())},
                           "abbreviation_expansions": len(expansions),
                           "ncbi_keys_cached": len(cache["search"]),
                           "ncbi_taxa_cached": len(cache["taxa"])}), fh, indent=2)
    print("  -> outputs/tables/classifier_audit_reference.csv")


if __name__ == "__main__":
    main()
