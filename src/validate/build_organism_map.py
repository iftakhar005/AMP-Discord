"""Build the ref-3 candidate organism map table from the registry caches.

Inputs (both produced by src/validate/taxonomy_reference.py):
  data/raw/ncbi/taxonomy_cache.json      NCBI Taxonomy searches + lineages
  data/raw/cellosaurus/cache.json        Cellosaurus cell line -> species taxid
  outputs/tables/classifier_audit_reference.csv
                                         every target string with its keys

Output: data/reference/organism_map_table.json, read by
src/conflict/organism_map.py. Every entry is listed so the map can be
reviewed whole:

  keys            lookup key -> axis, ONLY where every NCBI/Cellosaurus taxon
                  for the key maps to the same axis
  homonym_genera  genera whose taxa span axes; these resolve at the binomial
  expansions      "S. aureus" -> dominant full genus in the corpus (>= 90%)
  fuzzy_genera    misspelt genera ("Staphylococcuss") -> axis of the resolved
                  genus they are closest to (difflib >= 0.88, same first three
                  letters); listed in full for review
  acronyms        strain and virus acronyms neither registry resolves

    .venv\\Scripts\\python.exe -m src.validate.build_organism_map
"""

from __future__ import annotations

import csv
import difflib
import json
import re
from collections import Counter, defaultdict

from ..utils.config import REPO_ROOT, resolve_path
from ..utils.provenance import stamped
from .taxonomy_reference import CACHE, CELLO, core_name

OUT_TABLE = REPO_ROOT / "data" / "reference" / "organism_map_table.json"
REF = resolve_path("tables") / "classifier_audit_reference.csv"

# Strain/virus acronyms that neither NCBI Taxonomy nor Cellosaurus resolves.
# Listed here in full; nothing outside this list is resolved by acronym.
ACRONYMS = {
    "MRSA": "antibacterial", "MSSA": "antibacterial", "MRSP": "antibacterial",
    "MRSE": "antibacterial", "VRSA": "antibacterial", "VRE": "antibacterial",
    "ESBL": "antibacterial", "MDRPA": "antibacterial", "CRAB": "antibacterial",
    "CRE": "antibacterial", "KPC": "antibacterial", "MDR-TB": "antibacterial",
    "DENV": "antiviral", "FIV": "antiviral", "SIV": "antiviral", "HIV": "antiviral",
    "HSV": "antiviral", "HCV": "antiviral", "HBV": "antiviral", "ZIKV": "antiviral",
    "RSV": "antiviral", "HCoV": "antiviral", "MERS": "antiviral", "SARS": "antiviral",
    "H1N1": "antiviral", "H3N2": "antiviral", "H5N1": "antiviral", "H7N9": "antiviral",
}


# Binomials whose genus name resolves to a different kingdom in NCBI than the
# binomial does. Listed in full, reviewed by hand.
BINOMIAL_OVERRIDES = {"Polystictus versicolor": "antifungal"}


def axis_of_lineage(lineage: str, name: str, cell_line: bool = False) -> str:
    L = f"{lineage}; {name}"
    parts = lineage.split("; ")
    if "Bacteria" in parts[:2]:
        return "antibacterial"
    if "Archaea" in parts[:2]:
        return "other"
    if L.startswith("Viruses") or "Viruses" in parts[:1]:
        return "antiviral"
    if "Oomycota" in L or "Peronosporomycetes" in L:
        return "oomycete"         # own class by ruling; never folded into other
    if "Fungi" in L:
        return "antifungal"
    if "Metazoa" in L:
        if "Mammalia" in L:
            return "mammalian"
        if "Nematoda" in L or "Platyhelminthes" in L:
            return "antiparasitic"
        return "other"
    if "Viridiplantae" in L:
        return "other"
    if "Eukaryota" in L:
        return "antiparasitic"
    return "other"


def main() -> None:
    cache = json.loads(CACHE.read_text(encoding="utf-8"))
    cello = json.loads(CELLO.read_text(encoding="utf-8")) if CELLO.exists() else {}
    taxa = cache["taxa"]

    def axes_of(ids, cell=False):
        return sorted({axis_of_lineage(taxa[t]["lineage"], taxa[t]["name"], cell)
                       for t in ids if t in taxa})

    keys, homonym_genera, homonym_axes = {}, set(), {}
    for k, ids in cache["search"].items():
        ax = axes_of(ids)
        if len(ax) == 1:
            keys[k] = ax[0]
        elif len(ax) > 1 and k.startswith("genus|"):
            homonym_genera.add(k.split("|", 1)[1])
            homonym_axes[k.split("|", 1)[1]] = ax
    for tok, ids in cello.items():
        ax = axes_of(ids, cell=True)
        if len(ax) == 1:
            keys[f"cell|{tok}"] = ax[0]

    rows = list(csv.DictReader(open(REF, encoding="utf-8")))
    full = Counter()
    for r in rows:
        c = r["core_name"]
        m = re.match(r"^([A-Z][a-z]{2,}) ([a-z]{3,})\b", c)
        if m:
            full[(m.group(1)[0], m.group(2), m.group(1))] += int(r["occurrences"])
    cand = defaultdict(Counter)
    for (ini, ep, g), n in full.items():
        cand[(ini, ep)][g] += n
    expansions = {}
    for (ini, ep), gs in cand.items():
        g, n = gs.most_common(1)[0]
        if n >= 0.9 * sum(gs.values()):
            expansions[f"{ini}. {ep}"] = g

    resolved_genera = {k.split("|", 1)[1]: v for k, v in keys.items()
                       if k.startswith("genus|") and v in ("antibacterial", "antifungal")}
    unresolved_words = Counter()
    for r in rows:
        m = re.match(r"^([A-Z][a-z]{2,})\b", r["core_name"])
        if m and f"genus|{m.group(1)}" not in keys and m.group(1) not in homonym_genera:
            unresolved_words[m.group(1)] += int(r["occurrences"])
    fuzzy = {}
    pool = sorted(resolved_genera)
    for w in unresolved_words:
        best = difflib.get_close_matches(w, pool, n=1, cutoff=0.88)
        if best and best[0][:3].lower() == w[:3].lower():
            fuzzy[w] = resolved_genera[best[0]]

    out = {"built_from": ["NCBI Taxonomy (E-utilities)", "Cellosaurus"],
           "keys": dict(sorted(keys.items())),
           "homonym_genera": sorted(homonym_genera),
           "homonym_axes": dict(sorted(homonym_axes.items())),
           "expansions": dict(sorted(expansions.items())),
           "fuzzy_genera": dict(sorted(fuzzy.items())),
           "fuzzy_genera_matched_to": {w: difflib.get_close_matches(w, pool, n=1, cutoff=0.88)[0]
                                       for w in fuzzy},
           "acronyms": ACRONYMS,
           "binomial_overrides": BINOMIAL_OVERRIDES}
    OUT_TABLE.parent.mkdir(parents=True, exist_ok=True)
    OUT_TABLE.write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"keys {len(keys):,}  homonym genera {len(homonym_genera)}  expansions "
          f"{len(expansions)}  fuzzy {len(fuzzy)}  acronyms {len(ACRONYMS)}")
    print(f"axis counts over keys: {dict(Counter(keys.values()))}")
    print(f"fuzzy matches: {out['fuzzy_genera_matched_to']}")
    print(f"-> {OUT_TABLE.relative_to(REPO_ROOT)}")


if __name__ == "__main__":
    main()
