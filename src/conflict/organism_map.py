"""Organism / cell-type map — ref-3 CANDIDATE. Not imported by the ref-2 parser.

ref-2's axes.target_axis() never identifies a bacterium. It tests a handful of
fungal, viral, parasitic and mammalian-cell patterns, and anything that
matches none of them is called "antibacterial". The exhaustive audit
(src/validate/classifier_audit.py, taxonomy_reference.py) found that
fall-through, and patterns without word boundaries, behind every misfile so
far: fungi such as Botrytis and "C. albicans", viruses such as MERS-CoV and
DENV-2, nematodes, oomycetes and archaea all filed as bacteria; Haemophilus
influenzae filed as a virus ("influenza"); Aeromonas veronii and Kluyveromyces
filed as mammalian cells ("vero"); erythrocyte rows written "RBCs" filed as
bacteria.

This map replaces the whole function rather than patching instances:

  1. a known section HEADER ("Gram-negative bacteria:", "Fungi:", "Yeast:")
     decides, as DRAMP's evidence parser already does
  2. erythrocytes, plural included ("RBCs", "red blood cells") -> mammalian
  3. a TAXONOMY TABLE built from NCBI Taxonomy and Cellosaurus
     (data/reference/organism_map_table.json, src/validate/build_organism_map.py)
     looked up by the same keys the audit uses: genus, abbreviated binomial
     expanded through the corpus, binomial for homonym genera, core name,
     and cell-line identifier
  4. a small, listed table of acronyms neither registry resolves (MRSA, DENV)
  5. otherwise UNKNOWN. Not antibacterial. An unrecognised string drops out of
     every axis instead of becoming a bacterium.

Kingdom -> axis: Bacteria -> antibacterial; Fungi -> antifungal; Viruses ->
antiviral; protists and helminths -> antiparasitic; Mammalia and mammalian
cell lines -> mammalian; Archaea, plants, insects, other animals -> other;
oomycetes -> other, pending a ruling (they are fungus-like but not fungi).
"""

from __future__ import annotations

import json
import re
from functools import lru_cache

from ..utils.config import REPO_ROOT

TABLE = REPO_ROOT / "data" / "reference" / "organism_map_table.json"

HEADER_RULES = [
    (re.compile(r"fung|yeast|mou?ld|dermatophyt", re.I), "antifungal"),
    (re.compile(r"bacteri|gram[\s-]*(?:positive|negative|\+|-)|mycobacteri", re.I), "antibacterial"),
    (re.compile(r"virus|viral", re.I), "antiviral"),
    (re.compile(r"parasit|protozo|helminth", re.I), "antiparasitic"),
    (re.compile(r"\bcells?\b|tumou?r|cancer|erythro|blood|carcinoma|leuk", re.I), "mammalian"),
    (re.compile(r"insect|plant|nematode", re.I), "other"),
]
ERYTHROCYTE = re.compile(r"\b(?:h?RBCs?|erythrocytes?|red blood cells?)\b", re.I)
VIRUS_WORD = re.compile(r"\bvir(?:us|uses|al)\b|\bCoV\b|-CoV(?:-\d)?\b", re.I)
_HDR = re.compile(r"^\s*(?:\[Ref[^\]]*\]\s*)?([A-Za-z][^:()]{1,60}?)\s*:\s*(.+)$", re.S)


@lru_cache(maxsize=1)
def table() -> dict:
    return json.loads(TABLE.read_text(encoding="utf-8"))


def _core(text: str) -> str:
    s = re.sub(r"\[Ref[^\]]*\]", "", text)
    s = re.sub(r"\([^()]*\)?", " ", s).strip()
    s = re.sub(r"^(?:MIC|IC50|MBC|LC50|EC50)\s+against\s+", "", s, flags=re.I)
    s = re.sub(r"^(?:and|or)\s+", "", s)
    return re.sub(r"\s+", " ", s).strip()


def classify(text: str | None, header: str = "") -> tuple[str, str]:
    """(axis, rule) for one target string. axis is one of antibacterial,
    antifungal, antiviral, antiparasitic, mammalian, other, unknown."""
    s = str(text or "")
    if not s.strip():
        return "unknown", "empty"
    m = _HDR.match(s)
    if not header and m:
        header, s = m.group(1), m.group(2)
    for pat, axis in HEADER_RULES:
        if header and pat.search(header):
            return axis, f"header:{header.strip()[:30]}"
    if ERYTHROCYTE.search(s):
        return "mammalian", "erythrocyte"
    # A name that says "virus" is a virus whatever its first word is:
    # "Human immunodeficiency virus" keys on genus Homo, "Herpes simplex virus"
    # on the animal genus Herpes. Bacteriophages are not on the antiviral axis.
    if VIRUS_WORD.search(s) and not re.search(r"phage", s, re.I):
        return "antiviral", "virus_word"
    t = table()
    c = _core(s)
    keys = t["keys"]
    mg = re.match(r"^([A-Z][a-z]{2,})\b", c)
    mb = re.match(r"^([A-Z][a-z]+ [a-z]{3,})", c)
    ma = re.match(r"^([A-Z])\.\s?([a-z]{3,})", c)
    cands = []
    if mg and mg.group(1) in t["homonym_genera"] and mb:
        cands.append(f"binomial|{mb.group(1)}")
    if mg:
        cands.append(f"genus|{mg.group(1)}")
    if ma:
        g = t["expansions"].get(f"{ma.group(1)}. {ma.group(2)}")
        if g:
            cands.append(f"genus|{g}")
    words = re.split(r"\s+", re.sub(r"[,;].*", "", c).strip()) if c else []
    if words and words[0]:
        tok = re.split(r"[\s,;]", c)[0]
        cands += [f"token|{tok}", f"core4|{' '.join(words[:4])}",
                  f"core2|{' '.join(words[:2])}", f"cell|{tok}"]
    for k in cands:
        if k in keys:
            return keys[k], k.split("|", 1)[0]
    if mg and mg.group(1) in t["fuzzy_genera"]:
        return t["fuzzy_genera"][mg.group(1)], "fuzzy_genus"
    for acro, axis in t["acronyms"].items():
        if re.match(rf"^{re.escape(acro)}\b", c, re.I):
            return axis, f"acronym:{acro}"
    return "unknown", "unresolved"


def target_axis(text: str | None) -> str:
    """Drop-in replacement for axes.target_axis (ref-3 candidate).

    ref-2 consumers drop only "mammalian" and "unknown"; an "other" target
    (archaea, plants, insects) must be dropped too, not become an axis.
    """
    axis = classify(text)[0]
    return "unknown" if axis == "other" else axis
