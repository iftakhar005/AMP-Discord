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
    s = re.sub(r"^\s*\[[^\]]{1,40}\]\s*:?\s*", "", s)   # "[No NaCl]: ..."
    s = re.sub(r"\([^()]*\)?", " ", s).strip()
    s = re.sub(r"^(?:MIC|IC50|MBC|LC50|EC50)\s+against\s+", "", s, flags=re.I)
    s = re.sub(r"^(?:and|or)\s+", "", s)
    return re.sub(r"\s+", " ", s).strip()


# Host-species prefixes of cell and tissue strings ("Human keratinocytes",
# "Murine macrophages"). Mammals -> mammalian; birds and fish -> other.
MAMMAL_PREFIX = re.compile(
    r"^(?:human|murine|mouse|mice|rat|hamster|porcine|pig|swine|bovine|calf|canine|dog|"
    r"monkey|primate|rabbit|sheep|ovine|equine|horse|feline|cat|goat|caprine|guinea pig)\b",
    re.I)
NONMAMMAL_PREFIX = re.compile(r"^(?:chicken|avian|duck|fish|zebrafish|trout|salmon|frog)\b", re.I)
CELL_WORD = re.compile(
    r"\bcells?\b|cell line|fibroblast|keratinocyte|macrophage|lymphocyte|monocyte|"
    r"hepatocyte|neutrophil|leukocyte|splenocyte|carcinoma|leuka?emia|lymphoma|melanoma|"
    r"sarcoma|tumou?r", re.I)
MICROBIAL = ("antibacterial", "antifungal", "antiviral", "antiparasitic")


def _header_split(s: str) -> tuple[str, str]:
    """A "Header: rest" prefix counts as a header ONLY if it matches the header
    vocabulary. "Escherichia coli O157:H7" and "ΔmutS::kan" are not headers."""
    m = _HDR.match(s)
    if m and any(pat.search(m.group(1)) for pat, _ in HEADER_RULES):
        return m.group(1), m.group(2)
    return "", s


def classify(text: str | None, header: str = "") -> tuple[str, str]:
    """(axis, rule) for one target string. axis is one of antibacterial,
    antifungal, antiviral, antiparasitic, mammalian, other, unknown.

    Order: erythrocyte; virus word; TAXONOMY (genus, homonym binomial,
    abbreviation, token, core name, cell line); homonym genus with a single
    microbial kingdom; misspelt genus; listed acronym; host-species prefix or
    cell word; the section HEADER only if the organism itself did not resolve;
    otherwise unknown. Taxonomy wins over the header: DRAMP files C. albicans
    and HeLa cells under "Gram-positive bacteria:", and those are curation
    findings, not classifications to inherit.
    """
    s = str(text or "")
    if not s.strip():
        return "unknown", "empty"
    h2, s = _header_split(s)
    header = header or h2
    if ERYTHROCYTE.search(s) and not re.search(r"infected", s, re.I):
        return "mammalian", "erythrocyte"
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
    expanded = None
    if ma:
        g = t["expansions"].get(f"{ma.group(1)}. {ma.group(2)}")
        if g:
            expanded = g
            if g in t["homonym_genera"]:
                cands.append(f"binomial|{g} {ma.group(2)}")
            cands.append(f"genus|{g}")
    words = re.split(r"\s+", re.sub(r"[,;].*", "", c).strip()) if c else []
    if words and words[0]:
        tok = re.split(r"[\s,;]", c)[0]
        cands += [f"token|{tok}", f"core4|{' '.join(words[:4])}",
                  f"core2|{' '.join(words[:2])}", f"cell|{tok}"]
    for k in cands:
        if k in keys:
            return keys[k], k.split("|", 1)[0]
    hg = mg.group(1) if mg else expanded
    if hg and hg in t.get("homonym_axes", {}):
        micro = [a for a in t["homonym_axes"][hg] if a in MICROBIAL]
        if len(micro) == 1:
            return micro[0], "homonym_single_microbial_kingdom"
    if mg and mg.group(1) in t["fuzzy_genera"]:
        return t["fuzzy_genera"][mg.group(1)], "fuzzy_genus"
    for acro, axis in t["acronyms"].items():
        if re.match(rf"^{re.escape(acro)}\b", c, re.I):
            return axis, f"acronym:{acro}"
    if NONMAMMAL_PREFIX.match(c):
        return "other", "nonmammal_host_prefix"
    if MAMMAL_PREFIX.match(c) or CELL_WORD.search(c):
        return "mammalian", "host_prefix_or_cell_word"
    for pat, axis in HEADER_RULES:
        if header and pat.search(header):
            return axis, f"header_fallback:{header.strip()[:30]}"
    return "unknown", "unresolved"


def target_axis(text: str | None) -> str:
    """Drop-in replacement for axes.target_axis (ref-3 candidate).

    ref-2 consumers drop only "mammalian" and "unknown"; an "other" target
    (archaea, plants, insects) must be dropped too, not become an axis.
    """
    axis = classify(text)[0]
    return "unknown" if axis == "other" else axis
