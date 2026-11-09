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
cell lines -> mammalian; oomycetes -> oomycete (their own class: fungus-like
but not fungi, and filed under "Fungi" by DRAMP); Archaea, plants, insects,
other animals -> other.

Rule precedence closes the substring-versus-whole-field class of error (rbc /
RBCs, vero / Aeromonas veronii, influenza / Haemophilus influenzae, the bound
tokens, MIC / Cellosaurus). Every taxonomy step, including a scan for a
microbial name anywhere in the string, runs before the cell-line lookup. The
cell rule sees only strings taxonomy could not place, and it must match the
WHOLE field.
"""

from __future__ import annotations

import json
import os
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


CELL_SUFFIX = re.compile(r"(?:cells?|cell[- ]lines?)", re.I)
_SCAN_BINOMIAL = re.compile(r"\b([A-Z][a-z]{2,})\s+(spp?\b\.?|[A-Za-z][a-z]{2,})")
_SCAN_ABBREV = re.compile(r"\b([A-Z])\.\s?([a-z]{3,})\b")


def scan_taxonomy(s: str) -> str | None:
    """Microbial axis of the binomials and abbreviated binomials ANYWHERE in the
    string. Only microbial axes count, so "Cancer cells" (the crab genus) and
    "Rat hepatocytes" cannot be placed by it. A string naming more than one
    kingdom is prose about several targets and is not placed at all."""
    t = table()
    keys = t["keys"]
    hits = [(m.group(1), m.group(2).lower()) for m in _SCAN_BINOMIAL.finditer(s)]
    for m in _SCAN_ABBREV.finditer(s):
        g = t["expansions"].get(f"{m.group(1)}. {m.group(2)}")
        if g:
            hits.append((g, m.group(2).lower()))
    found = set()
    for genus, species in hits:
        ax = keys.get(f"binomial|{genus} {species}")
        if ax not in MICROBIAL:
            ax = keys.get(f"genus|{genus}")
        if ax not in MICROBIAL:
            micro = [a for a in t.get("homonym_axes", {}).get(genus, []) if a in MICROBIAL]
            ax = micro[0] if len(micro) == 1 else None
        if ax:
            found.add(ax)
    return found.pop() if len(found) == 1 else None


def cell_fields(core: str, keys: dict) -> list[str] | None:
    """The cell-line names if EVERY comma-, semicolon- or "and"-separated field
    is exactly one Cellosaurus name, optionally followed by "cells" / "cell
    line". Otherwise None: a token that merely starts the string does not
    qualify, and a purely numeric token never does."""
    out = []
    for field in re.split(r"[,;]|\s+and\s+", core):
        field = field.strip(" .:")
        if not field:
            continue
        if f"cell|{field}" in keys and re.search(r"[A-Za-z]", field):
            out.append(field)
            continue
        tok = field.split()[0]
        rest = field[len(tok):].strip()
        if (not re.search(r"[A-Za-z]", tok) or f"cell|{tok}" not in keys
                or (rest and not CELL_SUFFIX.fullmatch(rest))):
            return None
        out.append(tok)
    return out or None


def _header_split(s: str) -> tuple[str, str]:
    """A "Header: rest" prefix counts as a header ONLY if it matches the header
    vocabulary. "Escherichia coli O157:H7" and "ΔmutS::kan" are not headers."""
    m = _HDR.match(s)
    if m and any(pat.search(m.group(1)) for pat, _ in HEADER_RULES):
        return m.group(1), m.group(2)
    return "", s


def classify(text: str | None, header: str = "") -> tuple[str, str]:
    """(axis, rule) for one target string. axis is one of antibacterial,
    antifungal, oomycete, antiviral, antiparasitic, mammalian, other, unknown.

    Order: erythrocyte; virus word; TAXONOMY (listed binomial, genus, homonym
    binomial, abbreviation, token, core name); homonym genus with a single
    microbial kingdom; misspelt genus; listed acronym; microbial name anywhere
    in the string; only then the CELL LINE, on the whole field; host-species
    prefix or cell word; the section HEADER only if the organism itself did
    not resolve; otherwise unknown. Taxonomy wins over the header: DRAMP files C. albicans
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
    if mb and mb.group(1) in t.get("binomial_overrides", {}):
        return t["binomial_overrides"][mb.group(1)], "binomial_override"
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
                  f"core2|{' '.join(words[:2])}"]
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
    scanned = scan_taxonomy(s)
    if scanned:
        return scanned, "taxonomy_scan"
    fields = cell_fields(c, keys) if c else None
    if fields:
        ax = {keys[f"cell|{f}"] for f in fields}
        if len(ax) == 1:
            return ax.pop(), "cell"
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
    if axis == "oomycete":
        return oomycete_as()
    return "unknown" if axis == "other" else axis


def oomycete_as() -> str:
    """"oomycete" (primary) or "antifungal" (the stated sensitivity)."""
    return os.environ.get("AMP_OOMYCETE_AS", "oomycete")


def evidence_kingdom(header: str, organism: str) -> tuple[str, str]:
    """Replacement for dramp_evidence._kingdom: the map's precedence, where
    taxonomy outranks the section header. ref-2's parser is header-first."""
    ax, rule = classify(organism, header=header)
    src = "header" if rule.startswith("header_fallback") else "name"
    if ax == "oomycete":
        ax = oomycete_as()
    if ax in ("antibacterial", "antifungal", "oomycete"):
        return ax, src
    return ("unknown" if ax == "unknown" else "other"), src
