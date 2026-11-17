"""Organism name normalisation.

Every source names organisms differently, and all three bury them in free text:

  DBAASP  "Escherichia coli ATCC 25922"                    (clean, structured)
  dbAMP   "Escherichia coli ML-35p (MIC=7.66ug/ml)&&..."   (&&-separated, MIC inline)
  DRAMP   "[Ref.14694985]Hepatitis C virus(HCV):inhib..."  (reference-prefixed prose)

To ask "did these two sources test the SAME organism?" the names must reduce to
a common key. Strain designations collapse to species level for matching only —
`organism_match_level` in config — while the original string is always kept.

A name that does not resolve to a genus/species pair is not forced into one.
It comes back with rank `group` (e.g. "Gram-positive") or `unknown`, and the
conflict typer treats those as undetermined rather than guessing.
"""

from __future__ import annotations

import os
import re
from dataclasses import dataclass

from ..utils.config import load_config

# Reference markers DRAMP prefixes onto free-text organism fields.
REF_PREFIX = re.compile(r"\[\s*Ref[.:]?\s*[\d,\s;]*\]", re.I)
# Parenthetical measurement payloads: "(MIC=7.66ug/ml)", "(EC50=2.34)".
PAREN_MEASURE = re.compile(r"\((?:[^()]*(?:MIC|MBC|IC50|EC50|LC50|LD50)[^()]*)\)", re.I)
# Any remaining trailing parenthetical abbreviation: "(HCV)".
PAREN_ANY = re.compile(r"\([^()]*\)")

# Strings that name a category rather than an organism.
GROUP_TERMS = {
    "gram-positive": "gram_positive",
    "gram positive": "gram_positive",
    "gram+": "gram_positive",
    "gram-negative": "gram_negative",
    "gram negative": "gram_negative",
    "gram-": "gram_negative",
    "bacteria": "bacteria",
    "fungi": "fungi",
    "fungus": "fungi",
    "virus": "virus",
    "viruses": "virus",
    "yeast": "fungi",
    "cancer": "cancer",
    "mammalian cell": "mammalian",
    "parasite": "parasite",
}

NON_ORGANISM = {
    "", "-", "na", "n/a", "none", "not available", "not found", "unknown",
    "no mics found in dramp database", "not included yet",
}

# A genus token is Capitalised; a species epithet is lowercase alphabetic.
GENUS_SPECIES = re.compile(r"\b([A-Z][a-z]{2,})\s+([a-z][a-z-]{2,})\b")


@dataclass(frozen=True)
class Organism:
    raw: str            # exactly what the source said, never discarded
    canonical: str      # "escherichia coli", or a group key, or ""
    rank: str           # species | genus | group | unknown

    @property
    def matchable(self) -> bool:
        """Can this participate in a same-organism comparison?"""
        return self.rank in {"species", "genus"}


def _strain_pattern() -> re.Pattern:
    pats = load_config()["conflict_typing"]["strain_token_patterns"]
    return re.compile("|".join(f"(?:{p})" for p in pats), re.I)


_STRAIN = None


def strip_strain(text: str) -> str:
    global _STRAIN
    if _STRAIN is None:
        _STRAIN = _strain_pattern()
    return _STRAIN.sub(" ", text)


def normalise(raw: str | None) -> Organism:
    """Reduce one organism string to a matchable key."""
    if raw is None:
        return Organism("", "", "unknown")
    original = str(raw).strip()
    if original.lower() in NON_ORGANISM:
        return Organism(original, "", "unknown")

    text = REF_PREFIX.sub(" ", original)
    text = PAREN_MEASURE.sub(" ", text)
    text = PAREN_ANY.sub(" ", text)
    text = strip_strain(text)
    text = re.sub(r"\s+", " ", text).strip(" .,;:")

    low = text.lower()
    if os.environ.get("AMP_SPECIES_MATCH") == "strict":
        # ref-3: a named virus is identified by its whole name ("hepatitis c
        # virus"), not by its first word, so hepatitis B and C never match.
        mv = re.match(r"^(.*?\bvirus(?:es)?)\b", low)
        if mv and mv.group(1).strip() not in ("virus", "viruses"):
            return Organism(original, re.sub(r"\s+", " ", mv.group(1)).strip(), "species")
    for term, key in GROUP_TERMS.items():
        if low == term or low.startswith(term + " ") or low.endswith(" " + term):
            return Organism(original, key, "group")

    m = GENUS_SPECIES.search(text)
    if m:
        genus, species = m.group(1), m.group(2)
        # "Human lung" and friends are not binomials; reject known non-genera.
        if genus.lower() in {"human", "mouse", "rat", "rabbit", "sheep", "horse",
                             "bovine", "porcine", "murine", "canine", "feline"}:
            return Organism(original, "", "unknown")
        return Organism(original, f"{genus.lower()} {species.lower()}", "species")

    # A bare capitalised genus with no epithet still matches at genus level.
    m = re.match(r"^([A-Z][a-z]{3,})\b", text)
    if m and m.group(1).lower() not in {"human", "mouse", "rat", "rabbit"}:
        return Organism(original, m.group(1).lower(), "genus")

    if not text:
        return Organism(original, "", "unknown")
    return Organism(original, "", "unknown")


def split_dbamp_targets(raw: str | None) -> list[Organism]:
    """dbAMP packs several targets into one cell with `&&` separators."""
    if not raw:
        return []
    return [normalise(part) for part in str(raw).split("&&") if part.strip()]


def same_organism(a: Organism, b: Organism) -> bool:
    """True only when both sides resolve and agree at the configured level."""
    if not (a.matchable and b.matchable):
        return False
    if a.rank == "species" and b.rank == "species":
        return a.canonical == b.canonical
    if os.environ.get("AMP_SPECIES_MATCH") == "strict":
        # ref-3: config conflict_typing.organism_match_level is "species". A
        # genus-only name never counts as the same organism as anything.
        return False
    # genus-level comparison when either side lacks an epithet
    return a.canonical.split()[0] == b.canonical.split()[0]


def extract_all(raw: str | None) -> list[Organism]:
    """Pull every organism named in a free-text field.

    DRAMP packs multiple organisms, reference markers and prose into one cell,
    so splitting on a separator is unreliable. Scanning for binomials is more
    robust: it finds the organisms that are there and stays silent about prose
    that names none, which is exactly the behaviour Type U depends on.
    """
    if not raw:
        return []
    text = REF_PREFIX.sub(" ", str(raw))
    text = PAREN_MEASURE.sub(" ", text)
    text = strip_strain(text)

    found: dict[str, Organism] = {}
    for m in GENUS_SPECIES.finditer(text):
        org = normalise(m.group(0))
        if org.matchable:
            found.setdefault(org.canonical, Organism(str(raw), org.canonical, org.rank))

    if not found:
        low = text.lower()
        for term, key in GROUP_TERMS.items():
            if re.search(rf"\b{re.escape(term)}\b", low):
                found.setdefault(key, Organism(str(raw), key, "group"))
    return list(found.values())
