"""Activity-axis and label-state classifiers, shared by the probe and the
conflict typer.

These rules decide what a source record actually asserts. They live in one
module so the probe and the Type A/B/U analysis can never drift apart — a
divergence between them would be invisible and would silently change the
headline number.

Two distinctions here were bugs on the first pass and are the reason this
module exists at all:

  * `targetActivities` in DBAASP mixes bacteria, fungi, viruses, parasites and
    cancer cell lines in one list. An IC50 against a leukemia line is not a
    statement about antibacterial activity.
  * A hemolysis `concentration` is the dose TESTED, not a verdict. The outcome
    lives in `activityMeasureForLysisValue` ("0% Hemolysis", "50% Hemolysis").

  * "No hemolysis information found" means UNLABELLED. "No hemolytic activity
    was detected" means NEGATIVE. The unlabelled pattern is always tested
    first so the two can never be confused.
"""

from __future__ import annotations

import re

from ..utils.config import load_config

# Matches first. If a value says "no information/data found", it is unlabelled
# regardless of what else it contains.
UNLABELLED_PAT = re.compile(
    r"no\s+(?:\w+\s+){0,3}(information|data)\b"
    r"|not\s+(available|found|included)"
    r"|to\s+be\s+determined",
    re.I,
)

# Genuine assertions of absence of activity.
NEGATIVE_PAT = re.compile(
    r"\bnon[-\s]?(anti)?(microbial|bacterial|hemolytic|toxic|cytotoxic)"
    r"|\bno\s+(detectable\s+|significant\s+|adverse\s+|observable\s+)?"
    r"(hemolytic|haemolytic|cytotoxic|antimicrobial|antibacterial|inhibit\w*)"
    r"|\b(did\s+not|does\s+not|was\s+not|were\s+not)\s+"
    r"(show|exhibit|display|cause|induce|inhibit|detect)"
    r"|\bno\s+(activity|effect|inhibition|hemolysis|haemolysis|cytotoxicity)\b"
    r"|\binactive\b",
    re.I,
)


def classify_freetext(value: str | None) -> str:
    """Map a free-text annotation to a label state."""
    if value is None:
        return "unlabelled"
    v = str(value).strip()
    if not v:
        return "unlabelled"
    if UNLABELLED_PAT.search(v):
        return "unlabelled"
    if NEGATIVE_PAT.search(v):
        return "negative"
    return "positive"


# A concentration recorded as ">64" means: tested up to 64, no inhibition seen.
# That is DBAASP's main explicit negative assertion. It also records some
# negatives as concentration "NA" with a free-text note ("Not active up to
# 100 micro g/ml"), so the note is checked too.
GREATER_THAN = re.compile(r"^\s*>\s*=?\s*[\d.]+")
NOT_ACTIVE_NOTE = re.compile(
    r"not\s+active|no\s+(activity|inhibition|lysis|hemolysis|haemolysis)"
    r"|inactive|non[-\s]?(hemolytic|haemolytic|toxic)",
    re.I,
)

# DBAASP's targetActivities mix bacteria, fungi, viruses, parasites and cancer
# cell lines in one list. Counting them all as "antibacterial" is wrong — an
# IC50 against a leukemia line says nothing about bacterial activity. These
# patterns split the axes. Anything matching a non-bacterial pattern is excluded
# from the antibacterial axis rather than guessed at.
FUNGAL = re.compile(
    r"candida|aspergillus|cryptococc|saccharomyces|fusarium|penicillium"
    r"|trichophyton|malassezia|rhizopus|microsporum|trichosporon|yeast|mucor",
    re.I,
)
VIRAL = re.compile(r"virus|hiv|influenza|herpes|sars|hepatitis|hcv|hsv", re.I)
PARASITIC = re.compile(
    r"plasmodium|leishmania|trypanosoma|toxoplasma|giardia|entamoeba"
    r"|acanthamoeba|babesia|schistosoma",
    re.I,
)
MAMMALIAN_CELL = re.compile(
    r"carcinoma|leukemi|lymphoma|melanoma|sarcoma|erythrocyte|\brbc\b|blood cell"
    r"|hela|jurkat|mcf|hl-?60|a549|hek|vero|fibroblast|keratinocyte|huvec"
    r"|\bcells?\b|embryo|hepatocyte|macrophage|lymphocyte|3t3|caco|hacat",
    re.I,
)
# Potency measures that mean "inhibits bacterial growth".
BACTERIAL_MEASURES = {"MIC", "MBC", "MIC50", "MIC90", "MBC50", "MBC90"}
ERYTHROCYTE = re.compile(r"erythrocyte|\brbc\b|red blood", re.I)

# Hemolysis needs its own rule. In DBAASP the `concentration` on a hemolysis row
# is the concentration TESTED, not a verdict — the outcome is in
# `activityMeasureForLysisValue` ("0% Hemolysis", "50% Hemolysis", ...). Reading
# a bare concentration as "this peptide is hemolytic" is wrong: it says only
# that somebody measured hemolysis at that dose.
LYSIS_PCT = re.compile(r"([\d.]+)\s*%\s*hemolysis", re.I)
# Above this much lysis we call the peptide hemolytic. Threshold lives in
# config.yaml (thresholds.hemolysis_positive_pct), never in code.
_THRESHOLDS = load_config()["thresholds"]
HEMOLYSIS_POSITIVE_PCT = float(_THRESHOLDS["hemolysis_positive_pct"])
HEMOLYSIS_ZERO_IS_NEGATIVE = bool(_THRESHOLDS["hemolysis_zero_is_negative"])

# A ">X" row only asserts absence when X is high enough for "no inhibition up to
# X" to mean something. See thresholds.negative_assertion_min_concentration.
_NEG_FLOOR = _THRESHOLDS.get("negative_assertion_min_concentration") or {}
_NEG_FLOOR_DEFAULT = float(_NEG_FLOOR.get("_default", 0.0))


def negative_floor(unit: str | None) -> float:
    if unit and unit in _NEG_FLOOR:
        return float(_NEG_FLOOR[unit])
    return _NEG_FLOOR_DEFAULT


_GT_VALUE = re.compile(r"^\s*>\s*=?\s*([\d.]+)")


def informative_negative(concentration: str, unit: str | None) -> bool:
    """Is this ">X" high enough to count as evidence of absence?"""
    m = _GT_VALUE.match(str(concentration))
    if not m:
        return True
    try:
        return float(m.group(1)) >= negative_floor(unit)
    except ValueError:
        return True


def hemolysis_state(row: dict) -> str | None:
    """positive / negative / None for one erythrocyte row."""
    conc = str(row.get("concentration") or "").strip()
    note = str(row.get("note") or "")
    lysis = str(row.get("activityMeasureForLysisValue") or "")

    if GREATER_THAN.match(conc):
        return "negative"          # endpoint never reached up to the dose tested
    if NOT_ACTIVE_NOTE.search(note):
        return "negative"

    m = LYSIS_PCT.search(lysis)
    if m:
        pct = float(m.group(1))
        if pct == 0:
            return "negative" if HEMOLYSIS_ZERO_IS_NEGATIVE else None
        if pct >= HEMOLYSIS_POSITIVE_PCT and re.match(r"^\s*[\d.]", conc):
            return "positive"
        return None                # measurable but sub-threshold — not a verdict
    return None                    # no outcome recorded; cannot tell


def target_axis(species_name: str | None) -> str:
    """Which activity axis does this target belong to?"""
    if not species_name:
        return "unknown"
    s = str(species_name)
    if FUNGAL.search(s):
        return "antifungal"
    if VIRAL.search(s):
        return "antiviral"
    if PARASITIC.search(s):
        return "antiparasitic"
    if MAMMALIAN_CELL.search(s):
        return "mammalian"
    return "antibacterial"


def activity_state(concentration, note, unit: str | None = None) -> str | None:
    """positive / negative / None (uninformative) for a single measurement row.

    `unit` is optional only so older callers keep working; pass it whenever it
    is available, since the negative floor is unit-dependent.
    """
    c = str(concentration).strip() if concentration is not None else ""
    n = str(note).strip() if note else ""
    if GREATER_THAN.match(c):
        return "negative" if informative_negative(c, unit) else None
    if NOT_ACTIVE_NOTE.search(n):
        return "negative"
    if not c or c.upper() in {"NA", "N/A", "-", "NONE"}:
        return None
    if re.match(r"^\s*[\d.]", c):
        return "positive"
    return None

