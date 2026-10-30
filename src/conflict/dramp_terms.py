"""DRAMP free-text rules: activity vocabulary and hemolysis readings.

DRAMP stores no measurements. Every DRAMP assertion is a reading of curator
prose, so these rules decide thousands of labels and they are the least
protected part of the pipeline — the shared-datum suppression that guards
dbAMP-vs-DBAASP cannot help here, because DRAMP has no datum to share.

Both rule sets live in one module, used by the probe and by the conflict typer,
so the two cannot drift. Every judgement call reads from config.yaml rather than
being hard-coded, because several were found by labellers disagreeing with
the parser and the paper has to be able to report either setting.

The consequential one is `bare_antimicrobial_is_antibacterial`. Unpinned, two
Gemini runs agreed with each other on every antibacterial label (kappa 1.00)
and with the parser's rule on 70 of 101 (kappa 0.47); all 31 disagreements
were that single rule. Agreement measures how consistently a rule is applied,
not whether it is right.
"""

from __future__ import annotations

import re

from ..utils.config import load_config
from .axes import NEGATIVE_PAT, UNLABELLED_PAT

_CFG = load_config()
_TERMS = _CFG["dramp_activity_terms"]
_TH = _CFG["thresholds"]

BARE_ANTIMICROBIAL_IS_ANTIBACTERIAL = bool(
    _TERMS["bare_antimicrobial_is_antibacterial"])
SPECIFIC = [t.lower() for t in _TERMS["antibacterial_specific"]]
BROAD = [t.lower() for t in _TERMS["antimicrobial_broad"]]
NEG_PREFIXES = [t.lower() for t in _TERMS["negation_prefixes"]]
OTHER_AXES = {k: [t.lower() for t in v] for k, v in _TERMS["other_axes"].items()}

HEMOLYSIS_POSITIVE_PCT = float(_TH["hemolysis_positive_pct"])
SUB_THRESHOLD_POTENCY_IS_POSITIVE = bool(_TH["sub_threshold_potency_is_positive"])
BARE_POTENCY_IS_POSITIVE = bool(_TH["bare_potency_measure_is_positive"])
GEQ_BOUND_IS_NEGATIVE = bool(_TH["geq_bound_is_negative"])


# ---------------------------------------------------------------------------
# Activity column
# ---------------------------------------------------------------------------

def dramp_activity_states(activity_text: str | None) -> dict[str, str]:
    """Map DRAMP's comma-separated Activity list to per-axis label states.

    Returns only the axes the text speaks to, except `antibacterial`, which is
    always present (as `unlabelled` when nothing applies) because its absence
    is itself meaningful for the primary analysis.
    """
    text = str(activity_text or "")
    terms = [t.strip().lower() for t in re.split(r"[,;]", text) if t.strip()]
    states: dict[str, str] = {}

    negated = any(t.startswith(p) for t in terms for p in NEG_PREFIXES)
    has_specific = any(s in t for t in terms for s in SPECIFIC)
    has_broad = any(b in t for t in terms for b in BROAD)

    if negated:
        # "Non-antibacterial" / "Non-antimicrobial" — an assertion of absence.
        states["antibacterial"] = "negative"
    elif has_specific:
        states["antibacterial"] = "positive"
    elif has_broad:
        states["antibacterial"] = (
            "positive" if BARE_ANTIMICROBIAL_IS_ANTIBACTERIAL else "unlabelled")
    else:
        states["antibacterial"] = "unlabelled"

    for axis, axis_terms in OTHER_AXES.items():
        if any(a in t for t in terms for a in axis_terms):
            states[axis] = "positive"

    return states


def bare_antimicrobial_only(activity_text: str | None) -> bool:
    """True when the ONLY antibacterial evidence is a broad parent term.

    This is the sensitivity handle: these are the records whose antibacterial
    label flips when `bare_antimicrobial_is_antibacterial` is turned off.
    """
    text = str(activity_text or "")
    terms = [t.strip().lower() for t in re.split(r"[,;]", text) if t.strip()]
    if any(t.startswith(p) for t in terms for p in NEG_PREFIXES):
        return False
    has_specific = any(s in t for t in terms for s in SPECIFIC)
    has_broad = any(b in t for t in terms for b in BROAD)
    return has_broad and not has_specific


# ---------------------------------------------------------------------------
# Hemolytic_activity column
# ---------------------------------------------------------------------------

# "35% hemolytic activity", "8% haemolysis", "<1% hemolysis"
_PCT = re.compile(r"([\d.]+)\s*%\s*(?:of\s+)?h[ae]{1,2}moly", re.I)
# A bound: ">500", ">= 65", with the unicode forms DRAMP also uses.
_BOUND = re.compile(r"[>≥]\s*=?\s*[\d.]+")
_GEQ_ONLY = re.compile(r"(?:>=|≥)\s*[\d.]+")
# A subscripted potency endpoint: HC10, MHC10, HC5. Captures the subscript.
_SUB_POTENCY = re.compile(r"\b(?:HC|MHC|LC|IC|HD|EC)(\d{1,2})\b\s*[=:]?\s*[\d.]", re.I)
# A bare potency measure with a number: HC50=128, MHC=250, LD50=120.
_BARE_POTENCY = re.compile(
    r"\b(?:HC50|MHC|LC50|IC50|HD50|EC50|LD50|MHC\b)\s*[=:]?\s*[\d.]", re.I)
# Words asserting hemolysis without a number.
_WORDS_POSITIVE = re.compile(
    r"\b(?:high|strong|potent|significant|has|have|shows?|showed|exhibits?|"
    r"displays?|causes?)\s+(?:\w+\s+){0,2}?h[ae]{1,2}molytic", re.I)


def dramp_hemolysis_state(text: str | None) -> str:
    """Classify DRAMP's free-text Hemolytic_activity field.

    Order matters. "No hemolysis information found" is an absence of
    information, not an absence of hemolysis, so the unlabelled test runs first
    and can never be overridden by a later rule.
    """
    if text is None:
        return "unlabelled"
    s = str(text).strip()
    if not s:
        return "unlabelled"

    if UNLABELLED_PAT.search(s):
        return "unlabelled"
    if NEGATIVE_PAT.search(s):
        return "negative"

    # A bound means the endpoint was never reached within the tested range.
    if _BOUND.search(s):
        if _GEQ_ONLY.search(s) and not GEQ_BOUND_IS_NEGATIVE:
            pass
        else:
            return "negative"

    # Explicit percentage readings: the highest one decides.
    pcts = [float(m) for m in _PCT.findall(s)]
    if pcts:
        peak = max(pcts)
        if peak == 0:
            return "negative"
        return "positive" if peak >= HEMOLYSIS_POSITIVE_PCT else "negative"

    # A parenthetical gloss can separate the measure from its value, as in
    # "MHC (minimal hemolytic concentration) = 250 uM". Strip those before
    # looking for potency values.
    s_flat = re.sub(r"\([^()]*\)", " ", s)

    # A potency value whose endpoint is below the threshold (HC10, MHC10).
    m = _SUB_POTENCY.search(s_flat)
    if m:
        try:
            endpoint = float(m.group(1))
        except ValueError:
            endpoint = HEMOLYSIS_POSITIVE_PCT
        if endpoint < HEMOLYSIS_POSITIVE_PCT:
            return "positive" if SUB_THRESHOLD_POTENCY_IS_POSITIVE else "negative"
        return "positive"

    if _BARE_POTENCY.search(s_flat) and BARE_POTENCY_IS_POSITIVE:
        return "positive"
    if _WORDS_POSITIVE.search(s):
        return "positive"
    return "unlabelled"


# ---------------------------------------------------------------------------
# Separating definitional disagreement from extraction error
# ---------------------------------------------------------------------------
# A labeller can differ from the parser for two unrelated reasons:
#
#   extraction error      the parser misread what the record says
#   rule divergence       both read the text the same way but apply a
#                         different definition of what the text MEANS
#
# Pooling them is actively misleading. On the antibacterial axis, 31 of 72
# parser-positives in the validation sample are bare-parent-term records, and a
# second labeller marked all 31 `unlabelled`. Pooled, precision reads 0.57 and
# looks like an extraction failure; split, extraction is 41/41 = 1.00 and the
# divergence is 31/31 = definitional.
#
# It also matters for arithmetic: the bare-term contribution is ALREADY removed
# by running the analysis with the rule switched off. Letting it into precision
# as well would subtract the same records twice.

_SUB_POTENCY_ANY = re.compile(r"\b(?:HC|MHC|LC|IC|HD|EC)(\d{1,2})\b", re.I)


def rule_divergent_reason(axis: str, record: dict) -> str | None:
    """Why a record's label is a definitional call rather than a reading.

    Returns a short reason string, or None when the record's classification
    does not depend on any pinned judgement call — i.e. when a disagreement
    there really is an extraction error.
    """
    if axis == "antibacterial":
        if bare_antimicrobial_only(record.get("activity_raw")):
            return "bare_antimicrobial_parent_term"
        return None

    if axis == "hemolytic":
        text = str(record.get("hemolytic_raw") or "")
        if not text:
            return None
        flat = re.sub(r"\([^()]*\)", " ", text)
        m = _SUB_POTENCY_ANY.search(flat)
        if m:
            try:
                if float(m.group(1)) < HEMOLYSIS_POSITIVE_PCT:
                    return "sub_threshold_potency_endpoint"
            except ValueError:
                pass
        if _GEQ_ONLY.search(text):
            return "geq_bound"
        return None

    # The cytotoxic axis has no pinned rules yet, so nothing is excused as
    # definitional there: a disagreement is an extraction error until a rule
    # is written down and recorded in config.
    return None


# ---------------------------------------------------------------------------
# Cytotoxicity column
# ---------------------------------------------------------------------------
# Pinned BEFORE labelling, unlike the antibacterial rule, so that a
# definitional dispute cannot masquerade as parser error the way it did there.
#
# Four things make this field harder than hemolysis, and each was found by
# testing against real records rather than by reading the code:
#
#   * Viability is INVERTED. "cell viability 93.7%" means the cells lived.
#   * One cell lists several readings at once, so precedence must be declared.
#   * Values live INSIDE parentheses here - "U251(IC50=44.49ug/mL)" - so the
#     parenthetical stripping used on the hemolysis field would delete the
#     data. Only parentheticals containing no digits are stripped.
#   * "viability decreased by 5%" is a LOSS of 5%, i.e. 95% viability, so a
#     decrease phrase flips the percentages back to a death reading.

CYTOTOXIC_POSITIVE_PCT = float(_TH["cytotoxic_positive_pct"])
VIABILITY_IS_INVERTED = bool(_TH["viability_is_inverted"])
POTENCY_NEEDS_SEPARATOR = bool(_TH["potency_requires_value_separator"])
CYTOTOXIC_PRECEDENCE = list(_TH["cytotoxic_rule_precedence"])


def _safe_float(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


# DRAMP negations here are far more varied than on the hemolysis axis, and
# include a recurring "cytoxicity" misspelling, hence cyto(?:toxic|xic).
_CYTO_NEGATION = re.compile(
    r"\bnon[-\s]?(?:toxic|cyto(?:toxic|xic))"
    r"|\bnot\s+cyto(?:toxic|xic)"
    r"|\bnot\s+active\s+up\s+to"
    r"|\bno\s+(?:\w+\s+){0,3}?cyto(?:toxic|xic)"
    r"|\bno\s+(?:detectable|significant|apparent|discernable|discernible|obvious)"
    r"\s+(?:\w+\s+){0,2}?(?:toxic|cyto(?:toxic|xic))"
    r"|\bno\s+(?:toxicity|cytotoxicity)\b"
    r"|\bno\s+effect\s+on\s+(?:the\s+)?(?:viabilit|proliferat|growth)"
    r"|\b(?:did|does|was|were)\s+not\s+(?:\w+\s+){0,3}?"
    r"(?:cyto(?:toxic|xic)|toxic|permeabili|affect|reduce|inhibit|exhibit)"
    r"|\blittle\s+(?:to\s+no\s+)?(?:effect|cyto(?:toxic|xic)|toxicity)"
    r"|\bharmless\b|\bbiocompatible\b",
    re.I,
)

_SEP = r"\s*[=:]\s*" if POTENCY_NEEDS_SEPARATOR else r"\s*[=:]?\s*"
_NUMERIC_50 = re.compile(r"\b(?:IC|CC|LC|LD|GI|TC|EC)50\b" + _SEP + r"[\d.]", re.I)
_BOUNDED_50 = re.compile(
    r"\b(?:IC|CC|LC|LD|GI|TC|EC)50\b\s*[><\u2265]\s*=?\s*[\d.]", re.I)
# The separator requirement is what stops the peptide NAME "TC19" in
# "Up to 40 uM TC19 did not permeabilize..." being read as a TC-19 endpoint.
_SUB_50 = re.compile(
    r"\b(?:IC|CC|LC|LD|GI|TC|EC)(\d{1,2})\b" + _SEP + r"[\d.]", re.I)

_ANY_PCT = re.compile(r"([\d.]+)\s*%")
_VIAB_CTX = re.compile(r"viabilit|surviv|alive|living|proliferat", re.I)
_DEATH_CTX = re.compile(
    r"death|dead|kill|lysis|lysed|cyto(?:toxic|xic)|inhibition|hemoly", re.I)
# "viability was decreased by 5%" is a loss, not a level.
_DECREASE = re.compile(r"decreas|reduc|lower|drop|loss|declin", re.I)


def _strip_empty_parens(text: str) -> str:
    """Remove only parentheticals that carry no digits.

    "MHC (minimal hemolytic concentration) = 250 uM" loses a useless gloss,
    while "U251(IC50=44.49ug/mL)" keeps its value.
    """
    return re.sub(r"\((?=[^()]*\))(?![^()]*\d)[^()]*\)", " ", text)


def dramp_cytotoxicity_state(text: str | None) -> str:
    """Classify DRAMP free-text Cytotoxicity.

    Precedence is config-declared (`cytotoxic_rule_precedence`) because one
    cell can hold several readings at once, e.g.
    "Vero E6: CC10=0.36 nM, CC50=1.99 nM; hACE2-293T: CC50>200 nM".
    """
    if text is None:
        return "unlabelled"
    s = str(text).strip()
    if not s:
        return "unlabelled"
    flat = _strip_empty_parens(s)
    pcts = [v for v in (_safe_float(x) for x in _ANY_PCT.findall(s))
            if v is not None]

    for rule in CYTOTOXIC_PRECEDENCE:
        if rule == "no_information":
            # Checked first and never overridden: an absence of information is
            # not an absence of toxicity.
            if UNLABELLED_PAT.search(s):
                return "unlabelled"

        elif rule == "explicit_negation":
            if _CYTO_NEGATION.search(s) or NEGATIVE_PAT.search(s):
                return "negative"

        elif rule == "numeric_50_endpoint":
            if _NUMERIC_50.search(flat):
                return "positive"

        elif rule == "bounded_50_endpoint":
            if _BOUNDED_50.search(flat):
                return "negative"

        elif rule == "death_percentage":
            if not pcts:
                continue
            # A decrease phrase makes the numbers a LOSS of viability, which is
            # a death reading however the sentence is framed.
            if _DECREASE.search(s) and _VIAB_CTX.search(s):
                return ("positive" if max(pcts) >= CYTOTOXIC_POSITIVE_PCT
                        else "negative")
            if _DEATH_CTX.search(s) and not _VIAB_CTX.search(s):
                return ("positive" if max(pcts) >= CYTOTOXIC_POSITIVE_PCT
                        else "negative")

        elif rule == "viability_percentage":
            if not pcts or not _VIAB_CTX.search(s):
                continue
            if not VIABILITY_IS_INVERTED:
                return "positive"
            # Every percentage in the cell is a viability level, so the LOWEST
            # is the worst the cells fared and it decides.
            return ("positive" if min(pcts) <= 100.0 - CYTOTOXIC_POSITIVE_PCT
                    else "negative")

        elif rule == "sub_threshold_potency":
            m = _SUB_50.search(flat)
            if m:
                endpoint = _safe_float(m.group(1))
                if endpoint is not None and endpoint < CYTOTOXIC_POSITIVE_PCT:
                    return ("positive" if SUB_THRESHOLD_POTENCY_IS_POSITIVE
                            else "negative")
                return "positive"

        elif rule == "unlabelled":
            return "unlabelled"

    return "unlabelled"


# ---------------------------------------------------------------------------
# Cytotoxic: combining the Activity list with the Cytotoxicity column
# ---------------------------------------------------------------------------
# Pinned 2026-10-30 (config amp-discord-ref-2). An Activity-list term such as
# "Cytotoxic" or "Anti Mammalian cells" counts as an assertion when the
# dedicated column is silent, for consistency with every other axis, which
# already takes its positives from the Activity list. The column wins whenever
# it carries a reading. "Anticancer" is excluded: selective toxicity to tumour
# cells is a therapeutic claim, not general mammalian-cell toxicity.

CYTO_TERM_COUNTS = bool(_TH["cytotoxic_activity_term_counts"])
CYTO_COLUMN_WINS = bool(_TH["cytotoxic_column_overrides_activity_term"])
CYTO_TERMS = [t.lower() for t in _TH["cytotoxic_activity_terms"]]
CYTO_TERMS_WEAK = [t.lower() for t in _TH.get("cytotoxic_activity_terms_weak") or []]
CYTO_TERMS_EXCLUDED = [t.lower() for t in _TH["cytotoxic_activity_terms_excluded"]]


def _norm_term(t: str) -> str:
    return re.sub(r"[-\s]+", " ", t.strip().lower())


def cytotoxic_activity_term(activity_text: str | None,
                            include_weak: bool = True) -> str | None:
    """The qualifying Activity term, or None. Excluded terms never qualify."""
    terms = [_norm_term(t) for t in re.split(r"[,;]", str(activity_text or ""))
             if t.strip()]
    accepted = CYTO_TERMS + (CYTO_TERMS_WEAK if include_weak else [])
    for t in terms:
        if any(t.startswith(x) for x in CYTO_TERMS_EXCLUDED):
            continue
        for x in accepted:
            if t.startswith(x):
                return t
    return None


def dramp_cytotoxic_state(activity_text: str | None,
                          cytotoxicity_text: str | None,
                          include_weak: bool = True) -> str:
    """Final cytotoxic label for a DRAMP record.

    The column is read first. If it carries a reading it decides. If it is
    silent, a qualifying Activity term makes the record positive.
    """
    column = dramp_cytotoxicity_state(cytotoxicity_text)
    if column != "unlabelled" and CYTO_COLUMN_WINS:
        return column
    if CYTO_TERM_COUNTS and cytotoxic_activity_term(activity_text, include_weak):
        return "positive"
    return column


# ---------------------------------------------------------------------------
# Per-RECORD verdicts
# ---------------------------------------------------------------------------
# Validation is scored per record, so a verdict must be computed from the exact
# text the labeller saw. An earlier scorer keyed verdicts by SEQUENCE and mapped
# back to an id, which gave records that share a sequence (320 sequences, 960
# records in DRAMP primary) another record's verdict.

def record_states(activity: str | None, hemolytic: str | None,
                  cytotoxicity: str | None) -> dict[str, str]:
    """Parser verdict on all three axes for ONE DRAMP record."""
    return {
        "antibacterial": dramp_activity_states(activity).get("antibacterial",
                                                             "unlabelled"),
        "hemolytic": dramp_hemolysis_state(hemolytic),
        "cytotoxic": dramp_cytotoxic_state(activity, cytotoxicity),
    }
