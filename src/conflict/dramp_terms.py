"""DRAMP free-text rules: activity vocabulary and hemolysis readings.

DRAMP stores no measurements. Every DRAMP assertion is a reading of curator
prose, so these rules decide thousands of labels and they are the least
protected part of the pipeline — the shared-datum suppression that guards
dbAMP-vs-DBAASP cannot help here, because DRAMP has no datum to share.

Both rule sets live in one module, used by the probe and by the conflict typer,
so the two cannot drift. Every judgement call reads from config.yaml rather than
being hard-coded, because two of them were found by independent labellers
disagreeing and the paper has to be able to report either setting.

The consequential one is `bare_antimicrobial_is_antibacterial`. Two independent
labellers agreed on hemolysis (kappa 0.97) and disagreed on antibacterial
(kappa 0.47), and all 31 disagreements were that single rule.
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
