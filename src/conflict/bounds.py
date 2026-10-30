"""Qualifier and number-token handling — ref-3 CANDIDATE fixes.

NOT imported by the ref-2 parser. ref-2 is frozen; these functions are what
ref-3 will import, and until then src/validate/bound_token_audit.py patches
them in to measure what they change.

The bug class is source-independent. A bound or qualifier the parser does not
recognise is either dropped or, worse, read with the wrong sign:

  dbAMP   "(MIC > 100 μM)" has no '=' separator, so the measurement pattern
          misses it and the entry falls through to a POSITIVE listing.
          "(MIC=<=1µg/ml)" and "(Not active up to 150 µg/ml)" likewise.
  DBAASP  "≥ 800" is not matched by the '>' pattern and is dropped; "<1" and
          "<=0.005" are dropped although they assert activity.
  DRAMP   "84 ± 6.9% Hemolysis" — the percentage pattern takes the number
          immediately before '%', which is the ERROR BAR, so 84% reads as 6.9%.
          "Not active up to 375 µM" is not recognised as a bound.

Each function wraps the frozen ref-2 function rather than replacing its logic,
so the only behaviour that changes is the token handling named here.
"""

from __future__ import annotations

import re

from . import axes
from . import dramp_terms

_UNICODE = [
    (re.compile(r"[≥⩾≧]"), ">="), (re.compile(r"[≤⩽≦]"), "<="),
    (re.compile(r"＞|&gt;"), ">"), (re.compile(r"＜|&lt;"), "<"),
    (re.compile(r"μ"), "µ"),   # Greek mu -> micro sign, so units are recognised
]
# "84 ± 6.9" -> "84". The mean is the reading; the error bar is not.
_ERROR_BAR = re.compile(r"(\d+(?:\.\d+)?)\s*(?:±|\+/-|\+-)\s*\d+(?:\.\d+)?")
LESS_THAN = re.compile(r"^\s*<\s*=?\s*[\d.]+")
NOT_ACTIVE_UP_TO = re.compile(
    r"not\s+active\s+(?:up\s+)?(?:to|at)\s*([\d.]+)|inactive\s+(?:up\s+)?to\s*([\d.]+)",
    re.I)
_PROSE_NEGATIVE = re.compile(r"^\s*(?:not\s+active|inactive|no\s+activity)\b", re.I)


def normalise(s: str) -> str:
    for pat, rep in _UNICODE:
        s = pat.sub(rep, s)
    return s


# Switch so the error-bar fix can be measured separately from the bound fixes.
STRIP_ERROR_BARS = True


def strip_error_bars(s: str) -> str:
    return _ERROR_BAR.sub(r"\1", s) if STRIP_ERROR_BARS else s


def clean(s) -> str:
    return strip_error_bars(normalise(str(s if s is not None else "")))


# --- DBAASP / dbAMP measurement rows ----------------------------------------

def activity_state(concentration, note, unit: str | None = None) -> str | None:
    """ref-2 `axes.activity_state` with qualifier handling completed."""
    c = clean(concentration).strip()
    m = NOT_ACTIVE_UP_TO.search(c)
    if m:
        value = m.group(1) or m.group(2)
        return ("negative" if axes.informative_negative(f">{value}", unit)
                else None)
    if _PROSE_NEGATIVE.match(c):
        return "negative"
    if LESS_THAN.match(c):
        return "positive"           # activity reached at or below X
    return axes.activity_state(c, note, unit)


def hemolysis_state(row: dict) -> str | None:
    """ref-2 `axes.hemolysis_state` with '≥', '≤' and '<X' doses handled."""
    conc = clean(row.get("concentration")).strip()
    if LESS_THAN.match(conc):
        # >= threshold lysis reached at a dose below X is still a reading at
        # a numeric dose; drop the qualifier and let the ref-2 rule decide.
        conc = re.sub(r"^\s*<\s*=?\s*", "", conc)
    return axes.hemolysis_state({**row, "concentration": conc,
                                 "activityMeasureForLysisValue":
                                     clean(row.get("activityMeasureForLysisValue"))})


# --- dbAMP Targets strings ---------------------------------------------------

_DBAMP_MEASURE = re.compile(r"\((\w+)\s*(?:=\s*|(?=[<>]))([^)]*)\)")
_DBAMP_PROSE = re.compile(r"\(\s*(not\s+active\s+up\s+to\s*[\d.]+[^)]*)\)", re.I)
_UNIT = re.compile(r"(µg/ml|ug/ml|µM|uM|nM|mM|mg/ml|µg/g)", re.I)


def _unit(raw: str) -> str | None:
    u = _UNIT.search(raw)
    if not u:
        return None
    u = u.group(1)
    return ("µg/ml" if u.lower() in {"ug/ml", "µg/ml"}
            else "µM" if u.lower() in {"um", "µm"} else u)


def parse_dbamp_measurement(part: str):
    """ref-2 pattern plus: '=' optional before a qualifier, unicode
    qualifiers, Greek mu, and the "(Not active up to X)" prose form."""
    p = normalise(part)
    m = _DBAMP_MEASURE.search(p)
    if m:
        raw = strip_error_bars(m.group(2)).strip().replace(" ", "")
        return m.group(1).upper(), raw, _unit(raw)
    m = _DBAMP_PROSE.search(p)
    if m:
        text = m.group(1)
        return "NOTACTIVE", text, _unit(text.replace(" ", ""))
    return None, None, None


# --- DRAMP Hemolytic_activity column ------------------------------------------

def dramp_hemolysis_state(text) -> str:
    """ref-2 `dramp_hemolysis_state` on cleaned text, plus "not active up to"."""
    if text is None:
        return dramp_terms.dramp_hemolysis_state(text)
    s = clean(text)
    if NOT_ACTIVE_UP_TO.search(s) and not dramp_terms.UNLABELLED_PAT.search(s):
        return "negative"
    return dramp_terms.dramp_hemolysis_state(s)


# --- DRAMP Cytotoxicity column (validation only; not in the conflict table) --

def dramp_cytotoxic_state(activity_text, cytotoxicity_text) -> str:
    """ref-2 `dramp_cytotoxic_state` on cleaned column text."""
    c = None if cytotoxicity_text is None else clean(cytotoxicity_text)
    return dramp_terms.dramp_cytotoxic_state(activity_text, c)
