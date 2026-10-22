"""FROZEN snapshot of the pre-freeze DRAMP rules. Do not improve this file.

Its only job is to answer "which stratum would this record have been in at
draw time?" so that the validation sample can be partitioned into records that
were eligible for selection and records that were not.

That partition is what makes a top-up possible. Without it there is no way to
tell an expanded stratum's new members from its original ones, and no way to
show that precision on the two agrees.

Everything here is a verbatim copy of the rules as they stood when the
136-record sample was drawn, including their bugs:

  * UNLABELLED_PAT allowed only ONE word between "no" and "information", so
    "No hemolytic activity information found" was read as negative.
  * hemolysis and cytotoxicity both went through the same generic free-text
    classifier, with no notion of a percentage threshold, a ">X" bound, or the
    inversion of viability.
  * the antibacterial term list did not include antibiotic, antilisterial or
    anti-MRSA.

Because it is frozen, it must not import the live rule constants.
"""

from __future__ import annotations

import re

# Verbatim as they were at draw time.
LEGACY_UNLABELLED_PAT = re.compile(
    r"no\s+\w*\s*(information|data)\b"
    r"|not\s+(available|found|included)"
    r"|to\s+be\s+determined",
    re.I,
)
LEGACY_NEGATIVE_PAT = re.compile(
    r"\bnon[-\s]?(anti)?(microbial|bacterial|hemolytic|toxic|cytotoxic)"
    r"|\bno\s+(detectable\s+|significant\s+|adverse\s+|observable\s+)?"
    r"(hemolytic|haemolytic|cytotoxic|antimicrobial|antibacterial|inhibit\w*)"
    r"|\b(did\s+not|does\s+not|was\s+not|were\s+not)\s+"
    r"(show|exhibit|display|cause|induce|inhibit|detect)"
    r"|\bno\s+(activity|effect|inhibition|hemolysis|haemolysis|cytotoxicity)\b"
    r"|\binactive\b",
    re.I,
)


def legacy_classify_freetext(value: str | None) -> str:
    """The generic classifier that handled BOTH hemolysis and cytotoxicity."""
    if value is None:
        return "unlabelled"
    v = str(value).strip()
    if not v:
        return "unlabelled"
    if LEGACY_UNLABELLED_PAT.search(v):
        return "unlabelled"
    if LEGACY_NEGATIVE_PAT.search(v):
        return "negative"
    return "positive"


def legacy_antibacterial(activity_text: str | None) -> str:
    """The inline term matching that preceded the shared vocabulary."""
    text = str(activity_text or "")
    terms = [t.strip().lower() for t in re.split(r"[,;]", text) if t.strip()]
    if any(t.startswith("non-anti") or t.startswith("non anti") for t in terms):
        return "negative"
    if any("antibacterial" in t or "antimicrobial" in t or "antimrobial" in t
           for t in terms):
        return "positive"
    return "unlabelled"


def legacy_states(activity: str | None, hemolytic: str | None,
                  cytotoxicity: str | None) -> dict[str, str]:
    """Per-axis states exactly as they were when the sample was drawn."""
    return {
        "antibacterial": legacy_antibacterial(activity),
        "hemolytic": legacy_classify_freetext(hemolytic),
        "cytotoxic": legacy_classify_freetext(cytotoxicity),
    }
