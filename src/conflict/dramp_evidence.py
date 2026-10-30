"""Parse DRAMP's Target_Organism field into per-organism measurements.

DRAMP's Activity field is a list of claimed activities. Its Target_Organism
field is the evidence: sections such as

    [Ref.11738090]Gram-positive bacteria: Staphylococcus aureus (MIC>100 µM);
    ##Gram-negative bacteria: Escherichia coli (MIC=18 µM);##Fungi: Candida
    albicans (MIC>100 µM).

Each section has a kingdom header; each organism carries a parenthetical with
one or more measurements. This module turns that into
    [Entry(header, organism, kingdom, [Measurement(measure, kind, value, unit)])]

used to ask whether a record's claim is supported by its own evidence.

Kingdom comes from the section HEADER first ("Fungi:", "Yeast:", "Gram-negative
bacteria:"), and only falls back to the organism name when the header says
nothing. The name fallback uses axes.target_axis, whose fungal-genus list is
known to be incomplete (the genus table is deferred), so header-less sections
are counted separately.

Not used by the ref-2 conflict typer, which reads only organisms from this
field. Nothing here changes a ref-2 verdict.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

from . import axes
from .bounds import normalise, strip_error_bars

_REF = re.compile(r"\[Ref[^\]]*\]\s*:?", re.I)
_SECTION_SPLIT = re.compile(
    r"##|;(?=\s*(?:\[Ref[^\]]*\]\s*)?[A-Z][A-Za-z0-9 \-/,()]{2,50}?\s*:)")
_HEADER = re.compile(r"^\s*([A-Za-z][^:()]{1,60}?)\s*:\s*(.*)$", re.S)
_ENTRY = re.compile(r"([^(),;]+?)\s*\(([^()]*)\)")
_MEAS = re.compile(
    r"\b((?:MIC|MBC|MFC|MLC|MEC|IC|EC|LC|LD|ED|GI)\d{0,2})\s*"
    r"(=\s*(?:>=|<=|>|<)?|>=|<=|>|<)\s*(\d+(?:\.\d+)?)\s*"
    r"(µg/ml|ug/ml|mg/ml|µM|uM|nM|mM|µg/g|%)?", re.I)
_NOT_ACTIVE = re.compile(r"not\s+active\s+(?:up\s+)?to\s*(\d+(?:\.\d+)?)\s*"
                         r"(µg/ml|ug/ml|mg/ml|µM|uM|nM|mM)?", re.I)

FUNGAL_HEADER = re.compile(r"fung|yeast|mou?ld|dermatophyt", re.I)
BACTERIAL_HEADER = re.compile(r"bacteri|gram[\s-]*(?:positive|negative|\+|-)", re.I)
OTHER_HEADER = re.compile(
    r"virus|viral|cell|tumou?r|cancer|erythro|blood|parasit|protozo|plasmodium"
    r"|leishmania|trypanosom|insect|nematode|plant|human|mammal", re.I)


@dataclass
class Measurement:
    measure: str
    kind: str            # "bound" (>X, >=X, not active up to X) | "value"
    value: float
    unit: str | None


@dataclass
class Entry:
    header: str
    organism: str
    kingdom: str         # antibacterial | antifungal | other | unknown
    kingdom_from: str    # "header" | "name"
    measurements: list[Measurement] = field(default_factory=list)


def _unit(u: str | None) -> str | None:
    if not u:
        return None
    u = u.replace("μ", "µ")
    return ("µg/ml" if u.lower() in {"ug/ml", "µg/ml"}
            else "µM" if u.lower() in {"um", "µm"} else u)


def _kingdom(header: str, organism: str) -> tuple[str, str]:
    if FUNGAL_HEADER.search(header):
        return "antifungal", "header"
    if BACTERIAL_HEADER.search(header):
        return "antibacterial", "header"
    if header and OTHER_HEADER.search(header):
        return "other", "header"
    ax = axes.target_axis(organism)
    if ax in ("antibacterial", "antifungal"):
        return ax, "name"
    return ("other" if ax != "unknown" else "unknown"), "name"


def measurements(paren: str) -> list[Measurement]:
    text = strip_error_bars(normalise(paren))
    out = []
    for m in _MEAS.finditer(text):
        q = m.group(2).replace("=", "", 1) if m.group(2).startswith("=") else m.group(2)
        q = q.strip()
        kind = "bound" if q.startswith(">") else "value"
        try:
            out.append(Measurement(m.group(1).upper(), kind, float(m.group(3)),
                                   _unit(m.group(4))))
        except ValueError:
            pass
    for m in _NOT_ACTIVE.finditer(text):
        out.append(Measurement("NOTACTIVE", "bound", float(m.group(1)), _unit(m.group(2))))
    return out


def parse(target_organism) -> list[Entry]:
    text = normalise(str(target_organism or ""))
    text = _REF.sub(" ", text)
    entries: list[Entry] = []
    for section in _SECTION_SPLIT.split(text):
        section = section.strip().strip(".;")
        if not section:
            continue
        hm = _HEADER.match(section)
        header, body = (hm.group(1).strip(), hm.group(2)) if hm else ("", section)
        for em in _ENTRY.finditer(body):
            org = em.group(1).strip(" .;:")
            if not org:
                continue
            kingdom, src = _kingdom(header, org)
            entries.append(Entry(header, org, kingdom, src, measurements(em.group(2))))
    return entries


def axis_measurements(entries: list[Entry], axis: str) -> list[Measurement]:
    return [m for e in entries if e.kingdom == axis for m in e.measurements]


def kingdoms(entries: list[Entry]) -> set[str]:
    return {e.kingdom for e in entries}
