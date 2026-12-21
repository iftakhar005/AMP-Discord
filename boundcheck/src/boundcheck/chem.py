"""Concentration strings, units and peptide mass.

The residue masses and the parser's relation rules are the ones the AMP-Discord audit used, so a number from
this package is comparable with the audit's: average residue masses plus 18.015 Da of water, `>` and `>=` both a
lower bound, a leading `<` an upper bound, `a-b` a range, anything else a value.
"""

from __future__ import annotations

import re

RESIDUE = {"A": 71.0788, "R": 156.1875, "N": 114.1038, "D": 115.0886, "C": 103.1388,
           "E": 129.1155, "Q": 128.1307, "G": 57.0519, "H": 137.1411, "I": 113.1594,
           "L": 113.1594, "K": 128.1741, "M": 131.1926, "F": 147.1766, "P": 97.1167,
           "S": 87.0782, "T": 101.1051, "W": 186.2132, "Y": 163.1760, "V": 99.1326}
WATER = 18.015
_NUM = re.compile(r"(\d+(?:\.\d+)?)")

# canonical unit -> class; "molar" units convert by a fixed factor, "mass" units need the peptide's mass
UNIT_ALIASES = {"µM": "uM", "μM": "uM", "uM": "uM", "nM": "nM", "mM": "mM",
                "µg/ml": "ug/ml", "μg/ml": "ug/ml", "ug/ml": "ug/ml", "µg/mL": "ug/ml", "μg/mL": "ug/ml", "ug/mL": "ug/ml"}
UNIT_CLASS = {"uM": "molar", "nM": "molar", "mM": "molar", "ug/ml": "mass"}
_MOLAR_TO_UM = {"uM": 1.0, "nM": 1e-3, "mM": 1e3}


def peptide_mw(seq: str):
    """Average mass in Da, or None for an empty sequence or one with a non-standard letter."""
    s = (seq or "").upper()
    if not s or any(ch not in RESIDUE for ch in s):
        return None
    return sum(RESIDUE[ch] for ch in s) + WATER


def normalise_unit(u):
    """Canonical unit name or None for a unit this package does not convert."""
    return UNIT_ALIASES.get((u or "").strip())


def to_um(x: float, unit: str, seq: str):
    """x in canonical `unit` -> µM, or None (mass unit with no defined mass, or unknown unit)."""
    if unit in _MOLAR_TO_UM:
        return x * _MOLAR_TO_UM[unit]
    if unit == "ug/ml":
        m = peptide_mw(seq)
        return x * 1000.0 / m if m else None
    return None


def parse_concentration(s):
    """-> (kind, numbers): kind is value | bound_gt | bound_lt | range, or None when no number is present."""
    c = str(s or "").strip().replace(" ", "")
    nums = [float(x) for x in _NUM.findall(c)]
    if not nums:
        return None, []
    if c.startswith(">"):
        return "bound_gt", nums[:1]
    if c.startswith("<"):
        return "bound_lt", nums[:1]
    if re.match(r"^\d+(?:\.\d+)?-\d+(?:\.\d+)?", c):
        return "range", nums[:2]
    return "value", nums[:1]
