"""A rule-based species canonicaliser: lower-case 'genus epithet', or None below/above species rank.

It is deliberately small. It does not know synonyms or reclassifications; a source that needs them supplies an
alias table in the layout (`[species_aliases]`). The AMP-Discord audit used a curated organism map instead, and
the README records how far the two disagree on the six benchmarks.
"""

from __future__ import annotations

import re
from collections import defaultdict

_FULL = re.compile(r"^\s*([A-Za-z][a-z]{2,})\s+([a-z]{2,})")
_ABBR = re.compile(r"^\s*([A-Za-z])\.\s*([a-z]{2,})")
_NOT_AN_EPITHET = {"sp", "spp", "species", "strain", "subsp", "cf", "var", "gen", "sensu", "and", "or", "the"}


class Canonicaliser:
    def __init__(self, known=(), aliases=None):
        self.aliases = {k.strip().lower(): v for k, v in (aliases or {}).items()}
        abbr = defaultdict(set)
        for c in known:
            g, _, e = c.partition(" ")
            if e and " " not in e:
                abbr[(g[:1], e)].add(c)
        self.abbr = {k: next(iter(v)) for k, v in abbr.items() if len(v) == 1}
        self.cache = {}

    def __call__(self, name):
        if name in self.cache:
            return self.cache[name]
        out = self._one(name)
        self.cache[name] = out
        return out

    def _one(self, name):
        if not name or not str(name).strip():
            return None
        s = str(name)
        if s.strip().lower() in self.aliases:
            return self.aliases[s.strip().lower()]
        m = _ABBR.match(s)
        if m:
            return self.abbr.get((m.group(1).lower(), m.group(2)))
        m = _FULL.match(s)
        if m and m.group(2) not in _NOT_AN_EPITHET:
            return f"{m.group(1).lower()} {m.group(2)}"
        return None
