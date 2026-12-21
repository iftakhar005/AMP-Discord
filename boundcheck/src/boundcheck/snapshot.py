"""The source database snapshot: every MIC record, keyed (sequence, canonical species)."""

from __future__ import annotations

import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path

from .chem import normalise_unit, parse_concentration
from .species import Canonicaliser


def get(obj, path):
    """Follow a dotted path through dicts and lists ('unit.name', 'bacteria.0'); None when it breaks."""
    if path is None:
        return None
    for p in ([str(path)] if isinstance(path, int) else str(path).split(".")):
        if isinstance(obj, (list, tuple)):
            try:
                obj = obj[int(p)]
            except (ValueError, IndexError):
                return None
        elif isinstance(obj, dict) and p in obj:
            obj = obj[p]
        else:
            return None
    return obj


def open_text(path: Path, encoding="utf-8"):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding=encoding, newline="")
    return open(path, encoding=encoding, newline="")


class Snapshot:
    def __init__(self, pairs, id_to_seq, stats, species):
        self.pairs = pairs                  # (sequence, species) -> [(kind, x, canonical unit or None)]
        self.id_to_seq = id_to_seq
        self.stats = stats
        self.species = species

    def canonicaliser(self, aliases=None) -> Canonicaliser:
        return Canonicaliser(known=self.species, aliases=aliases)


def load_snapshot(path, cfg: dict, aliases=None) -> Snapshot:
    s = cfg["snapshot"]
    canon = Canonicaliser(aliases=aliases)
    pairs = defaultdict(list)
    id_to_seq = {}
    st = Counter()
    with open_text(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                st["unparseable_lines"] += 1
                continue
            st["records"] += 1
            seq = str(get(rec, s["sequence"]) or "").strip().upper()
            if s.get("id") is not None and get(rec, s["id"]) is not None:
                id_to_seq[get(rec, s["id"])] = seq
            if not seq:
                st["records_without_a_sequence"] += 1
            for a in get(rec, s["activities"]) or []:
                st["activities"] += 1
                if s.get("measure") and get(a, s["measure"]) != s.get("measure_equals", "MIC"):
                    continue
                sp = canon(get(a, s["species"]))
                if not sp:
                    st["activities_not_at_species_rank"] += 1
                    continue
                kind, nums = parse_concentration(get(a, s["concentration"]))
                if not kind:
                    st["activities_without_a_number"] += 1
                    continue
                pairs[(seq, sp)].append((kind, nums[0], normalise_unit(get(a, s["unit"]))))
                st["mic_rows_kept"] += 1
    return Snapshot(dict(pairs), id_to_seq, dict(st), {k[1] for k in pairs})
