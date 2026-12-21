"""Dataset adapters: three layouts (table, records, mapping) driven entirely by a layout file."""

from __future__ import annotations

import ast
import csv
import fnmatch
import json
from collections import Counter, defaultdict
from pathlib import Path

from .chem import UNIT_CLASS, normalise_unit, to_um
from .snapshot import get, open_text


def _files(path: Path, inp: dict):
    path = Path(path)
    if path.is_dir():
        pat = inp.get("glob")
        if not pat:
            raise ValueError("the dataset is a directory: the layout needs [input] glob")
        files = sorted(path.glob(pat))
    else:
        files = [path]
    ex = inp.get("exclude", [])
    return [f for f in files if not any(fnmatch.fnmatch(f.name, e) for e in ex)]


def _load_structured(f: Path, inp: dict):
    enc = inp.get("encoding", "utf-8")
    parse = inp.get("parse", "json")
    with open_text(f, enc) as fh:
        text = fh.read()
    if parse == "jsonl":
        return [json.loads(x) for x in text.splitlines() if x.strip()]
    if parse == "pyliteral":
        return ast.literal_eval(text)         # literals only: nothing in the file is executed
    return json.loads(text)


def _raw_rows(path, cfg):
    """Yield one getter per source row; a getter maps a field name to the raw cell."""
    inp = cfg["input"]
    fmt = inp["format"]
    for f in _files(path, inp):
        if fmt == "table":
            with open_text(f, inp.get("encoding", "utf-8")) as fh:
                for row in csv.DictReader(fh, delimiter=inp.get("delimiter", ",")):
                    yield (lambda name, row=row: row.get(name) if isinstance(name, str) else None)
        elif fmt == "records":
            obj = _load_structured(f, inp)
            if inp.get("records_path"):
                obj = get(obj, inp["records_path"])
            for rec in (obj.values() if isinstance(obj, dict) else obj):
                yield (lambda name, rec=rec: get(rec, name))
        else:                                                         # mapping: {key: {items: {item_key: {...}}}}
            obj = _load_structured(f, inp)
            idx = cfg["fields"].get("item_species_key_index")
            for key, entry in obj.items():
                items = get(entry, cfg["fields"]["items"]) or {}
                for ik, item in items.items():
                    def getter(name, key=key, entry=entry, ik=ik, item=item):
                        if name == "@key":
                            return key
                        if name == "@item_key":
                            return ik[idx] if idx is not None and isinstance(ik, (tuple, list)) else ik
                        if isinstance(name, str) and name.startswith("entry."):
                            return get(entry, name[6:])
                        return get(item, name)
                    yield getter


def _passes(getter, filters):
    for flt in filters:
        v = getter(flt["field"])
        if "equals" in flt and str(v) != str(flt["equals"]):
            return False
        if "in" in flt and str(v) not in [str(x) for x in flt["in"]]:
            return False
    return True


def _number(v, scale):
    try:
        x = float(str(v).strip().rstrip("."))
    except (TypeError, ValueError):
        return None
    if x != x:
        return None
    if scale == "log10":
        return 10.0 ** x
    if scale == "pmic":
        return 10.0 ** (6.0 - x)
    return x


def read_dataset(path, cfg: dict, canon, id_to_seq=None):
    """-> (stored, stats): stored[(sequence, species)] = [(µM, 'molar'|'mass')], where the class is the unit
    the dataset's own number is in (so a later comparison knows whether a bound was converted to reach it)."""
    f, v = cfg["fields"], cfg["value"]
    scope = set(f.get("species_scope") or [])
    stored = defaultdict(list)
    st = Counter()
    for g in _raw_rows(path, cfg):
        st["rows_read"] += 1
        if not _passes(g, cfg.get("filters", [])):
            st["rows_excluded_by_filter"] += 1
            continue
        if "sequence_from_id" in f:
            raw_id = g(f["sequence_from_id"])
            try:
                seq = (id_to_seq or {}).get(int(raw_id)) or (id_to_seq or {}).get(raw_id) or ""
            except (TypeError, ValueError):
                seq = ""
        else:
            seq = str(g(f["sequence"]) or "")
        seq = seq.strip().upper()
        if not seq:
            st["rows_without_a_sequence"] += 1
            continue
        sp = f["fixed_species"].lower() if "fixed_species" in f else canon(g(f["species"]))
        if not sp:
            st["rows_without_a_species_at_species_rank"] += 1
            continue
        if scope and sp not in scope:
            st["rows_outside_the_species_scope"] += 1
            continue
        x = _number(g(v["field"]), v.get("scale", "linear"))
        if x is None or x <= 0:
            st["rows_without_a_positive_number"] += 1
            continue
        raw_unit = v["unit"] if "unit" in v else g(v["unit_field"])
        raw_unit = (v.get("unit_map") or {}).get(str(raw_unit), raw_unit)
        unit = normalise_unit(raw_unit)
        if unit is None:
            st["rows_with_a_unit_this_package_does_not_convert"] += 1
            continue
        um = to_um(x, unit, seq)
        if um is None:
            st["rows_mass_unit_but_no_defined_mass"] += 1
            continue
        stored[(seq, sp)].append((um, UNIT_CLASS[unit]))
        st["rows_kept"] += 1
    return dict(stored), dict(st)
