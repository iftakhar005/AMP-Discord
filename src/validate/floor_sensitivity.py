"""Is the 4-unit floor a free parameter, and how do 40 sheet items become a
6-cell difference in Type A?

Three questions, none of which the validation sheet answers:

  window   The sheet's own structured values (not the models' reason text) give
           the gap the floor can sit in without changing any labelled item's
           verdict: per unit, the highest value a sub-floor item carries and the
           lowest an at-or-above-floor control carries. The same is computed over
           the whole candidate population, which is the figure that matters,
           because the 40 items are a sample of it.

  sweep    Type A (category a) recounted at several floor values across that
           window, in the C6 configuration. If the count does not move, the
           floor's value is not a free parameter and "why 4" has a measured
           answer rather than a stipulated one.

  mapping  30 of the 40 items fail the floor, yet the floor moves Type A by only
           6 cells (399 -> 393). The gap is not a discrepancy, and this writes
           down where it goes: distinct bound strings -> strings that sit on the
           negative side of a same-organism cell -> cells that survive
           deduplication by (sequence, activity, organism) -> cells whose
           positive side still carries an organism-level measurement. Each stage
           is counted, and the 6 cells are listed with their bounds.

    .venv\\Scripts\\python.exe -m src.validate.floor_sensitivity
"""

from __future__ import annotations

import json
import re
from collections import Counter, defaultdict

from ..conflict import axes, bounds
from ..conflict import typed_conflicts as tc
from ..utils.atomic import atomic_open
from ..utils.config import resolve_path
from ..utils.provenance import require_fixed_map, stamped
from .floor_validation import LABEL_DIR, MANIFEST, candidates, read_floor_labels
from .type_a_kinds import make_kind
from .type_a_partition import FLOOR, configure
from .recompute_orgmap import patch as fixed_organism_map
from .type_a_sensitivity import b2_checker, distinct_type_a

OUT = resolve_path("tables") / "ref3_orgmap"
SWEEP = [0.0, 2.0, 2.5, 3.0, 4.0, 8.0, 16.0, 32.0]
C6 = dict(notes=True, tokens=True, floor=True, split=True, strict=True)
_DBAASP = re.compile(r"concentration: (.*?) \| unit: (.*?) \| note:")
_GT = re.compile(r"^\s*>\s*=?\s*([\d.]+)")


def item_value(source: str, text: str):
    """(value, unit) from a sheet row's own text, parsed by our own parsers."""
    if source == "dbaasp_activity":
        m = _DBAASP.match(text)
        conc, unit = m.group(1), m.group(2).strip() or None
        g = _GT.match(bounds.clean(conc))
        return (float(g.group(1)) if g else None), unit
    seg = text.split("Targets segment: ", 1)[1]
    _, value, unit = bounds.parse_dbamp_measurement(seg)
    g = _GT.match(bounds.clean(str(value)))
    return (float(g.group(1)) if g else None), unit


def window(values) -> dict:
    """values: list of (value, unit, stratum). -> per-unit gap the floor can sit in."""
    out = {}
    for unit in sorted({u or "" for _, u, _ in values}):
        sub = [v for v, u, k in values if (u or "") == unit and k == "sub" and v is not None]
        ctl = [v for v, u, k in values if (u or "") == unit and k == "control" and v is not None]
        out[unit or "(none)"] = {
            "n_sub_floor": len(sub), "n_at_or_above_floor": len(ctl),
            "highest_sub_floor_value": max(sub) if sub else None,
            "lowest_at_or_above_floor_value": min(ctl) if ctl else None,
            "window": [max(sub), min(ctl)] if sub and ctl else None,
            "window_fold": (min(ctl) / max(sub)) if sub and ctl and max(sub) else None,
        }
    return out


def type_a(floor_value, b2) -> tuple:
    """-> (category-a count, {cell key: kind}, cells). floor_value None disables the floor.

    The cell key must be the same 4-tuple `distinct_type_a` and `type_a_partition`
    use — (sequence, activity, organism, negative_measurement). Keying on the
    first three instead merges cells that differ only in which bound is on the
    negative side, which undercounts: it gave 385/379 where the partition gives
    399/393, for the same 6-cell difference.
    """
    configure(**{**C6, "floor": False})
    if floor_value is not None:
        axes._NEG_FLOOR = {k: (floor_value if k != "_default" else v) for k, v in FLOOR.items()}
    src = {"dramp": tc.assertions_dramp(), "dbamp": tc.assertions_dbamp(),
           "dbaasp": tc.assertions_dbaasp()}
    kind = make_kind(src)
    kept = [c for c in distinct_type_a(src) if b2(c) is None]
    keyed = {(c.sequence, c.activity, c.matched_organism, c.negative_measurement): (kind(c), c)
             for c in kept}
    assert len(keyed) == len(kept), "distinct_type_a already deduplicates on this key"
    return sum(1 for k, _ in keyed.values() if k == "a"), keyed, kept


def main() -> None:
    # The published Type A figures are produced under the fixed organism map,
    # which recompute_orgmap.patch() installs by rebinding target_axis and
    # dramp_evidence._kingdom. type_a_partition.py does not install it itself
    # (its docstring assumes the driver has), so a direct run of that module
    # gives 399/405 where the driver's copy gives 393/399. Install it here, or
    # every count below is the unpatched variant.
    require_fixed_map(__name__)
    fixed_organism_map()

    items = json.loads(MANIFEST.read_text(encoding="utf-8"))["items"]
    runs = {p.stem: read_floor_labels(p) for p in sorted(LABEL_DIR.glob("*.csv"))}
    labelled = {i: next(iter(v)) if len(v := {r[i] for r in runs.values()}) == 1 else None
                for i in items}

    sheet_vals, by_item = [], {}
    for iid, it in items.items():
        v, u = item_value(it["source"], it["text"])
        assert v is not None, (iid, it["text"])
        # the labelled verdict must agree with the stratum the draw assigned
        exp = "no_verdict" if it["stratum"] == "sub" else "negative"
        assert labelled[iid] == exp, (iid, labelled[iid], exp)
        sheet_vals.append((v, u, it["stratum"]))
        by_item[iid] = {"value": v, "unit": u, "stratum": it["stratum"], "label": labelled[iid]}
    sheet_window = window(sheet_vals)

    pop = candidates()
    pop_vals = [(*item_value(s, t), k) for s, d in pop.items() for k in ("sub", "control") for t in d[k]]
    pop_vals = [(v, u, k) for v, u, k in pop_vals if v is not None]
    pop_window = window(pop_vals)

    # b2_checker() must be built BEFORE any configure() call (and after the map
    # patch) and reused, exactly
    # as type_a_partition does: it parses DRAMP activity states, so building it
    # under C6 instead of the default state changes what (b2) removes and shifts
    # every count by 6 (405/399 instead of 399/393).
    b2 = b2_checker()
    counts, keyed_at = {}, {}
    for f in SWEEP:
        n, keyed, _ = type_a(None if f == 0.0 else f, b2)
        counts[f] = n
        keyed_at[f] = keyed
        print(f"floor {f:>5} uM/ug-per-ml -> Type A (a) = {n}", flush=True)

    # mapping: 40 items -> 6 cells
    off, on = keyed_at[0.0], keyed_at[4.0]
    moved = {k: (off[k][0], on.get(k, ("absent",))[0]) for k in off
             if off[k][0] == "a" and (k not in on or on[k][0] != "a")}
    assert counts[0.0] == 399 and counts[4.0] == 393, (counts[0.0], counts[4.0])
    cells = []
    for k in sorted(moved, key=str):
        c = off[k][1]
        cells.append({"sequence": c.sequence, "activity": c.activity, "organism": c.matched_organism,
                      "negative_db": c.negative_db, "positive_db": c.positive_db,
                      "negative_measurement": list(c.negative_measurement or ()),
                      "kind_without_floor": moved[k][0], "kind_with_floor": moved[k][1],
                      "evidence": [str(e) for e in (c.evidence or [])][:4]})
    # stage counts: distinct sub-floor strings in the population, those that reach a cell
    sub_texts = {s: set(d["sub"]) for s, d in pop.items()}
    n_sub_texts = sum(len(v) for v in sub_texts.values())
    neg_values_in_moved = Counter(tuple(c["negative_measurement"]) for c in cells)
    summary = {
        "question": "is 4 a free parameter, and how do 40 items become a 6-cell difference",
        "sheet": {"n_items": len(items), "runs": list(runs),
                  "by_item": by_item, "window_per_unit": sheet_window},
        "population": {"distinct_sub_floor_texts": {s: len(v) for s, v in sub_texts.items()},
                       "distinct_at_or_above_floor_texts": {s: len(d["control"]) for s, d in pop.items()},
                       "window_per_unit": pop_window},
        "sweep": {"configuration": "C6 (notes, tokens, dbAMP split, strict species match)",
                  "floor_values": SWEEP, "note": "0.0 means the floor is off",
                  "type_a_category_a": {str(k): v for k, v in counts.items()},
                  "invariant_over": sorted(str(f) for f in SWEEP if f != 0.0
                                           and counts[f] == counts[4.0])},
        "mapping_40_items_to_6_cells": {
            "stage_1_distinct_sub_floor_bound_strings_in_population": n_sub_texts,
            "stage_2_sheet_sample_of_them": sum(1 for it in items.values() if it["stratum"] == "sub"),
            "stage_3_type_a_cells_the_floor_removes": len(cells),
            "distinct_bounds_behind_those_cells": {str(k): v for k, v in neg_values_in_moved.items()},
            "sheet_items_among_the_bounds_behind_those_cells":
                sorted(i for i, b in by_item.items() if b["stratum"] == "sub"
                       and any(abs(b["value"] - (c["negative_measurement"] or [0, 0, 0])[2]) < 1e-9
                               for c in cells if len(c["negative_measurement"] or []) > 2)),
            "cells": cells,
        },
    }
    with atomic_open(OUT / "floor_sensitivity.json") as fh:
        json.dump(stamped(summary), fh, indent=2, ensure_ascii=False)
    print(json.dumps({"sheet_window": sheet_window, "population_window": pop_window,
                      "sweep": {str(k): v for k, v in counts.items()},
                      "cells_removed_by_floor": len(cells)}, indent=1, ensure_ascii=False))
    print("-> ref3_orgmap/floor_sensitivity.json")


if __name__ == "__main__":
    main()
