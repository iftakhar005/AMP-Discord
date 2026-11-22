"""dbAMP bounds written without '=' — a parser gap that reaches the headline.

dbAMP packs measurements into the Targets string. The parser's pattern expects
"(MIC=>64ug/ml)". A bound written "(MIC > 100 μM)" has no '=', does not match,
and the Targets entry falls through to a positive *listing*. So a measured
statement of inactivity is counted as an assertion of activity.

Found while checking which conflicts rest on DRAMP's antibacterial negatives:
two of them (DRAMP21612, DRAMP21614) were "dbAMP positive" on text reading
"MIC > 100 μM" against every listed strain.

This measures the reach of that gap under the frozen configuration by re-running
the typed conflicts with a widened pattern (also normalising Greek μ to µ so
the unit, and with it the negative floor, is recognised). The parser in
src/conflict is NOT changed: ref-2 is frozen and the fix belongs in ref-3.

Run:  .venv\\Scripts\\python.exe -m src.validate.dbamp_bound_parsing
"""

from __future__ import annotations

import json
import re
from collections import Counter

from ..conflict import typed_conflicts as tc
from ..utils.config import resolve_path
from ..utils.provenance import require_fixed_map, stamped

OUT = resolve_path("tables")
STOCK = tc.parse_dbamp_measurement
BOUND_NO_EQ = re.compile(r"\(\s*(\w+)\s*([<>≤≥]\s*=?[^)]*)\)")


def widened(part: str):
    """The stock parser, plus bounds written without '='."""
    m, v, u = STOCK(part)
    if m is not None:
        return m, v, u
    b = BOUND_NO_EQ.search(part)
    if not b:
        return None, None, None
    raw = (b.group(2).strip().replace(" ", "").replace("≥", ">=")
           .replace("≤", "<=").replace("μ", "µ"))
    uu = tc._UNIT.search(raw)
    unit = uu.group(1) if uu else None
    if unit:
        unit = ("µg/ml" if unit.lower() in {"ug/ml", "µg/ml"}
                else "µM" if unit.lower() in {"um", "µm"} else unit)
    return b.group(1).upper(), raw, unit


def run(parser) -> tuple[dict, list]:
    tc.parse_dbamp_measurement = parser
    try:
        src = {"dramp": tc.assertions_dramp(), "dbamp": tc.assertions_dbamp(),
               "dbaasp": tc.assertions_dbaasp()}
        distinct = {}
        for c in tc.type_conflicts(src):
            distinct.setdefault((c.sequence, c.activity, c.matched_organism,
                                 c.negative_measurement), c)
        return src, list(distinct.values())
    finally:
        tc.parse_dbamp_measurement = STOCK


def summary(cs: list) -> dict:
    by_kind = Counter(c.kind for c in cs)
    return {
        "by_kind": dict(by_kind),
        "distinct_sequences_by_kind": {
            k: len({c.sequence for c in cs if c.kind == k}) for k in by_kind},
        "cells": dict(Counter(f"{c.kind}|{c.positive_db}(+) vs {c.negative_db}(-)"
                              f"|{c.activity}" for c in cs)),
    }


def main() -> None:
    require_fixed_map(__name__)
    src0, cs0 = run(STOCK)
    affected = Counter()
    for rows in src0["dbamp"].values():
        for a in rows:
            if a.grade == "listing" and BOUND_NO_EQ.search(a.organism.raw or a.evidence):
                affected[a.activity] += 1
    grades = Counter(a.grade for rows in src0["dbamp"].values() for a in rows)
    _, cs1 = run(widened)
    s0, s1 = summary(cs0), summary(cs1)
    moved = {k: {"as_parsed": s0["cells"].get(k, 0), "bounds_read": s1["cells"].get(k, 0)}
             for k in sorted(set(s0["cells"]) | set(s1["cells"]))
             if s0["cells"].get(k, 0) != s1["cells"].get(k, 0)}

    print("=" * 74)
    print("dbAMP BOUNDS WITHOUT '=' - read as positive listings under ref-2")
    print("=" * 74)
    print(f"  affected dbAMP assertions: {sum(affected.values())} {dict(affected)}")
    print(f"  of {sum(grades.values()):,} dbAMP assertions {dict(grades)}")
    for k in ("A_same_organism", "B_different_organism", "U_undetermined"):
        print(f"  {k:<22} contradictions {s0['by_kind'].get(k, 0):>5} -> "
              f"{s1['by_kind'].get(k, 0):>5}   sequences "
              f"{s0['distinct_sequences_by_kind'].get(k, 0):>5} -> "
              f"{s1['distinct_sequences_by_kind'].get(k, 0):>5}")
    print("  cells that move:")
    for k, v in moved.items():
        print(f"    {k:<58} {v['as_parsed']:>5} -> {v['bounds_read']:>5}")

    with open(OUT / "dbamp_bound_parsing.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({
            "gap": "dbAMP Targets bounds without '=' parsed as positive listings",
            "parser_unchanged": True,
            "fix_belongs_in": "ref-3",
            "affected_dbamp_assertions": dict(affected),
            "dbamp_assertions_by_grade": dict(grades),
            "as_parsed_ref2": {k: v for k, v in s0.items() if k != "cells"},
            "bounds_read": {k: v for k, v in s1.items() if k != "cells"},
            "cells_that_move": moved,
        }), fh, indent=2, ensure_ascii=False)
    print("\n  report -> outputs/tables/dbamp_bound_parsing.json")


if __name__ == "__main__":
    main()
