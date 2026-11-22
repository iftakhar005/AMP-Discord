"""Type A split by conflict KIND, and the hard-case share of the DRAMP(+) cells.

A single Type A count invites reading every contradiction as two laboratories
measuring the same thing and disagreeing. Many are not. Each Type A
contradiction is classified by what its POSITIVE side actually is:

  (a) evidence vs evidence   the positive side carries a measured positive
                             value (a DBAASP or dbAMP measurement, or a label
                             whose own source records an on-axis value)
  (b) label vs own evidence  the positive side is a LABEL whose own source's
                             on-axis evidence is all unreached bounds. The
                             other database's negative agrees with that
                             evidence: the databases agree on the measurement
                             and differ only on the label
  (c) label, no evidence     the positive side is a label whose own source
                             records no on-axis measurement at all
  (u) unassessed             DRAMP labels on axes whose evidence kingdom the
                             Target_Organism parser does not resolve
                             (antiparasitic, antiviral)

For DRAMP, (a)/(b) are judged two ways. ORGANISM level: DRAMP's own entries
for the matched organism (strict; "the same measurement"). AXIS level: all of
DRAMP's on-axis entries in the claiming records (the ~94 reported earlier).

Hard-case share: of the DRAMP(+) Type A cells, how many rest ONLY on records
in the hard-case frame (src/validate/hard_case_sheet.py, any of S1-S4 on that
axis) and how many touch one. Hard-case precision applies only to that share;
the remainder takes the easy-case figure. Without the split, hard-case
precision is a lower bound on overall precision, not an estimate of it.

Cells are ref-2 (frozen). Parser unchanged.

    .venv\\Scripts\\python.exe -m src.validate.headline_split
"""

from __future__ import annotations

import json
from collections import Counter, defaultdict

from ..conflict import typed_conflicts as tc
from ..conflict.dramp_evidence import parse
from ..conflict.dramp_terms import dramp_activity_states
from ..conflict.organism import normalise
from ..utils.config import resolve_path
from ..utils.provenance import require_fixed_map, stamped
from .hard_case_sheet import load_primary, strata_for

OUT = resolve_path("tables")
ASSESSED = ("antibacterial", "antifungal")


def org_match(name: str, canonical: str) -> bool:
    o = normalise(name)
    if not o.matchable or not canonical:
        return False
    if o.rank == "species" and " " in canonical:
        return o.canonical == canonical
    return o.canonical.split()[0] == canonical.split()[0]


def classify_measurements(ms) -> str:
    if not ms:
        return "none"
    return "bound" if all(m.kind == "bound" for m in ms) else "value"


def main() -> None:
    # DRAMP primary records claiming each axis, keyed by (sequence, axis).
    require_fixed_map(__name__)
    claims: dict[tuple, list[dict]] = defaultdict(list)
    for rec in load_primary():
        states = dramp_activity_states(rec["activity_raw"])
        hard = {axis for _, axis, _ in strata_for(rec)}
        entries = parse(rec["target_organism_raw"])
        for axis, st in states.items():
            if st == "positive":
                claims[(rec["sequence"], axis)].append(
                    {"id": rec["dramp_id"], "entries": entries, "hard": axis in hard})

    sources = {"dramp": tc.assertions_dramp(), "dbamp": tc.assertions_dbamp(),
               "dbaasp": tc.assertions_dbaasp()}
    distinct = {}
    for c in tc.type_conflicts(sources):
        distinct.setdefault((c.sequence, c.activity, c.matched_organism,
                             c.negative_measurement), c)
    type_a = [c for c in distinct.values() if c.kind == "A_same_organism"]

    kind_org = Counter()          # organism-level for DRAMP; same for others
    kind_axis = Counter()         # axis-level for DRAMP; same for others
    by_cell = defaultdict(Counter)
    hard = Counter()
    cross = Counter()             # DRAMP cells: (organism-level, axis-level)
    examples = defaultdict(list)

    for c in type_a:
        cell = f"{c.positive_db}(+) vs {c.negative_db}(-)|{c.activity}"
        if c.positive_db == "dbaasp":
            k_org = k_axis = "a"
        elif c.positive_db == "dbamp":
            rows = [x for x in sources["dbamp"].get(c.sequence, [])
                    if x.activity == c.activity]
            pos_match = [x for x in rows if x.state == "positive"
                         and x.organism.canonical == c.matched_organism]
            if any(x.grade == "measurement" for x in pos_match):
                k = "a"
            else:
                own = [x for x in rows if x.grade == "measurement"]
                k = ("none" if not own else
                     "a" if any(x.state == "positive" for x in own) else "b")
                k = {"none": "c"}.get(k, k)
            k_org = k_axis = k
        else:  # dramp: a label; judge it against DRAMP's own evidence
            if c.activity not in ASSESSED:
                k_org = k_axis = "u"
            else:
                recs = claims.get((c.sequence, c.activity), [])
                on_axis = [m for r in recs for e in r["entries"]
                           if e.kingdom == c.activity for m in e.measurements]
                for_org = [m for r in recs for e in r["entries"]
                           if e.kingdom == c.activity
                           and org_match(e.organism, c.matched_organism)
                           for m in e.measurements]
                ax = classify_measurements(on_axis)
                og = classify_measurements(for_org)
                k_axis = {"value": "a", "bound": "b", "none": "c"}[ax]
                k_org = {"value": "a", "bound": "b", "none": "c"}[og]
                cross[f"org={k_org} axis={k_axis}"] += 1
                # Hard-case share of the DRAMP(+) cells.
                if recs and all(r["hard"] for r in recs):
                    hard["rests_only_on_hard_case_records"] += 1
                elif any(r["hard"] for r in recs):
                    hard["touches_a_hard_case_record"] += 1
                else:
                    hard["easy_case_only"] += 1
                if k_org == "b" and len(examples["b_org"]) < 8:
                    examples["b_org"].append({"sequence": c.sequence[:40],
                                              "axis": c.activity,
                                              "organism": c.matched_organism,
                                              "dramp_ids": [r["id"] for r in recs],
                                              "negative_db": c.negative_db})
            if c.activity not in ASSESSED:
                hard["axis_not_in_hard_case_frame"] += 1
        kind_org[k_org] += 1
        kind_axis[k_axis] += 1
        by_cell[cell][f"org:{k_org}"] += 1
        by_cell[cell][f"axis:{k_axis}"] += 1

    labels = {"a": "(a) evidence vs evidence", "b": "(b) label vs its own evidence",
              "c": "(c) label, no on-axis evidence", "u": "(u) unassessed axis"}
    print("=" * 78)
    print(f"TYPE A BY CONFLICT KIND (ref-2, {len(type_a)} contradictions)")
    print("=" * 78)
    print(f"  {'':<34}{'organism-level':>16}{'axis-level':>14}")
    for k in "abcu":
        print(f"  {labels[k]:<34}{kind_org[k]:>16,}{kind_axis[k]:>14,}")
    print("\n  by cell (organism-level / axis-level):")
    for cell in sorted(by_cell):
        v = by_cell[cell]
        o = " ".join(f"{k}={v['org:' + k]}" for k in "abcu" if v["org:" + k])
        a = " ".join(f"{k}={v['axis:' + k]}" for k in "abcu" if v["axis:" + k])
        print(f"    {cell:<42} {o:<22} | {a}")
    print("\n  DRAMP(+) cells, organism-level x axis-level:")
    for k, v in sorted(cross.items()):
        print(f"    {v:>5}  {k}")
    dramp_cells = sum(1 for c in type_a if c.positive_db == "dramp")
    print(f"\n  HARD-CASE SHARE of the {dramp_cells} DRAMP(+) Type A cells:")
    for k, v in hard.items():
        print(f"    {v:>5}  {k}")

    with open(OUT / "headline_by_kind.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({
            "configuration_of_cells": "ref-2",
            "type_a_total": len(type_a),
            "kinds": labels,
            "by_kind_organism_level": dict(kind_org),
            "by_kind_axis_level": dict(kind_axis),
            "by_cell": {k: dict(v) for k, v in by_cell.items()},
            "dramp_positive_cells": dramp_cells,
            "hard_case_share": dict(hard),
            "dramp_cells_organism_x_axis": dict(cross),
            "examples_b_organism_level": examples["b_org"],
            "note": ("(b) contradictions are the databases agreeing on the "
                     "measurement and differing only on a label; they are not "
                     "inter-laboratory measurement disagreement"),
        }), fh, indent=2, ensure_ascii=False)
    print("\n  report -> outputs/tables/headline_by_kind.json")


if __name__ == "__main__":
    main()
