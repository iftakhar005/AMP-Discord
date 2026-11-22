"""Type A by what the positive side is, in the headline configuration ((b2) removed).

Same kinds as headline_split (organism level), computed on the cells that
remain after (b2) removal, so section 0 can state how much of the headline
has a LABEL as its positive side:

  (a) evidence vs evidence   the positive side carries a measured positive value
                             for the organism (DBAASP or dbAMP measurement, or a
                             DRAMP label whose own record has a value for it)
  (b) label vs own evidence  a label whose own source's entries for the organism
                             are all bounds
  (c) label, no evidence     a label whose own source records no measurement for
                             the organism on that axis
  (u) unassessed             DRAMP labels on axes its organism parser does not
                             resolve (antiviral, antiparasitic)

The kind logic mirrors headline_split.main. As a check, the counts before
(b2) removal are reported beside headline_split's own output.

Population: distinct Type A cells (sequence, class, matched organism, negative
measurement). Denominator: 895 after (b2) removal.

    .venv\\Scripts\\python.exe -m src.validate.type_a_kinds
"""

from __future__ import annotations

import json
from collections import Counter, defaultdict

from ..conflict import typed_conflicts as tc
from ..conflict.dramp_evidence import parse
from ..conflict.dramp_terms import dramp_activity_states
from ..utils.config import resolve_path
from ..utils.provenance import require_fixed_map, stamped
from .hard_case_sheet import load_primary
from .headline_split import ASSESSED, classify_measurements, org_match
from .type_a_sensitivity import b2_checker, distinct_type_a

OUT = resolve_path("tables")


def make_kind(sources):
    """A function cell -> kind ('a', 'b', 'c', 'u'), as headline_split.main."""
    claims = defaultdict(list)
    for rec in load_primary():
        for axis, st in dramp_activity_states(rec["activity_raw"]).items():
            if st == "positive":
                claims[(rec["sequence"], axis)].append(parse(rec["target_organism_raw"]))

    def kind(c) -> str:
        if c.positive_db == "dbaasp":
            return "a"
        if c.positive_db == "dbamp":
            rows = [x for x in sources["dbamp"].get(c.sequence, []) if x.activity == c.activity]
            pos = [x for x in rows if x.state == "positive"
                   and x.organism.canonical == c.matched_organism]
            if any(x.grade == "measurement" for x in pos):
                return "a"
            own = [x for x in rows if x.grade == "measurement"]
            return "c" if not own else ("a" if any(x.state == "positive" for x in own) else "b")
        if c.activity not in ASSESSED:
            return "u"
        for_org = [m for entries in claims.get((c.sequence, c.activity), []) for e in entries
                   if e.kingdom == c.activity and org_match(e.organism, c.matched_organism)
                   for m in e.measurements]
        return {"value": "a", "bound": "b", "none": "c"}[classify_measurements(for_org)]

    return kind


def main() -> None:
    require_fixed_map(__name__)
    sources = {"dramp": tc.assertions_dramp(), "dbamp": tc.assertions_dbamp(),
               "dbaasp": tc.assertions_dbaasp()}
    kind = make_kind(sources)

    b2 = b2_checker()
    cells = distinct_type_a(sources)
    before = Counter(kind(c) for c in cells)
    kept = [c for c in cells if b2(c) is None]
    after = Counter(kind(c) for c in kept)
    by_pos = Counter(f"{c.positive_db}|{kind(c)}" for c in kept)
    try:
        hs = json.loads((OUT / "headline_by_kind.json").read_text(encoding="utf-8"))["by_kind_organism_level"]
    except (OSError, KeyError, ValueError):
        hs = None
    summary = {"population": "Type A cells, headline configuration",
               "type_a_before_b2_removal": len(cells), "type_a": len(kept),
               "by_kind_before_b2_removal": dict(before),
               "headline_split_by_kind_organism_level": hs,
               "matches_headline_split": hs == dict(before) if hs is not None else None,
               "by_kind": dict(after),
               "label_positive_b_plus_c": after["b"] + after["c"],
               "by_positive_db_and_kind": dict(by_pos)}
    print(json.dumps(summary, indent=1))
    with open(OUT / "type_a_kinds.json", "w", encoding="utf-8") as fh:
        json.dump(stamped(summary), fh, indent=2, ensure_ascii=False)
    print("-> type_a_kinds.json")


if __name__ == "__main__":
    main()
