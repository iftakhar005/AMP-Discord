"""Can the 200 (b2) cells be resolved from DRAMP's own data?

(b2): a DRAMP record-level label, supported by values against OTHER organisms,
paired by the ref-2 typer with an organism for which DRAMP's own measurement
is a bound. Before ruling them out, check what DRAMP actually claims at the
level it does structure: the Gram class. DRAMP's Activity list carries
Anti-Gram+ and Anti-Gram- terms, and its web record shows Target_Organism as
per-category tables (Gram-positive / Gram-negative / Fungi), the same content
as the bulk Target_Organism text this pipeline parses.

Each (b2) cell is classified by the matched organism's Gram class (from the
DRAMP section header it sits under):
  class_claim_contradicted  Activity names that Gram class, and EVERY DRAMP
                            measurement under that class is a bound: DRAMP's
                            own class-level claim contradicts its own data
  class_claim_supported     Activity names the class and another organism in
                            the class has a value: the claim is satisfied
                            elsewhere; the matched organism's inactivity
                            AGREES with the other database -> resolvable
  class_not_named           only a parent term (Antibacterial) or a non-Gram
                            axis: an axis-level label, resolvable the same way
  class_unknown             the matched organism has no Gram header

Also writes the b2 records' DRAMP IDs so the web structured tables can be
compared against the parsed bulk text for every one of them.

    .venv\\Scripts\\python.exe -m src.validate.b2_resolution
"""

from __future__ import annotations

import json
import re
from collections import Counter, defaultdict

from ..conflict import typed_conflicts as tc
from ..conflict.dramp_evidence import parse
from ..conflict.dramp_terms import dramp_activity_states
from ..utils.config import resolve_path
from ..utils.provenance import stamped
from .hard_case_sheet import load_primary
from .headline_split import org_match

OUT = resolve_path("tables")
GRAM_POS = re.compile(r"gram[\s-]*(?:positive|\+)", re.I)
GRAM_NEG = re.compile(r"gram[\s-]*(?:negative|-)", re.I)


def gram_of(header: str) -> str | None:
    if GRAM_POS.search(header):
        return "+"
    if GRAM_NEG.search(header):
        return "-"
    return None


def main() -> None:
    claims = defaultdict(list)
    for rec in load_primary():
        st = dramp_activity_states(rec["activity_raw"])
        terms = [t.strip().lower() for t in re.split(r"[,;，]", rec["activity_raw"])]
        for axis, s in st.items():
            if s == "positive":
                claims[(rec["sequence"], axis)].append({
                    "id": rec["dramp_id"], "entries": parse(rec["target_organism_raw"]),
                    "gram_pos": any("anti-gram+" in t for t in terms),
                    "gram_neg": any("anti-gram-" in t for t in terms)})

    sources = {"dramp": tc.assertions_dramp(), "dbamp": tc.assertions_dbamp(),
               "dbaasp": tc.assertions_dbaasp()}
    distinct = {}
    for c in tc.type_conflicts(sources):
        distinct.setdefault((c.sequence, c.activity, c.matched_organism,
                             c.negative_measurement), c)

    out, ids, examples = Counter(), set(), defaultdict(list)
    for c in distinct.values():
        if c.kind != "A_same_organism" or c.positive_db != "dramp" or c.activity not in (
                "antibacterial", "antifungal"):
            continue
        recs = claims.get((c.sequence, c.activity), [])
        on_axis = [m for r in recs for e in r["entries"] if e.kingdom == c.activity
                   for m in e.measurements]
        org_entries = [(r, e) for r in recs for e in r["entries"] if e.kingdom == c.activity
                       and org_match(e.organism, c.matched_organism)]
        for_org = [m for _, e in org_entries for m in e.measurements]
        is_b2 = (for_org and all(m.kind == "bound" for m in for_org)
                 and any(m.kind == "value" for m in on_axis))
        if not is_b2:
            continue
        ids.update(r["id"] for r in recs)
        grams = {gram_of(e.header) for _, e in org_entries} - {None}
        if c.activity != "antibacterial" or not grams:
            k = "class_not_named" if c.activity != "antibacterial" else "class_unknown"
        else:
            g = sorted(grams)[0]
            named = any((r["gram_pos"] if g == "+" else r["gram_neg"]) for r in recs)
            if not named:
                k = "class_not_named"
            else:
                in_class = [m for r in recs for e in r["entries"]
                            if e.kingdom == "antibacterial" and gram_of(e.header) == g
                            for m in e.measurements]
                k = ("class_claim_contradicted" if in_class and all(
                    m.kind == "bound" for m in in_class) else "class_claim_supported")
        out[k] += 1
        if len(examples[k]) < 5:
            examples[k].append({"dramp_ids": [r["id"] for r in recs], "axis": c.activity,
                                "organism": c.matched_organism, "negative_db": c.negative_db})

    total = sum(out.values())
    print(f"(b2) cells recomputed: {total}")
    for k, v in out.most_common():
        print(f"  {v:>4}  {k}")
    with open(OUT / "b2_resolution.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({"b2_cells": total, "by_class": dict(out),
                           "examples": dict(examples),
                           "dramp_ids_for_web_check": sorted(ids)}), fh, indent=2)
    print(f"  DRAMP records behind them: {len(ids)}")
    print("-> outputs/tables/b2_resolution.json")


if __name__ == "__main__":
    main()
