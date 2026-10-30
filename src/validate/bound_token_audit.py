"""Bound-token audit across all three parsers, and the composed corrected headline.

Part 1 — AUDIT. The dbAMP '=' gap is one instance of a source-independent bug
class: qualifier and number tokens the parser does not recognise ('>', '≥',
'>=', '=>', '<', '≤', unicode and full-width forms, Greek μ, "not active up
to X", and "mean ± error" readings). Every parser entry point that feeds the
conflict table is run twice on the same input, ref-2 and the ref-3 candidate
in src/conflict/bounds.py, and every input whose verdict changes is counted per
source, per entry point and per token form.

Part 2 — COMPOSED HEADLINE. Fixes interact (a spelling fix can create a DRAMP
positive whose only contradiction exists because a dbAMP bound is now read
correctly), so their deltas do not add. The typed-conflict table is built once
per combination, each from the same frozen config:

    ref2                         as frozen
    spelling                     misspelled DRAMP activity terms corrected
    bounds                       qualifier fixes, error bars NOT stripped
    spelling+bounds              the composed figure asked for
    spelling+bounds+error_bars   plus the "mean ± error" fix found by the audit

Nothing in src/conflict is changed: ref-2 stays frozen. These become the ref-3
figures once the fixes move into the parser and the config is re-frozen, at
which point the ref-3 run must reproduce them exactly.

Run:  .venv\\Scripts\\python.exe -m src.validate.bound_token_audit
"""

from __future__ import annotations

import json
import re
from collections import Counter, defaultdict

import openpyxl

from ..conflict import axes, bounds, dramp_terms
from ..conflict import typed_conflicts as tc
from ..utils.config import load_config, resolve_path
from ..utils.provenance import stamped
from .activity_term_misspellings import corrected

OUT = resolve_path("tables")
RAW = resolve_path("raw")

STOCK = {
    "activity_state": tc.activity_state,
    "hemolysis_state": tc.hemolysis_state,
    "parse_dbamp_measurement": tc.parse_dbamp_measurement,
    "dramp_hemolysis_state": tc.dramp_hemolysis_state,
    "dramp_activity_states": tc.dramp_activity_states,
}

FORMS = [
    ("plus_minus_error_bar", r"±|\+/-"),
    ("unicode_ge_le", r"[≥⩾≧≤⩽≦]"),
    ("fullwidth_or_entity", r"[＞＜]|&[gl]t;"),
    ("not_active_up_to", r"not\s+active|inactive"),
    ("less_than", r"<"),
    ("missing_equals_before_bound", r"\(\s*\w+\s*[<>]"),
    ("greater_than", r">"),
    ("greek_mu", r"μ"),
]


def form_of(text: str) -> str:
    for name, pat in FORMS:
        if re.search(pat, text, re.I):
            return name
    return "other"


# --- Part 1: audit -----------------------------------------------------------

def audit() -> dict:
    tally: dict[str, Counter] = defaultdict(Counter)
    examples: dict[str, list] = defaultdict(list)
    current = {"src": None}

    def note(key: str, before, after, text: str):
        tally[key]["inputs"] += 1
        if before != after:
            k = f"{before}->{after} [{form_of(text)}]"
            tally[key][k] += 1
            tally[key]["changed"] += 1
            if len(examples[key + k]) < 3:
                examples[key + k].append(text[:110])

    def w_activity(conc, note_, unit=None):
        before = STOCK["activity_state"](conc, note_, unit)
        if current["src"] == "dbaasp":
            note("dbaasp|activity", before, bounds.activity_state(conc, note_, unit),
                 f"{conc} | {note_ or ''}")
        return before

    def w_hemolysis(row):
        before = STOCK["hemolysis_state"](row)
        note("dbaasp|hemolysis", before, bounds.hemolysis_state(row),
             f"{row.get('concentration')} | {row.get('activityMeasureForLysisValue')}")
        return before

    def w_dbamp(part):
        m0 = STOCK["parse_dbamp_measurement"](part)
        m1 = bounds.parse_dbamp_measurement(part)
        b = "positive(listing)" if m0[0] is None else STOCK["activity_state"](m0[1], None, m0[2])
        a = "positive(listing)" if m1[0] is None else bounds.activity_state(m1[1], None, m1[2])
        note("dbamp|targets", b, a, part)
        return m0

    def w_dramp_hem(text):
        before = STOCK["dramp_hemolysis_state"](text)
        note("dramp|hemolysis", before, bounds.dramp_hemolysis_state(text), str(text))
        return before

    tc.activity_state, tc.hemolysis_state = w_activity, w_hemolysis
    tc.parse_dbamp_measurement, tc.dramp_hemolysis_state = w_dbamp, w_dramp_hem
    try:
        for s in ("dramp", "dbamp", "dbaasp"):
            current["src"] = s
            getattr(tc, f"assertions_{s}")()
    finally:
        restore()

    # DRAMP cytotoxicity is not in the conflict table, but the validation
    # scores read it, so the same audit runs on the column.
    cfg = load_config()["strata"]["dramp"]
    files = {"general": "general_amps.xlsx", "clinical": "clinical_amps.xlsx"}
    for stratum in cfg["primary"]:
        wb = openpyxl.load_workbook(RAW / "dramp" / files[stratum], read_only=True)
        ws = wb[wb.sheetnames[0]]
        it = ws.iter_rows(values_only=True)
        h = list(next(it))
        if "Cytotoxicity" not in h:      # the clinical file has no such column
            wb.close()
            continue
        i_seq, i_act, i_cyt = h.index("Sequence"), h.index("Activity"), h.index("Cytotoxicity")
        for row in it:
            if not row[i_seq]:
                continue
            note("dramp|cytotoxicity (validation only)",
                 dramp_terms.dramp_cytotoxic_state(row[i_act], row[i_cyt]),
                 bounds.dramp_cytotoxic_state(row[i_act], row[i_cyt]), str(row[i_cyt]))
        wb.close()

    return {"by_entry_point": {k: dict(v) for k, v in tally.items()},
            "examples": dict(examples)}


# --- Part 2: composed headline -------------------------------------------------

def restore() -> None:
    for name, fn in STOCK.items():
        setattr(tc, name, fn)
    bounds.STRIP_ERROR_BARS = True


def configure(spelling: bool, bound_fixes: bool, error_bars: bool) -> None:
    restore()
    if spelling:
        tc.dramp_activity_states = lambda t: STOCK["dramp_activity_states"](
            corrected(str(t or "")))
    if bound_fixes:
        bounds.STRIP_ERROR_BARS = error_bars
        tc.activity_state = bounds.activity_state
        tc.hemolysis_state = bounds.hemolysis_state
        tc.parse_dbamp_measurement = bounds.parse_dbamp_measurement
        tc.dramp_hemolysis_state = bounds.dramp_hemolysis_state


def conflict_table() -> dict:
    sources = {"dramp": tc.assertions_dramp(), "dbamp": tc.assertions_dbamp(),
               "dbaasp": tc.assertions_dbaasp()}
    all_seqs = set().union(*[set(v) for v in sources.values()])
    shared = sum(1 for s in all_seqs if sum(1 for d in sources if sources[d].get(s)) >= 2)
    distinct = {}
    for c in tc.type_conflicts(sources):
        distinct.setdefault((c.sequence, c.activity, c.matched_organism,
                             c.negative_measurement), c)
    cs = list(distinct.values())
    by_kind = Counter(c.kind for c in cs)
    seqs = {k: len({c.sequence for c in cs if c.kind == k}) for k in by_kind}
    return {
        "sequences_in_2plus_sources": shared,
        "by_kind": dict(by_kind),
        "distinct_sequences_by_kind": seqs,
        "rates_pct_of_shared": {k: seqs.get(k, 0) / shared * 100 for k in
                                ("A_same_organism", "B_different_organism",
                                 "U_undetermined")},
        "cells": dict(Counter(f"{c.kind}|{c.positive_db}(+) vs {c.negative_db}(-)"
                              f"|{c.activity}" for c in cs)),
    }


RUNS = {
    "ref2": (False, False, False),
    "spelling": (True, False, False),
    "bounds": (False, True, False),
    "spelling+bounds": (True, True, False),
    "spelling+bounds+error_bars": (True, True, True),
}


def main() -> None:
    print("=" * 78)
    print("BOUND-TOKEN AUDIT - ref-2 vs ref-3 candidate, per source")
    print("=" * 78)
    a = audit()
    for key, c in a["by_entry_point"].items():
        print(f"\n  {key}: {c['inputs']:,} inputs, {c.get('changed', 0):,} change verdict")
        for k, v in sorted(c.items(), key=lambda x: -x[1]):
            if k not in ("inputs", "changed"):
                print(f"    {v:>6}  {k}")

    print("\n" + "=" * 78)
    print("COMPOSED HEADLINE - one conflict table per fix combination")
    print("HELD: fixes not independently validated - do not quote")
    print("=" * 78)
    runs = {}
    try:
        for name, flags in RUNS.items():
            configure(*flags)
            runs[name] = conflict_table()
            r = runs[name]
            print(f"  {name:<28} A {r['by_kind'].get('A_same_organism', 0):>4}  "
                  f"B {r['by_kind'].get('B_different_organism', 0):>4}  "
                  f"U {r['by_kind'].get('U_undetermined', 0):>5}   sequences A/B/U "
                  f"{r['distinct_sequences_by_kind'].get('A_same_organism', 0)}/"
                  f"{r['distinct_sequences_by_kind'].get('B_different_organism', 0)}/"
                  f"{r['distinct_sequences_by_kind'].get('U_undetermined', 0)}   "
                  f"shared {r['sequences_in_2plus_sources']:,}")
    finally:
        restore()

    base = runs["ref2"]["cells"]
    for name in ("spelling+bounds", "spelling+bounds+error_bars"):
        cur = runs[name]["cells"]
        moved = {k: (base.get(k, 0), cur.get(k, 0)) for k in sorted(set(base) | set(cur))
                 if base.get(k, 0) != cur.get(k, 0)}
        print(f"\n  cells that move, ref2 -> {name}:")
        for k, (x, y) in moved.items():
            print(f"    {k:<58} {x:>5} -> {y:>5}  ({y - x:+d})")
        runs[name]["cells_moved_from_ref2"] = {k: {"ref2": x, name: y}
                                               for k, (x, y) in moved.items()}

    with open(OUT / "bound_token_audit.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({
            "status": ("HELD - the candidate fixes are not yet independently "
                       "validated (src/validate/flip_validation.py); the composed "
                       "figures must not be quoted until every cell they rely on "
                       "is VALID"),
            "candidate_fixes": "src/conflict/bounds.py (not imported by ref-2)",
            "parser_unchanged": True,
            "audit": a,
            "composed": runs,
            "note": ("deltas between runs do not add; the composed run is the "
                     "figure, not the sum of single-fix deltas"),
        }), fh, indent=2, ensure_ascii=False)
    print("\n  report -> outputs/tables/bound_token_audit.json")


if __name__ == "__main__":
    main()
