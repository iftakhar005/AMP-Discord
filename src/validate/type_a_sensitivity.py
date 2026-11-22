"""Type A under both readings of a bound, with and without the (b2) cells.

Two questions, one table.

BOUND DEPENDENCY. Most Type A cells have ">X" as the negative side. A bound
says the peptide showed no inhibition up to the highest concentration tested,
so the claim is inactivity WITHIN THE TESTED RANGE, not absolute inactivity.
Reading 1 keeps bounds as negative. Reading 2 requires a non-bound negative:
bound rows stop counting as negatives and the typer runs again, so a cell that
also holds a stated "not active" row survives. Bound rows stay in the shared
measurement set, so copy suppression is unchanged.

(b2) REMOVAL. ref-2's assertions_dramp() copies the record-level Activity state
onto every organism in Target_Organism. DRAMP publishes no per-organism
active/inactive label (web table: organism | measurement). So the POSITIVE side
of a (b2) cell, where DRAMP's own entry for that organism is a bound and the
label is supported by other organisms, is this pipeline's inference about what
a record-level label covers. All (b2) cells are removed.

NOTE ROWS. A DBAASP row can state inactivity with no concentration: NA plus a
note such as "Not active up to 100 uM", a bound written as prose. ref-2 keeps
these rows on every class except antibacterial, where the measure filter drops
them because the row has no measure group. ref-3 includes them on every class
(headline); the ref-2 filter is reported as the other end of the span. For
each, the cells that rest on no stated ceiling of any kind are counted.

    .venv\\Scripts\\python.exe -m src.validate.type_a_sensitivity
"""

from __future__ import annotations

import csv
import json
import re
from collections import Counter, defaultdict
from dataclasses import replace

from ..conflict import typed_conflicts as tc
from ..conflict.dramp_evidence import parse
from ..conflict.dramp_terms import dramp_activity_states
from ..utils.config import resolve_path
from ..utils.provenance import require_fixed_map, stamped
from .hard_case_sheet import load_primary
from .headline_split import org_match

OUT = resolve_path("tables")
RAW = resolve_path("raw")


def dbaasp_note_rows() -> tuple[dict, set]:
    """(antibacterial negative rows that ref-2's measure filter drops, by
    sequence; (accession, species) of rows whose negative is a note stating a
    numeric ceiling)."""
    extra, ceilings = defaultdict(list), set()
    with open(RAW / "dbaasp" / "peptides_detail.jsonl", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue
            seqs = [str(rec["sequence"]).strip()] if rec.get("sequence") else []
            seqs += [str(m["sequence"]).strip() for m in rec.get("monomers") or []
                     if m.get("sequence")]
            acc = rec.get("dbaaspId") or rec.get("id")
            for a in rec.get("targetActivities") or []:
                sp = (a.get("targetSpecies") or {}).get("name")
                unit = (a.get("unit") or {}).get("name")
                conc, note = a.get("concentration"), str(a.get("note") or "")
                if tc.activity_state(conc, note, unit) != "negative":
                    continue
                if re.search(r"\d", note):
                    ceilings.add((str(acc), sp))
                measure = (a.get("activityMeasureGroup") or {}).get("name")
                if measure is None and tc.target_axis(sp) == "antibacterial":
                    row = tc.Assertion("dbaasp", "antibacterial", "negative", tc.normalise(sp),
                                       f"{acc}: ? {conc} {unit or ''} vs {sp}", grade="measurement",
                                       measurement=tc.measurement_key("?", conc))
                    for s in seqs:
                        if s:
                            extra[s].append(row)
    return extra, ceilings


def with_rows(sources, extra) -> dict:
    """sources with the note rows added on antibacterial. Idempotent: a row
    already present (same evidence) is not added twice."""
    out = dict(sources)
    merged = defaultdict(list)
    for seq, rows in sources["dbaasp"].items():
        merged[seq] = list(rows)
    for seq, rows in extra.items():
        have = {a.evidence for a in merged[seq] if a.activity == "antibacterial"}
        merged[seq].extend(r for r in rows if r.evidence not in have)
    out["dbaasp"] = merged
    return out


def is_note_row(a) -> bool:
    """An antibacterial NA-concentration negative: the rows ref-2 drops."""
    return (a.db == "dbaasp" and a.activity == "antibacterial" and a.state == "negative"
            and a.evidence.partition(": ")[2].startswith("? "))


def without_note_rows(sources) -> dict:
    """ref-2's behaviour: the antibacterial note rows filtered out."""
    out = dict(sources)
    out["dbaasp"] = defaultdict(list, {seq: [a for a in rows if not is_note_row(a)]
                                       for seq, rows in sources["dbaasp"].items()})
    return out


def is_ceiling_note(a, ceilings) -> bool:
    if a.state != "negative" or a.db != "dbaasp" or a.measurement:
        return False
    head, _, tail = a.evidence.partition(": ")
    return (head, tail.partition(" vs ")[2]) in ceilings


def without_ceilings(sources, ceilings) -> dict:
    return {db: {seq: [replace(a, state="bound_excluded")
                       if is_bound_negative(a) or is_ceiling_note(a, ceilings) else a
                       for a in rows]
                 for seq, rows in per.items()}
            for db, per in sources.items()}


def distinct_type_a(sources) -> list:
    seen = {}
    for c in tc.type_conflicts(sources):
        seen.setdefault((c.sequence, c.activity, c.matched_organism, c.negative_measurement), c)
    return [c for c in seen.values() if c.kind == "A_same_organism"]


def is_bound_negative(a) -> bool:
    return a.state == "negative" and bool(a.measurement and a.measurement[1])


def without_bound_negatives(sources) -> dict:
    return {db: {seq: [replace(a, state="bound_excluded") if is_bound_negative(a) else a
                       for a in rows]
                 for seq, rows in per.items()}
            for db, per in sources.items()}


def b2_checker():
    """A function cell -> DRAMP IDs if the cell is (b2), else None."""
    claims = defaultdict(list)
    for rec in load_primary():
        for axis, st in dramp_activity_states(rec["activity_raw"]).items():
            if st == "positive":
                claims[(rec["sequence"], axis)].append(
                    {"id": rec["dramp_id"], "entries": parse(rec["target_organism_raw"])})

    def b2_ids(c):
        """DRAMP IDs behind a (b2) cell, or None if the cell is not (b2)."""
        if c.positive_db != "dramp" or c.activity not in ("antibacterial", "antifungal"):
            return None
        recs = claims.get((c.sequence, c.activity), [])
        on_axis = [m for r in recs for e in r["entries"] if e.kingdom == c.activity
                   for m in e.measurements]
        for_org = [m for r in recs for e in r["entries"] if e.kingdom == c.activity
                   and org_match(e.organism, c.matched_organism) for m in e.measurements]
        if for_org and all(m.kind == "bound" for m in for_org) and any(
                m.kind == "value" for m in on_axis):
            return [r["id"] for r in recs]
        return None

    return b2_ids


def main() -> None:
    require_fixed_map(__name__)
    b2_ids = b2_checker()

    def report(cells) -> tuple[dict, list]:
        removed = [(c, b2_ids(c)) for c in cells]
        removed = [(c, i) for c, i in removed if i is not None]
        gone = {id(c) for c, _ in removed}
        kept = [c for c in cells if id(c) not in gone]
        return ({"type_a": len(cells),
                 "b2": len(removed),
                 "type_a_b2_removed": len(kept),
                 "sequences": len({c.sequence for c in cells}),
                 "sequences_b2_removed": len({c.sequence for c in kept}),
                 "negative_side_is_bound": sum(
                     1 for c in cells if c.negative_measurement and c.negative_measurement[1]),
                 "negative_side_is_bound_b2_removed": sum(
                     1 for c in kept if c.negative_measurement and c.negative_measurement[1]),
                 "by_axis": dict(Counter(c.activity for c in cells)),
                 "by_axis_b2_removed": dict(Counter(c.activity for c in kept))}, removed)

    sources = {"dramp": tc.assertions_dramp(), "dbamp": tc.assertions_dbamp(),
               "dbaasp": tc.assertions_dbaasp()}
    extra, ceilings = dbaasp_note_rows()
    included = with_rows(sources, extra)          # ref-3: the rows count on every class
    filtered = without_note_rows(sources)         # ref-2: dropped on antibacterial only
    head, removed = report(distinct_type_a(included))
    head_nc, _ = report(distinct_type_a(without_ceilings(included, ceilings)))
    ref2, _ = report(distinct_type_a(filtered))
    ref2_nc, _ = report(distinct_type_a(without_ceilings(filtered, ceilings)))

    with open(OUT / "b2_removed_cells.csv", "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["axis", "organism", "negative_db", "dramp_ids"])
        for c, ids in sorted(removed, key=lambda x: (x[0].activity, x[0].matched_organism)):
            w.writerow([c.activity, c.matched_organism, c.negative_db, ";".join(ids)])
    print("note rows included (headline):", head)
    print("  no stated ceiling of any kind:", head_nc)
    print("ref-2 note filter (span)      :", ref2)
    print("  no stated ceiling of any kind:", ref2_nc)
    with open(OUT / "type_a_sensitivity.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({
            "headline_note_rows_included": head,
            "headline_no_stated_ceiling": head_nc,
            "ref2_note_filter": ref2,
            "ref2_note_filter_no_stated_ceiling": ref2_nc,
            "antibacterial_note_rows": sum(len(v) for v in extra.values()),
            "claim_scope": "measured inactivity within the tested concentration range",
            "b2_source_of_organism_level_attachment": (
                "typed_conflicts.assertions_dramp copies the record-level Activity state "
                "onto every Target_Organism organism; DRAMP publishes no per-organism "
                "active/inactive label"),
        }), fh, indent=2, ensure_ascii=False)
    print("-> type_a_sensitivity.json, b2_removed_cells.csv")


if __name__ == "__main__":
    main()
