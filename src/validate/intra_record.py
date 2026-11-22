"""Intra-record contradiction: a DRAMP label unsupported by its own evidence.

DEFINITION (activity field governs the claim). A DRAMP record asserts activity
on an axis when its Activity field names that axis, whatever its measurements
say. That is the definition used for the contradiction measurement, not a
scoring rule. It makes "label unsupported by its own evidence" a well-defined
quantity:

    the Activity field names the axis, the record carries at least one
    measurement against an organism of that kingdom, and EVERY such
    measurement is an unreached bound (">X", ">=X", "not active up to X").

That is a contradiction inside one record, before any cross-database
propagation. It needs no human labels: both halves are read from the record.

Reported per axis (antibacterial, antifungal) and per DRAMP entry type
(general, clinical; the patent file has no Target_Organism field). Two
denominators are given, because records with no on-axis measurement can be
neither supported nor contradicted:
    all records claiming the axis
    records claiming the axis that carry >= 1 on-axis measurement
A floor variant counts a record only if every bound reaches the configured
negative floor (4 µM / 4 µg/ml), i.e. the inactivity claim is informative.

Antibacterial is split by claim class: explicit term vs bare "Antimicrobial".

Second part: overlap with the Type A table. For each Type A contradiction with
DRAMP on the positive side, is the DRAMP side contradicted by DRAMP's OWN
evidence (every DRAMP primary record of that sequence that claims the axis and
carries on-axis measurements is all-bound)? A sample drawn from Type A records
is conditioned on another database holding a negative, so the within-frame
rate is NOT the corpus rate; both are reported, with that stated.

    .venv\\Scripts\\python.exe -m src.validate.intra_record
"""

from __future__ import annotations

import json
import re
from collections import defaultdict

import openpyxl

from ..conflict import dramp_terms
from ..conflict.axes import negative_floor
from ..conflict.dramp_evidence import axis_measurements, kingdoms, parse
from ..utils.config import load_config, resolve_path
from ..utils.provenance import require_fixed_map, stamped

RAW = resolve_path("raw")
OUT = resolve_path("tables")
FILES = {"general": "general_amps.xlsx", "clinical": "clinical_amps.xlsx"}
AXES = ("antibacterial", "antifungal")


def claim_class(axis: str, activity: str) -> str:
    if axis == "antibacterial" and dramp_terms.bare_antimicrobial_only(activity):
        return "bare_term"
    return "explicit"


_PMID = re.compile(r"\b\d{6,9}\b")


def n_references(pubmed_field, target_organism) -> int:
    """Distinct references on a record: Pubmed_ID values plus [Ref.N] tags.

    DRAMP 4.0 documents that a same-sequence entry from a new reference has
    its activity data ADDED to the existing record. A record carrying several
    references is where that merge can have joined contradictory evidence.
    """
    ids = set(_PMID.findall(str(pubmed_field or "")))
    ids |= set(re.findall(r"\[Ref[.:]\s*(\d{6,9})", str(target_organism or "")))
    return len(ids)


def informative(m) -> bool:
    return m.value >= negative_floor(m.unit)


def main() -> None:
    require_fixed_map(__name__)
    from ..conflict import typed_conflicts as tc
    per_seq: dict[tuple, list[str]] = defaultdict(list)   # (seq, axis) -> statuses
    tally = defaultdict(lambda: defaultdict(int))
    ids = defaultdict(list)
    for stratum, f in FILES.items():
        wb = openpyxl.load_workbook(RAW / "dramp" / f, read_only=True)
        ws = wb[wb.sheetnames[0]]
        it = ws.iter_rows(values_only=True)
        h = list(next(it))
        ix = {c: h.index(c) for c in h if c}
        for row in it:
            rid, seq = row[ix["DRAMP_ID"]], row[ix["Sequence"]]
            if not rid or not seq:
                continue
            act = str(row[ix["Activity"]] or "")
            states = dramp_terms.dramp_activity_states(act)
            entries = parse(row[ix["Target_Organism"]])
            for axis in AXES:
                if states.get(axis) != "positive":
                    continue
                cls = claim_class(axis, act)
                k = (stratum, axis, cls)
                t = tally[k]
                t["claim"] += 1
                ms = axis_measurements(entries, axis)
                per_seq[(str(seq).strip(), axis)].append(
                    "none" if not ms else
                    "all_bound" if all(m.kind == "bound" for m in ms) else "supported")
                if not ms:
                    if not entries:
                        t["no_parsed_evidence"] += 1
                    elif axis not in kingdoms(entries):
                        t["evidence_only_other_kingdoms"] += 1
                    else:
                        t["on_axis_organisms_without_measurement"] += 1
                    continue
                t["with_axis_measurement"] += 1
                multi = n_references(row[ix["Pubmed_ID"]] if "Pubmed_ID" in ix else None,
                                     row[ix["Target_Organism"]]) > 1
                t["measured_multi_reference"] += multi
                if all(m.kind == "bound" for m in ms):
                    t["all_bound_multi_reference"] += multi
                    t["all_bound"] += 1
                    ids[f"{stratum}|{axis}|{cls}"].append(str(rid).strip())
                    if all(informative(m) for m in ms):
                        t["all_bound_informative"] += 1
                if any(e.kingdom_from == "name" for e in entries if e.kingdom == axis):
                    t["kingdom_from_name"] += 1
        wb.close()

    print("=" * 78)
    print("INTRA-RECORD CONTRADICTION - Activity names the axis, every on-axis")
    print("measurement in the same record is an unreached bound")
    print("=" * 78)
    result = {}
    for k in sorted(tally):
        t = tally[k]
        key = "|".join(k)
        wm = t["with_axis_measurement"]
        rate_all = t["all_bound"] / t["claim"] if t["claim"] else 0.0
        rate_wm = t["all_bound"] / wm if wm else 0.0
        result[key] = {**t, "rate_of_claims": rate_all, "rate_of_measured": rate_wm,
                       "all_bound_ids": sorted(ids[key])}
        print(f"\n  {key}")
        print(f"    claims {t['claim']:>6,}   with on-axis measurement {wm:>6,}")
        print(f"    ALL BOUND {t['all_bound']:>5,}   = {rate_all * 100:5.1f}% of claims, "
              f"{rate_wm * 100:5.1f}% of measured   (floor-informative "
              f"{t['all_bound_informative']:,})")
        print(f"    no on-axis measurement: no parsed evidence "
              f"{t['no_parsed_evidence']:,}, only other kingdoms "
              f"{t['evidence_only_other_kingdoms']:,}, on-axis organisms without a "
              f"measurement {t['on_axis_organisms_without_measurement']:,}")
        if wm:
            print(f"    multi-reference records: all-bound "
                  f"{t['all_bound_multi_reference']}/{t['all_bound']}, all measured "
                  f"{t['measured_multi_reference']}/{wm}")
        print(f"    on-axis kingdom inferred from organism NAME (no header): "
              f"{t['kingdom_from_name']:,}")

    # --- overlap with Type A (ref-2) -----------------------------------------
    sources = {"dramp": tc.assertions_dramp(), "dbamp": tc.assertions_dbamp(),
               "dbaasp": tc.assertions_dbaasp()}
    distinct = {}
    for c in tc.type_conflicts(sources):
        distinct.setdefault((c.sequence, c.activity, c.matched_organism,
                             c.negative_measurement), c)
    overlap = {}
    print("\n  OVERLAP WITH TYPE A (ref-2), DRAMP on the positive side")
    for axis in AXES:
        cs = [c for c in distinct.values() if c.kind == "A_same_organism"
              and c.positive_db == "dramp" and c.activity == axis]
        o = defaultdict(int)
        for c in cs:
            st = [x for x in per_seq.get((c.sequence, axis), []) if x != "none"]
            if not st:
                o["dramp_side_unmeasured"] += 1
            elif all(x == "all_bound" for x in st):
                o["dramp_contradicted_by_own_evidence"] += 1
            elif any(x == "all_bound" for x in st):
                o["mixed_records"] += 1
            else:
                o["dramp_side_supported"] += 1
        overlap[axis] = {"type_a_dramp_positive": len(cs), **o}
        print(f"    {axis:<14} {len(cs):>4} contradictions: own-evidence contradicted "
              f"{o['dramp_contradicted_by_own_evidence']:>4}, supported "
              f"{o['dramp_side_supported']:>4}, mixed {o['mixed_records']:>3}, "
              f"unmeasured {o['dramp_side_unmeasured']:>4}")

    with open(OUT / "intra_record_contradiction.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({
            "definition": ("Activity field names the axis; >=1 measurement against an "
                           "organism of that kingdom; every such measurement is an "
                           "unreached bound"),
            "activity_field_governs": ("definition of the contradiction "
                                       "measurement, not a scoring rule"),
            "patent": "not applicable: the patent file has no Target_Organism field",
            "results": result,
            "type_a_overlap_ref2": overlap,
        }), fh, indent=2, ensure_ascii=False)
    print("\n  report -> outputs/tables/intra_record_contradiction.json")


if __name__ == "__main__":
    main()
