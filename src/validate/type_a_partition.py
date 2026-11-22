"""Type A as defined: both sides hold an organism-level measurement for the same
organism and disagree. Category (a) only. (b) and (c) are separate classes.

The definition (per the study lead, set 31 October 2026) was not enforced:
(b) and (c) were counted inside Type A. This re-partitions every
configuration that has been quoted, so each superseded figure can be traced:

  C1  ref-2 note filter                  (the 659 configuration)
  C2  + NA "Not active" rows             (895)
  C3  + admitted token fixes             (899)
  C4  + 4-unit floor as configured       (887)
  C5  + one dbAMP assertion per measurement (Targets granularity fix)
  C6  + species-level organism match     (ref-3 candidate)

All with the fixed organism map and (b2) removed; "before (b2)" is given too.

Classes, as headline_split kinds (organism level):
  (a)  Type A        the positive side carries an organism-level measurement
  (b)  label vs own bounds   a label whose own source holds only bounds for it
  (c)  label without organism-level measurement, in these three databases, at
       these snapshot dates, as our parser extracts them
  (u)  unassessed    DRAMP labels on axes its organism parser does not resolve

For the final configuration, (c) is split further:
  DRAMP  the cited article (PMID join with DBAASP) holds a DBAASP measurement
         for the organism, which DRAMP did not curate / no such measurement found
  dbAMP  no PMID in dbAMP's bulk file, so no article join; dbAMP mirrors
         DBAASP for 99.1% of shared measurements, so these are "no independent
         measurement"
and the C4 -> C5 transitions give how many (c) cells the granularity fix
turns into (a).

    .venv\\Scripts\\python.exe -m src.validate.type_a_partition
"""

from __future__ import annotations

import json
import os
from collections import Counter

from ..conflict import axes, bounds
from ..conflict import typed_conflicts as tc
from ..utils.config import load_config, resolve_path
from ..utils.provenance import require_fixed_map, stamped
from .headline_split import org_match
from .same_paper_partition import dbaasp_rows, dramp_pmids
from .type_a_kinds import make_kind
from .type_a_sensitivity import b2_checker, distinct_type_a
from .hard_case_sheet import load_primary

OUT = resolve_path("tables")
STOCK = {k: getattr(tc, k) for k in ("activity_state", "hemolysis_state",
                                     "parse_dbamp_measurement", "dramp_hemolysis_state")}
FLOOR = load_config()["dramp_activity_terms"]["negative_assertion_min_concentration"]

CONFIGS = [
    ("C1_ref2_note_filter", dict(notes=False, tokens=False, floor=False, split=False, strict=False)),
    ("C2_note_rows", dict(notes=True, tokens=False, floor=False, split=False, strict=False)),
    ("C3_token_fixes", dict(notes=True, tokens=True, floor=False, split=False, strict=False)),
    ("C4_floor", dict(notes=True, tokens=True, floor=True, split=False, strict=False)),
    ("C5_dbamp_split", dict(notes=True, tokens=True, floor=True, split=True, strict=False)),
    ("C6_species_match", dict(notes=True, tokens=True, floor=True, split=True, strict=True)),
    # The floor waits on its own validation sheet: the candidate without it.
    ("C6_without_floor", dict(notes=True, tokens=True, floor=False, split=True, strict=True)),
]


def configure(notes, tokens, floor, split, strict) -> None:
    os.environ["AMP_NOTE_ROWS"] = "include" if notes else "off"
    os.environ["AMP_DBAMP_SPLIT"] = "include" if split else "off"
    os.environ["AMP_SPECIES_MATCH"] = "strict" if strict else "off"
    bounds.STRIP_ERROR_BARS = True
    for k, f in STOCK.items():
        setattr(tc, k, getattr(bounds, k) if tokens else f)
    axes._NEG_FLOOR = dict(FLOOR) if floor else {}


def main() -> None:
    require_fixed_map(__name__)
    b2 = b2_checker()
    results, keyed = {}, {}
    final = None
    for name, cfg in CONFIGS:
        configure(**cfg)
        src = {"dramp": tc.assertions_dramp(), "dbamp": tc.assertions_dbamp(),
               "dbaasp": tc.assertions_dbaasp()}
        seen = {}
        for x in tc.type_conflicts(src):
            seen.setdefault((x.sequence, x.activity, x.matched_organism, x.negative_measurement), x)
        kind = make_kind(src)
        cells = distinct_type_a(src)
        kept = [c for c in cells if b2(c) is None]
        k_before = Counter(kind(c) for c in cells)
        k_after = Counter(kind(c) for c in kept)
        by_src = Counter(f"{c.positive_db}|{kind(c)}" for c in kept)
        results[name] = {
            "config": cfg,
            "all_same_organism_cells_before_b2": len(cells),
            "b2_removed": len(cells) - len(kept),
            "all_same_organism_cells": len(kept),
            "type_a_category_a": k_after["a"],
            "class_b_label_vs_own_bounds": k_after["b"],
            "class_c_no_organism_level_measurement": k_after["c"],
            "class_c_by_source": {s: by_src[f"{s}|c"] for s in ("dramp", "dbamp", "dbaasp")},
            "unassessed_u": k_after["u"],
            "kinds_before_b2": dict(k_before),
            "type_b": sum(1 for x in seen.values() if x.kind == "B_different_organism"),
            "type_u": sum(1 for x in seen.values() if x.kind == "U_undetermined"),
            "type_a_sequences": len({c.sequence for c in kept if kind(c) == "a"}),
            "type_a_by_axis": dict(Counter(c.activity for c in kept if kind(c) == "a")),
        }
        keyed[name] = {(c.sequence, c.activity, c.matched_organism): kind(c) for c in kept}
        print(name, {k: results[name][k] for k in ("all_same_organism_cells", "type_a_category_a",
                                                     "class_b_label_vs_own_bounds",
                                                     "class_c_no_organism_level_measurement",
                                                     "unassessed_u")}, flush=True)
        if name == "C6_species_match":
            final = (src, kept, kind)

    # Granularity fix: C4 -> C5 transitions.
    a4, a5 = keyed["C4_floor"], keyed["C5_dbamp_split"]
    trans = Counter(f"{a4[k]}->{a5[k]}" for k in set(a4) & set(a5) if a4[k] != a5[k])
    trans["new_in_C5"] = len(set(a5) - set(a4))
    trans["gone_in_C5"] = len(set(a4) - set(a5))

    # Split (c) in the final configuration.
    src, kept, kind = final
    rows = dbaasp_rows()
    pm = dramp_pmids()
    dramp_recs = {}
    for rec in load_primary():
        for p in pm.get(rec["dramp_id"], ()):
            dramp_recs.setdefault((rec["sequence"], p), True)
    c_split = Counter()
    for c in kept:
        if kind(c) != "c":
            continue
        if c.positive_db == "dramp":
            shared = set(c.positive_pmids) & set(c.negative_pmids) if c.shared_pmid else set()
            in_article = any(org_match(r[0], c.matched_organism)
                             for p in shared for r in rows.get((c.sequence, p), []))
            if in_article:
                k = "dramp|shared_pmid|article_holds_dbaasp_measurement_not_curated_by_dramp"
            elif shared:
                k = "dramp|shared_pmid|no_dbaasp_measurement_for_organism_in_that_article"
            else:
                k = "dramp|no_shared_pmid|article_check_not_possible"
            c_split[k] += 1
        else:
            c_split[f"{c.positive_db}|no_independent_measurement_no_pmid_join"] += 1

    # dbAMP multi-measurement segments in the corpus.
    import io
    import zipfile
    import openpyxl
    with zipfile.ZipFile(resolve_path("raw") / "dbamp" / "dbAMP2024.zip") as zf:
        data = zf.read("dbAMP2024/dbAMP3_pepinfo.xlsx")
    wb = openpyxl.load_workbook(io.BytesIO(data), read_only=True)
    it = wb[wb.sheetnames[0]].iter_rows(values_only=True)
    h = list(next(it))
    i_t = h.index("Targets")
    seg = Counter()
    for row in it:
        for part in str(row[i_t] or "").split("&&"):
            n = len(tc._MEAS_PAREN.findall(part))
            seg["segments"] += 1
            if n >= 2:
                seg["multi_measurement_segments"] += 1
                seg["measurements_dropped_by_ref2"] += n - 1
    wb.close()

    summary = {"definition": "Type A = category (a): both sides hold an organism-level measurement "
                             "for the same organism and disagree",
               "absence_scope": "in these three databases, at these snapshot dates, as our parser extracts them",
               "configurations": results,
               "granularity_fix_transitions_C4_to_C5": dict(trans),
               "dbamp_targets_segments": dict(seg),
               "class_c_split_final": dict(c_split)}
    print(json.dumps({k: v for k, v in summary.items() if k != "configurations"}, indent=1))
    with open(OUT / "type_a_partition.json", "w", encoding="utf-8") as fh:
        json.dump(stamped(summary), fh, indent=2, ensure_ascii=False)
    print("-> type_a_partition.json")


if __name__ == "__main__":
    main()
