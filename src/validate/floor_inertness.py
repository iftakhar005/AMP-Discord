"""Does the 4-unit floor clause do anything?

The pinned rule: a ">X" bound is a negative only if X >= 4 uM or 4 ug/ml;
below that it gives no verdict. The flip validation (111 items) contained no
sub-floor bound, so the clause was never exercised by labellers. This counts
what it touches in the corpus, under the configuration ref-3 will use (fixed
organism map, note rows, admitted token fixes), and what the conflict table
would look like without it.

  assertions  DBAASP activity rows and dbAMP Targets measurements whose verdict
              is "no verdict" only because the bound is below the floor
  cells       Type A / B / U with the floor switched off, against the headline

    .venv\\Scripts\\python.exe -m src.validate.floor_inertness
"""

from __future__ import annotations

import io
import json
import zipfile
from collections import Counter

import openpyxl

from ..conflict import axes, bounds
from ..conflict import typed_conflicts as tc
from ..utils.config import load_config, resolve_path
from ..utils.provenance import require_fixed_map, stamped
from .type_a_sensitivity import b2_checker, distinct_type_a

OUT = resolve_path("tables")
RAW = resolve_path("raw")
# The floor as the config intends it. config.yaml nests the key under
# dramp_activity_terms, but axes reads it from thresholds, so at runtime the
# floor table is empty and every bound counts as negative (ref-1 and ref-2).
INTENDED = load_config()["dramp_activity_terms"]["negative_assertion_min_concentration"]
AS_RUN = dict(axes._NEG_FLOOR)


def use_token_fixes() -> None:
    bounds.STRIP_ERROR_BARS = True
    tc.activity_state = bounds.activity_state
    tc.hemolysis_state = bounds.hemolysis_state
    tc.parse_dbamp_measurement = bounds.parse_dbamp_measurement
    tc.dramp_hemolysis_state = bounds.dramp_hemolysis_state


def floor(on: bool) -> None:
    """on: the floor as configured and documented; off: as ref-1/ref-2 ran."""
    axes._NEG_FLOOR = dict(INTENDED) if on else dict(AS_RUN)


def verdicts(conc, note, unit):
    floor(True)
    a = bounds.activity_state(conc, note, unit)
    floor(False)
    b = bounds.activity_state(conc, note, unit)
    floor(True)
    return a, b


def main() -> None:
    require_fixed_map(__name__)
    use_token_fixes()
    c, examples = Counter(), []
    with open(RAW / "dbaasp" / "peptides_detail.jsonl", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue
            for a in rec.get("targetActivities") or []:
                if tc.target_axis((a.get("targetSpecies") or {}).get("name")) in ("mammalian", "unknown"):
                    continue
                unit = (a.get("unit") or {}).get("name")
                v1, v0 = verdicts(a.get("concentration"), a.get("note"), unit)
                c["dbaasp|activity_rows"] += 1
                if v1 is None and v0 == "negative":
                    c["dbaasp|sub_floor_bounds"] += 1
                    if len(examples) < 12:
                        examples.append(["dbaasp", str(a.get("concentration")), unit])
    with zipfile.ZipFile(RAW / "dbamp" / "dbAMP2024.zip") as zf:
        data = zf.read("dbAMP2024/dbAMP3_pepinfo.xlsx")
    wb = openpyxl.load_workbook(io.BytesIO(data), read_only=True)
    it = wb[wb.sheetnames[0]].iter_rows(values_only=True)
    h = list(next(it))
    i_t = h.index("Targets")
    for row in it:
        for part in str(row[i_t] or "").split("&&"):
            if not part.strip() or tc.target_axis(part) in ("mammalian", "unknown"):
                continue
            measure, value, unit = bounds.parse_dbamp_measurement(part)
            if measure is None:
                continue
            c["dbamp|measurements"] += 1
            v1, v0 = verdicts(value, None, unit)
            if v1 is None and v0 == "negative":
                c["dbamp|sub_floor_bounds"] += 1
                if len(examples) < 24:
                    examples.append(["dbamp", value, unit])
    wb.close()

    def cells():
        src = {"dramp": tc.assertions_dramp(), "dbamp": tc.assertions_dbamp(),
               "dbaasp": tc.assertions_dbaasp()}
        seen = {}
        for x in tc.type_conflicts(src):
            seen.setdefault((x.sequence, x.activity, x.matched_organism, x.negative_measurement), x)
        kinds = Counter(x.kind for x in seen.values())
        b2 = b2_checker()
        a = [x for x in distinct_type_a(src) if b2(x) is None]
        return {"by_kind": dict(kinds), "type_a_b2_removed": len(a)}

    floor(True)
    with_floor = cells()
    floor(False)
    without_floor = cells()
    floor(True)
    summary = {"configuration": "fixed organism map, note rows, admitted token fixes",
               "floor_as_run_in_ref2": AS_RUN, "floor_as_configured": INTENDED,
               "assertions": dict(c), "examples": examples,
               "cells_with_floor": with_floor, "cells_without_floor": without_floor,
               "type_a_moves": without_floor["type_a_b2_removed"] - with_floor["type_a_b2_removed"]}
    print(json.dumps(summary, indent=1, ensure_ascii=False))
    with open(OUT / "floor_inertness.json", "w", encoding="utf-8") as fh:
        json.dump(stamped(summary), fh, indent=2, ensure_ascii=False)
    print("-> floor_inertness.json")


if __name__ == "__main__":
    main()
