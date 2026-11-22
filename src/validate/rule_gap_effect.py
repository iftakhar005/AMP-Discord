"""What the known DRAMP rule gaps (methods §4) do to the figures ref-3 quotes.

Five records were found where the parser's rule disagrees with the model
consensus because of a small rule gap. Two (DRAMP33723, DRAMP33727: "Not
active up to" in the hemolysis cell) are recovered by the admitted token
fixes. Three remain known-wrong in ref-3:

  DRAMP29134  hemolysis "(LC50=110 uM)" stripped      parser unlabelled, consensus positive
  DRAMP32029  hemolysis "very low hemolytic activity" parser unlabelled, consensus negative
  DRAMP30627  cytotoxicity "No cytotixic"             parser unlabelled, consensus negative

The hemolysis verdicts are replaced by the consensus verdict for exactly these
records' texts, and the conflict table is typed again. The cytotoxic axis
emits no assertions into the conflict table, so DRAMP30627 cannot move a
conflict count; that is checked, not assumed.

Configuration: fixed organism map, note rows, admitted token fixes.

    .venv\\Scripts\\python.exe -m src.validate.rule_gap_effect
"""

from __future__ import annotations

import json
from collections import Counter

import openpyxl

from ..conflict import typed_conflicts as tc
from ..utils.config import resolve_path
from ..utils.provenance import require_fixed_map, stamped
from .floor_inertness import use_token_fixes
from .type_a_sensitivity import b2_checker, distinct_type_a

OUT = resolve_path("tables")
RAW = resolve_path("raw")
CONSENSUS = {"DRAMP29134": "positive", "DRAMP32029": "negative"}   # hemolytic
CYTOTOXIC_GAP = "DRAMP30627"


def texts() -> dict:
    wb = openpyxl.load_workbook(RAW / "dramp" / "general_amps.xlsx", read_only=True)
    it = wb[wb.sheetnames[0]].iter_rows(values_only=True)
    h = list(next(it))
    i_id, i_hem = h.index("DRAMP_ID"), h.index("Hemolytic_activity")
    out = {r[i_id]: r[i_hem] for r in it if r[i_id] in CONSENSUS}
    wb.close()
    return out


def run(override: dict | None):
    use_token_fixes()
    base = tc.dramp_hemolysis_state
    if override:
        tc.dramp_hemolysis_state = lambda t: override.get(t, base(t))
    src = {"dramp": tc.assertions_dramp(), "dbamp": tc.assertions_dbamp(),
           "dbaasp": tc.assertions_dbaasp()}
    tc.dramp_hemolysis_state = base
    seen = {}
    for x in tc.type_conflicts(src):
        seen.setdefault((x.sequence, x.activity, x.matched_organism, x.negative_measurement), x)
    b2 = b2_checker()
    a = [x for x in distinct_type_a(src) if b2(x) is None]
    dramp_hem = Counter(r.state for rows in src["dramp"].values() for r in rows
                        if r.activity == "hemolytic")
    emitted_cytotoxic = sum(1 for db in src.values() for rows in db.values() for r in rows
                            if r.activity == "cytotoxic" and r.db == "dramp")
    return {"by_kind": dict(Counter(x.kind for x in seen.values())),
            "hemolytic_cells_by_kind": dict(Counter(x.kind for x in seen.values()
                                                    if x.activity == "hemolytic")),
            "type_a_b2_removed": len(a),
            "dramp_hemolytic_assertions": dict(dramp_hem),
            "dramp_cytotoxic_assertions_emitted": emitted_cytotoxic}


def main() -> None:
    require_fixed_map(__name__)
    t = texts()
    override = {t[k]: v for k, v in CONSENSUS.items() if t.get(k)}
    as_shipped, corrected = run(None), run(override)
    delta = {
        "by_kind": {k: corrected["by_kind"].get(k, 0) - as_shipped["by_kind"].get(k, 0)
                    for k in set(as_shipped["by_kind"]) | set(corrected["by_kind"])},
        "hemolytic_cells_by_kind": {k: corrected["hemolytic_cells_by_kind"].get(k, 0)
                                    - as_shipped["hemolytic_cells_by_kind"].get(k, 0)
                                    for k in set(as_shipped["hemolytic_cells_by_kind"])
                                    | set(corrected["hemolytic_cells_by_kind"])},
        "type_a_b2_removed": corrected["type_a_b2_removed"] - as_shipped["type_a_b2_removed"],
    }
    summary = {"configuration": "fixed organism map, note rows, admitted token fixes",
               "records": {**CONSENSUS, CYTOTOXIC_GAP: "negative (cytotoxic)"},
               "recovered_by_token_fixes": ["DRAMP33723", "DRAMP33727"],
               "as_shipped": as_shipped, "with_consensus_verdicts": corrected, "delta": delta}
    print(json.dumps(summary, indent=1))
    with open(OUT / "rule_gap_effect.json", "w", encoding="utf-8") as fh:
        json.dump(stamped(summary), fh, indent=2, ensure_ascii=False)
    print("-> rule_gap_effect.json")


if __name__ == "__main__":
    main()
