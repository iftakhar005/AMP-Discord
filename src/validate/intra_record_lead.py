"""Section 0's lead: intra-record contradiction, with both denominators and a test.

A DRAMP record whose Activity field names an axis while every on-axis
measurement in that same record is an unreached bound. No resolver, no
organism attachment, no cross-database join, no PMID.

Reads intra_record_contradiction.json from the same output directory (the
configuration it was produced under), and re-runs intra_record with the
4-unit floor as configured to give the floor-informative count beside it.

Per axis (general stratum, explicit Activity term):
  all-bound / claims with an on-axis measurement
  all-bound / all claims
  and a two-proportion z test, antifungal vs antibacterial, under each
  denominator.

    .venv\\Scripts\\python.exe -m src.validate.intra_record_lead
"""

from __future__ import annotations

import contextlib
import io
import json
import math
import tempfile
from pathlib import Path

from ..conflict import axes
from ..utils.config import load_config, resolve_path
from ..utils.provenance import require_fixed_map, stamped

OUT = resolve_path("tables")
AXES = ("antibacterial", "antifungal")


def two_prop(a, n, b, m) -> dict:
    p1, p2 = a / n, b / m
    pool = (a + b) / (n + m)
    se = math.sqrt(pool * (1 - pool) * (1 / n + 1 / m))
    z = (p1 - p2) / se if se else None
    p = math.erfc(abs(z) / math.sqrt(2)) if z is not None else None
    return {"antifungal": f"{a}/{n}", "antibacterial": f"{b}/{m}", "p_antifungal": p1,
            "p_antibacterial": p2, "difference": p1 - p2, "z": z, "p_two_sided": p}


def main() -> None:
    require_fixed_map(__name__)
    res = json.loads((OUT / "intra_record_contradiction.json").read_text(encoding="utf-8"))["results"]
    from . import intra_record
    axes._NEG_FLOOR = dict(load_config()["dramp_activity_terms"]["negative_assertion_min_concentration"])
    with tempfile.TemporaryDirectory() as td:
        intra_record.OUT = Path(td)
        with contextlib.redirect_stdout(io.StringIO()):
            intra_record.main()
        floored = json.loads((Path(td) / "intra_record_contradiction.json").read_text(encoding="utf-8"))["results"]
    axes._NEG_FLOOR = {}
    per = {}
    for ax in AXES:
        r, f = res[f"general|{ax}|explicit"], floored[f"general|{ax}|explicit"]
        per[ax] = {"claims": r["claim"], "claims_with_on_axis_measurement": r["with_axis_measurement"],
                   "all_bound": r["all_bound"],
                   "all_bound_with_floor_as_configured": f.get("all_bound_informative"),
                   "share_of_measured": r["all_bound"] / r["with_axis_measurement"],
                   "share_of_all_claims": r["all_bound"] / r["claim"]}
    af, ab = per["antifungal"], per["antibacterial"]
    summary = {"population": "DRAMP general stratum, explicit Activity term per axis",
               "scope": "these records, at this snapshot, as our parser extracts their Target_Organism field",
               "per_axis": per,
               "test_share_of_measured": two_prop(af["all_bound"], af["claims_with_on_axis_measurement"],
                                                  ab["all_bound"], ab["claims_with_on_axis_measurement"]),
               "test_share_of_all_claims": two_prop(af["all_bound"], af["claims"],
                                                    ab["all_bound"], ab["claims"]),
               "other_strata": {k: {kk: v.get(kk) for kk in ("claim", "with_axis_measurement", "all_bound")}
                                for k, v in res.items() if not k.startswith("general|") or "bare_term" in k}}
    print(json.dumps(summary, indent=1))
    with open(OUT / "intra_record_lead.json", "w", encoding="utf-8") as fh:
        json.dump(stamped(summary), fh, indent=2, ensure_ascii=False)
    print("-> intra_record_lead.json")


if __name__ == "__main__":
    main()
