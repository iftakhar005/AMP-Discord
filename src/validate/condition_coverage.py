"""Fill rates of DBAASP's condition fields, for the snapshot this study uses.

The snapshot is DBAASP's August 2026 release (live site, asset version 4.1.2,
pulled 2026-08-27), the release the DBAASP V4 paper describes ("For the August
2026 release snapshot used in this manuscript"). V4 lists growth medium,
inoculum, pH and salt concentration among its curated condition fields. This
measures how often each is actually filled.

Population: every DBAASP targetActivities row, and the MIC subset, and the MIC
rows on antibacterial targets (map axis). Serum has no field of its own: it is
counted where the medium name or the note mentions serum, plasma or blood.

    .venv\\Scripts\\python.exe -m src.validate.condition_coverage
"""

from __future__ import annotations

import json
import re
from collections import Counter

from ..conflict.axes import target_axis
from ..utils.config import resolve_path
from ..utils.provenance import require_fixed_map, stamped

OUT = resolve_path("tables")
RAW = resolve_path("raw")
SERUM = re.compile(r"\bserum\b|\bFBS\b|\bFCS\b|\bplasma\b|\bwhole blood\b|\bblood\b", re.I)
FIELDS = ("medium", "cfu", "saltType", "ionicStrength", "ph", "note")


def value(a, k) -> str:
    v = a.get(k)
    v = v.get("name") if isinstance(v, dict) else v
    v = str(v).strip() if v is not None else ""
    return "" if v in ("", ".") else v


def main() -> None:
    require_fixed_map(__name__)
    pops = {"all_rows": Counter(), "mic_rows": Counter(), "mic_antibacterial_rows": Counter()}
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
                mic = (a.get("activityMeasureGroup") or {}).get("name") == "MIC"
                ab = mic and target_axis((a.get("targetSpecies") or {}).get("name")) == "antibacterial"
                vals = {k: value(a, k) for k in FIELDS}
                serum = bool(SERUM.search(vals["medium"]) or SERUM.search(vals["note"]))
                salt_any = bool(vals["saltType"] or vals["ionicStrength"])
                for name, on in (("all_rows", True), ("mic_rows", mic), ("mic_antibacterial_rows", ab)):
                    if not on:
                        continue
                    c = pops[name]
                    c["rows"] += 1
                    for k in FIELDS:
                        c[k] += bool(vals[k])
                    c["serum_mentioned"] += serum
                    c["salt_type_or_concentration"] += salt_any
    rates = {name: {"rows": c["rows"],
                    **{k: {"filled": c[k], "share": c[k] / c["rows"] if c["rows"] else None}
                       for k in list(FIELDS) + ["salt_type_or_concentration", "serum_mentioned"]}}
             for name, c in pops.items()}
    for name, r in rates.items():
        print(name, r["rows"], {k: f"{v['share']:.1%}" for k, v in r.items() if isinstance(v, dict)})
    with open(OUT / "condition_coverage.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({
            "snapshot": "DBAASP August 2026 release (site asset 4.1.2), pulled 2026-08-27",
            "v4_paper_condition_fields": ["growth medium", "inoculum", "pH", "salt concentration",
                                          "assay method"],
            "v4_paper_mentions_ionic_strength": False, "v4_paper_mentions_serum": False,
            "field_map": {"medium": "growth medium", "cfu": "inoculum", "ph": "pH",
                          "ionicStrength": "salt concentration", "saltType": "salt type"},
            "fill_rates": rates}), fh, indent=2, ensure_ascii=False)
    print("-> condition_coverage.json")


if __name__ == "__main__":
    main()
