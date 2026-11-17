"""Is our DBAASP pull a V4 snapshot? Checked by counts and schema, not by date.

Section 0 quotes DBAASP V4's curation policy (Pirtskhalava et al. 2026,
gkag1050). That only applies if our pull (live site, 2026-08-27) is V4 data. Two
August dates are not evidence. This compares what our pull contains with what
the paper reports for "the August 2026 release snapshot used in this
manuscript", and with the features Table 1 lists as new in V4.

Each paper figure is compared under its own qualifier: "> N" needs ours >= N;
"~ N" needs ours within 5% of N; an exact figure needs equality. A figure whose
definition our fields cannot reproduce is reported as not comparable, never as
a match.

    .venv\\Scripts\\python.exe -m src.validate.dbaasp_version_check
"""

from __future__ import annotations

import json
from collections import Counter

from ..utils.config import resolve_path
from ..utils.provenance import stamped

OUT = resolve_path("tables")
RAW = resolve_path("raw")


def name(v):
    return v.get("name") if isinstance(v, dict) else v


def main() -> None:
    c = Counter()
    with open(RAW / "dbaasp" / "peptides_detail.jsonl", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                r = json.loads(line)
            except json.JSONDecodeError:
                continue
            c["entries"] += 1
            st = name(r.get("synthesisType"))
            c[f"synthesis|{st}"] += 1
            for k in ("smiles", "synergies", "antibiofilmActivities", "structureModel", "pubChem",
                      "unusualAminoAcids", "intrachainBonds"):
                if r.get(k) not in (None, "", [], {}):
                    c[f"has|{k}"] += 1
            c["synergy_measurements"] += len(r.get("synergies") or [])
            c["activity_rows"] += len(r.get("targetActivities") or [])
            c["hemolytic_cytotoxic_rows"] += len(r.get("hemoliticCytotoxicActivities") or [])

    natural = c["synthesis|Ribosomal"] + c["synthesis|Nonribosomal"]

    def cmp(label, ours, qual, paper, note=""):
        if qual == ">":
            ok = ours >= paper
        elif qual == "~":
            ok = abs(ours - paper) <= 0.05 * paper
        elif qual == "=":
            ok = ours == paper
        else:
            ok = None
        return {"figure": label, "paper": f"{qual} {paper:,}" if qual != "n/a" else paper,
                "ours": ours, "match": ok, "note": note}

    rows = [
        cmp("entries", c["entries"], ">", 25000),
        cmp("natural entries (ribosomal + nonribosomal)", natural, "~", 4100),
        cmp("synthetic entries", c["synthesis|Synthetic"], "~", 21000),
        cmp("entries with synergy (combination-activity) records", c["has|synergies"], ">", 800),
        cmp("pairwise synergy measurements", c["synergy_measurements"], ">", 5000),
        cmp("entries with molecular-dynamics trajectories", c["has|structureModel"], ">", 9200,
            "ours counts entries carrying a structureModel block; equivalence to the paper's "
            "trajectory count is assumed, not documented"),
        cmp("entries classified as chemically modified", None, "n/a", "8,287",
            "classification rule not reproducible from our fields: not comparable"),
        cmp("entries with nonproteinogenic residues", c["has|unusualAminoAcids"], "n/a", "5,690",
            "ours = entries with any unusualAminoAcids record; the paper's definition is not "
            "stated precisely enough to compare"),
    ]
    schema = {f: c[f"has|{k}"] for f, k in (
        ("SMILES (v3: not systematically available)", "smiles"),
        ("dedicated synergy records (v3: no dedicated field)", "synergies"),
        ("dedicated antibiofilm records (v3: no dedicated field)", "antibiofilmActivities"),
        ("PubChem CID links (v3: no CID linkage)", "pubChem"))}
    comparable = [r for r in rows if r["match"] is not None]
    verdict = {
        "comparable_figures": len(comparable),
        "matching": sum(r["match"] for r in comparable),
        "not_matching": [r["figure"] for r in comparable if not r["match"]],
        "v4_only_features_present": all(v > 0 for v in schema.values()),
    }
    print(json.dumps({"rows": rows, "schema": schema, "verdict": verdict}, indent=1, default=str))
    with open(OUT / "dbaasp_version_check.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({
            "snapshot": "live site, asset version 4.1.2, pulled 2026-08-27, 25,069 records",
            "paper": "Pirtskhalava et al. 2026, Nucleic Acids Res gkag1050: 'the August 2026 "
                     "release snapshot used in this manuscript'; Table 1 v3 vs v4",
            "comparisons": rows, "v4_only_features_in_our_records": schema,
            "counts": dict(c), "verdict": verdict}), fh, indent=2, ensure_ascii=False, default=str)
    print("-> dbaasp_version_check.json")


if __name__ == "__main__":
    main()
