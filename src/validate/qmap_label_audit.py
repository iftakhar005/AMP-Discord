"""Audit QMAP's released labels against DBAASP's own records.

QMAP (Lavertu et al., Sci Rep 2026) releases its benchmark on HuggingFace
(anthol42/qmap_benchmark_2025, the link in its data-availability statement).
dbaasp.json holds one entry per DBAASP peptide, with a consensus MIC label per
target species as [min, max, mean] of the values QMAP pooled. No label is 0 or
infinity, so every bound QMAP kept entered as a finite number.

Each released label is joined to our DBAASP snapshot (V4, August 2026) by
DBAASP numeric id, with the sequence checked, and the species matched on
canonical name. Our MIC rows for that peptide x species are classified:

  pure_bound     every row is ">X": no inhibition up to the tested range, yet the
                 benchmark carries a finite potency label
  coexisting     a value and a ">X" bound at or above it
  values_only    no bound
  no_mic_row     no MIC row for that species in our snapshot (snapshot drift:
                 QMAP used an earlier DBAASP pull)

This converts the "bounds as measurements" harm from an inference about a rule
into a count of released labels. No model is trained.

    .venv\\Scripts\\python.exe -m src.validate.qmap_label_audit
"""

from __future__ import annotations

import json
from collections import Counter, defaultdict

from ..conflict.organism import normalise
from ..utils.config import resolve_path
from ..utils.provenance import stamped
from .silent_resolution import parse_conc

OUT = resolve_path("tables")
RAW = resolve_path("raw")


def main() -> None:
    qdir = RAW / "qmap"
    q = json.loads((qdir / "dbaasp.json").read_text(encoding="utf-8"))
    splits = {}
    for i in range(5):
        for e in json.loads((qdir / f"benchmark_split_{i}.json").read_text(encoding="utf-8")):
            splits.setdefault(e["id"], set()).add(i)

    ours = {}
    with open(RAW / "dbaasp" / "peptides_detail.jsonl", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue
            rows = defaultdict(list)
            for a in rec.get("targetActivities") or []:
                if (a.get("activityMeasureGroup") or {}).get("name") != "MIC":
                    continue
                o = normalise((a.get("targetSpecies") or {}).get("name"))
                if o.rank != "species":
                    continue
                kind, vals = parse_conc(a.get("concentration"))
                if kind:
                    rows[o.canonical].append((kind, vals))
            ours[rec.get("id")] = (str(rec.get("sequence") or "").strip(), rows)

    c, ex = Counter(), defaultdict(list)
    for e in q:
        mine = ours.get(e["id"])
        for sp, lab in (e.get("targets") or {}).items():
            c["labels"] += 1
            in_test = e["id"] in splits
            if mine is None:
                k = "peptide_not_in_our_snapshot"
            elif mine[0] != e["sequence"]:
                k = "sequence_differs"
            else:
                rows = mine[1].get(sp.lower().strip(), [])
                kinds = {kk for kk, _ in rows}
                if not rows:
                    k = "no_mic_row"
                elif kinds == {"bound_gt"}:
                    k = "pure_bound"
                elif "bound_gt" in kinds and any(min(v) <= max(x[1][0] for x in rows if x[0] == "bound_gt")
                                                 for kk, v in rows if kk in ("value", "range", "bound_lt")):
                    k = "coexisting"
                elif "bound_gt" in kinds:
                    k = "bound_and_higher_values"
                else:
                    k = "values_only"
            c[k] += 1
            if in_test:
                c[f"test_split|{k}"] += 1
            if k == "pure_bound" and len(ex[k]) < 12:
                ex[k].append({"id": e["id"], "species": sp, "qmap_label": lab,
                              "our_rows": [f">{v[0]}" for _, v in mine[1][sp.lower().strip()]][:4]})
    joined = c["labels"] - c["peptide_not_in_our_snapshot"] - c["sequence_differs"]
    summary = {"source": "huggingface.co/datasets/anthol42/qmap_benchmark_2025 (data/raw/qmap/manifest.json)",
               "join_key": "(DBAASP numeric id, sequence check, canonical species)",
               "counts": dict(c), "labels_joined": joined,
               "pure_bound_share_of_joined": c["pure_bound"] / joined if joined else None,
               "examples": dict(ex)}
    print(json.dumps(summary, indent=1, ensure_ascii=False))
    with open(OUT / "qmap_label_audit.json", "w", encoding="utf-8") as fh:
        json.dump(stamped(summary), fh, indent=2, ensure_ascii=False)
    print("-> qmap_label_audit.json")


if __name__ == "__main__":
    main()
