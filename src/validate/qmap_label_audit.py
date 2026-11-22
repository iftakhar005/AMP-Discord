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
from ..utils.provenance import require_fixed_map, stamped
from .silent_resolution import parse_conc

OUT = resolve_path("tables")
RAW = resolve_path("raw")
# Average residue masses (Da), for converting ug/ml bounds to uM the way QMAP
# converted its MICs ("all MIC values were converted to micromolar").
RESIDUE = {"A": 71.0788, "R": 156.1875, "N": 114.1038, "D": 115.0886, "C": 103.1388,
           "E": 129.1155, "Q": 128.1307, "G": 57.0519, "H": 137.1411, "I": 113.1594,
           "L": 113.1594, "K": 128.1741, "M": 131.1926, "F": 147.1766, "P": 97.1167,
           "S": 87.0782, "T": 101.1051, "W": 186.2132, "Y": 163.1760, "V": 99.1326}


def mw(seq: str):
    s = seq.upper()
    if not s or any(ch not in RESIDUE for ch in s):
        return None
    return sum(RESIDUE[ch] for ch in s) + 18.015


def to_um(x: float, unit: str | None, seq: str):
    u = (unit or "").replace("μ", "µ")
    if u == "µM":
        return x
    if u == "nM":
        return x / 1000
    if u == "mM":
        return x * 1000
    if u == "µg/ml":
        m = mw(seq)
        return x * 1000 / m if m else None
    return None


def load_qmap():
    """-> (dbaasp.json entries, {peptide id: set of test splits it is in})."""
    qdir = RAW / "qmap"
    q = json.loads((qdir / "dbaasp.json").read_text(encoding="utf-8"))
    splits = {}
    for i in range(5):
        for e in json.loads((qdir / f"benchmark_split_{i}.json").read_text(encoding="utf-8")):
            splits.setdefault(e["id"], set()).add(i)
    return q, splits


def load_snapshot() -> dict:
    """-> {DBAASP id: (sequence, {canonical species: [(kind, values, unit), ...]})}, MIC rows only."""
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
                    rows[o.canonical].append((kind, vals, (a.get("unit") or {}).get("name")))
            ours[rec.get("id")] = (str(rec.get("sequence") or "").strip(), rows)
    return ours


def classify(mine, sequence: str, species: str) -> str:
    """Class of one released label against our snapshot rows (module docstring)."""
    if mine is None:
        return "peptide_not_in_our_snapshot"
    if mine[0] != sequence:
        return "sequence_differs"
    rows = mine[1].get(species.lower().strip(), [])
    kinds = {r[0] for r in rows}
    if not rows:
        return "no_mic_row"
    if kinds == {"bound_gt"}:
        return "pure_bound"
    if "bound_gt" in kinds and any(min(r[1]) <= max(x[1][0] for x in rows if x[0] == "bound_gt")
                                   for r in rows if r[0] in ("value", "range", "bound_lt")):
        return "coexisting"
    if "bound_gt" in kinds:
        return "bound_and_higher_values"
    return "values_only"


def main() -> None:
    require_fixed_map(__name__)
    q, splits = load_qmap()
    ours = load_snapshot()

    c, ex = Counter(), defaultdict(list)
    for e in q:
        mine = ours.get(e["id"])
        for sp, lab in (e.get("targets") or {}).items():
            c["labels"] += 1
            in_test = e["id"] in splits
            k = classify(mine, e["sequence"], sp)
            c[k] += 1
            if in_test:
                c[f"test_split|{k}"] += 1
                c["test_split|labels"] += 1
                for i in splits[e["id"]]:
                    c[f"split_{i}|labels"] += 1
                    c[f"split_{i}|{k}"] += 1
            if k == "pure_bound":
                # How the released label encodes the bound: QMAP's mean against
                # our bounds converted to uM.
                xs = [to_um(r[1][0], r[2], e["sequence"]) for r in mine[1][sp.lower().strip()]]
                xs = [x for x in xs if x]
                m_ = lab[2] if isinstance(lab, list) and len(lab) >= 3 else None
                if not xs or m_ is None:
                    enc = "not_convertible"
                else:
                    cands = xs + [sum(xs) / len(xs)]
                    best = min(abs(m_ / x - 1) for x in cands)
                    ratio = min((m_ / x for x in cands), key=lambda r: abs(r - 1))
                    enc = ("label_equals_a_bound_within_5pct" if best <= 0.05 else
                           "label_within_2fold_of_a_bound" if 0.5 <= ratio <= 2 else
                           "label_more_than_2fold_from_every_bound")
                c[f"pure_bound_encoding|{enc}"] += 1
                if in_test:
                    c[f"test_split|pure_bound_encoding|{enc}"] += 1
            if k == "pure_bound" and len(ex[k]) < 12:
                ex[k].append({"id": e["id"], "species": sp, "qmap_label": lab,
                              "our_rows": [f">{r[1][0]} {r[2] or ''}" for r in mine[1][sp.lower().strip()]][:4]})
    joined = c["labels"] - c["peptide_not_in_our_snapshot"] - c["sequence_differs"]
    test_joined = c["test_split|labels"] - c["test_split|peptide_not_in_our_snapshot"] - c["test_split|sequence_differs"]
    drift = c["sequence_differs"] + c["no_mic_row"] + c["peptide_not_in_our_snapshot"]
    summary = {
               "complete_label_set": c["labels"],
               "joined_share_of_complete_label_set": joined / c["labels"],
               "test_split_labels": c["test_split|labels"], "test_split_joined": test_joined,
               "test_split_pure_bound_share_of_joined": c["test_split|pure_bound"] / test_joined if test_joined else None,
               "drift_indicators": {"sequence_differs": c["sequence_differs"], "no_mic_row": c["no_mic_row"],
                                    "peptide_not_in_our_snapshot": c["peptide_not_in_our_snapshot"],
                                    "share_of_complete_label_set": drift / c["labels"]},"source": "huggingface.co/datasets/anthol42/qmap_benchmark_2025 (data/raw/qmap/manifest.json)",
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
