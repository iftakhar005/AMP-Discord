"""Merge independent model label runs into one consensus ground truth.

Three runs - Argon run 1, Argon run 2, Kimi 3.1 Pro - each labelled the
166-record sheet with the pinned definitions stated in the prompt.

Merge rule, per row and axis:
  unanimous           all runs agree -> that label
  adjudicated_by_rule runs split     -> settled by the pinned rule, and FLAGGED

Flagged rows are excluded from that axis's parser score. The parser implements
the same pinned rule, so scoring it on rows the rule itself decided would score
the rule against itself and inflate agreement by construction.

This is model consensus, not human ground truth, and is labelled as such
everywhere it goes. Its reliability is bounded by the human audit drawn from
the unanimous rows (see audit_sample.py); until that audit is labelled, the
consensus is an unverified reference.

Run:  .venv\\Scripts\\python.exe -m src.validate.merge_model_labels
"""

from __future__ import annotations

import csv
import json
from collections import Counter

from ..conflict.dramp_terms import dramp_cytotoxic_state
from ..utils.config import REPO_ROOT, resolve_path
from ..utils.provenance import stamped

LOGS = resolve_path("logs")
OUT = resolve_path("tables")
SRC = REPO_ROOT / "data" / "external" / "model_labels"

RUNS = {
    "argon_1": "argon_run1.csv",
    "argon_2": "argon_run2.csv",
    "kimi_31pro": "kimi_31pro.csv",
}
AXES = ["antibacterial", "hemolytic", "cytotoxic"]
CONSENSUS = LOGS / "dramp_labels_model_consensus.csv"


def load_runs() -> dict[str, dict[str, dict]]:
    runs = {}
    for name, fname in RUNS.items():
        with open(SRC / fname, encoding="utf-8-sig") as fh:
            runs[name] = {r["dramp_id"]: r for r in csv.DictReader(fh)}
    ids = {frozenset(r) for r in runs.values()}
    if len(ids) != 1:
        raise SystemExit("runs cover different record sets; refusing to merge")
    return runs


def resolve_by_rule(axis: str, record: dict) -> str | None:
    """The pinned rule's answer for a split row, or None if no rule covers it."""
    if axis == "cytotoxic":
        return dramp_cytotoxic_state(record.get("activity_raw"),
                                     record.get("cytotoxicity_raw"))
    return None


def main() -> None:
    runs = load_runs()
    blank = json.loads((LOGS / "dramp_gold_blank.json").read_text(encoding="utf-8"))
    raw = {r["dramp_id"]: r for r in blank["records"]}
    ids = sorted(next(iter(runs.values())))

    merged, adjudicated, unresolved = [], [], []
    for rid in ids:
        row = {"dramp_id": rid}
        for axis in AXES:
            votes = {name: runs[name][rid][f"label_{axis}"].strip().lower()
                     for name in runs}
            values = set(votes.values())
            if len(values) == 1:
                row[f"label_{axis}"] = values.pop()
                row[f"adjudicated_{axis}"] = "0"
                continue
            ruled = resolve_by_rule(axis, raw.get(rid, {}))
            if ruled is None:
                unresolved.append((rid, axis, votes))
                row[f"label_{axis}"] = ""
            else:
                row[f"label_{axis}"] = ruled
                adjudicated.append({"dramp_id": rid, "axis": axis,
                                    "votes": votes, "ruled": ruled})
            row[f"adjudicated_{axis}"] = "1"
        merged.append(row)

    if unresolved:
        print("UNRESOLVED splits with no pinned rule to settle them:")
        for rid, axis, votes in unresolved:
            print(f"  {rid} {axis}: {votes}")
        raise SystemExit("pin a rule for these before merging")

    cols = ["dramp_id"] + [f"label_{a}" for a in AXES] + [f"adjudicated_{a}" for a in AXES]
    with open(CONSENSUS, "w", encoding="utf-8", newline="") as fh:
        fh.write("# MODEL CONSENSUS ground truth - NOT human labels.\n")
        fh.write("# Merged from: " + ", ".join(RUNS) + "\n")
        fh.write("# adjudicated_<axis>=1 marks a split settled by a pinned rule;\n")
        fh.write("# those rows are excluded from that axis's parser score.\n")
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(merged)

    print("=" * 74)
    print("MODEL CONSENSUS MERGE")
    print("=" * 74)
    print(f"  runs   : {', '.join(RUNS)}")
    print(f"  records: {len(merged)}")
    for axis in AXES:
        n_adj = sum(1 for a in adjudicated if a["axis"] == axis)
        dist = Counter(r[f"label_{axis}"] for r in merged)
        print(f"  {axis:<14} unanimous {len(merged) - n_adj:>3}/{len(merged)}"
              f"   adjudicated {n_adj}   labels {dict(dist)}")
    if adjudicated:
        print("\n  adjudicated by the pinned rule (excluded from scoring):")
        for a in adjudicated:
            print(f"    {a['dramp_id']} {a['axis']}: {a['votes']} -> {a['ruled']}")

    report = {
        "runs": list(RUNS),
        "records": len(merged),
        "adjudicated": adjudicated,
        "ground_truth_kind": "model_consensus",
        "human_audit": "pending",
    }
    with open(OUT / "model_consensus_merge.json", "w", encoding="utf-8") as fh:
        json.dump(stamped(report), fh, indent=2)
    print(f"\n  consensus -> {CONSENSUS.relative_to(REPO_ROOT)}")


if __name__ == "__main__":
    main()
