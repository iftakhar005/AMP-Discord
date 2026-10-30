"""Human audit of the model-consensus ground truth.

Three model runs agreed unanimously on 163 of 166 records. Unanimity between
models is not the same as correctness: models trained on overlapping data can
share a blind spot and agree on the same wrong answer. A human audit of a
sample of the unanimous records is what bounds that risk.

    draw   30 records from the unanimous rows, stratified so every axis's
           minority classes are represented; own seed; stamped with the config
           id. Writes a blank sheet in the same format as the main label sheet,
           with the same pinned definitions and with NO model or parser labels.

    score  once the sheet is filled: human vs consensus agreement per axis,
           with a Wilson lower bound on consensus accuracy, plus the cell that
           matters most - records where consensus and parser AGREE and the
           human disagrees. That cell is a shared blind spot, invisible to any
           comparison that does not include a human.

What n=30 can and cannot show: 30/30 agreement gives a 95% Wilson lower bound
of 0.886 on consensus accuracy, 29/30 gives 0.833. That rules out a large
shared blind spot, not a small one. The stratification over-represents the
minority classes, which is where a blind spot would do most damage to the
conflict analysis, so the check is deliberately weighted toward them.

One extra row is appended in its own block and is NOT part of the random
audit: DRAMP21596, the sixth antibacterial negative in DRAMP. An earlier
sequence-keyed sampler drew its sequence-twin DRAMP21035 in its place, so the
sample holds 5 of the 6 negatives rather than all of them as previously
claimed. Labelling it completes enumeration of that class.

    .venv\\Scripts\\python.exe -m src.validate.audit_sample draw
    .venv\\Scripts\\python.exe -m src.validate.audit_sample score
"""

from __future__ import annotations

import csv
import io
import json
import math
import random
import sys
from collections import Counter

import openpyxl

from ..utils.config import REPO_ROOT, load_config, resolve_path
from ..utils.provenance import stamp, stamped
from .export_label_sheet import COLUMNS, GUIDANCE

LOGS = resolve_path("logs")
OUT = resolve_path("tables")
RAW = resolve_path("raw")

SEED_AUDIT = 20261030
AUDIT_SIZE = 30
AXES = ["antibacterial", "hemolytic", "cytotoxic"]
CLASSES = ["positive", "negative", "unlabelled"]

# Minimum representation per minority class. A record counts toward every quota
# it satisfies; quotas are filled rarest-first, then the remainder is a simple
# random fill from the unanimous pool.
QUOTAS = [
    ("antibacterial", "negative", 3),
    ("hemolytic", "positive", 4),
    ("cytotoxic", "positive", 4),
    ("antibacterial", "unlabelled", 4),
    ("cytotoxic", "negative", 4),
    ("hemolytic", "negative", 4),
]
ENUMERATION_EXTRA = ["DRAMP21596"]

CONSENSUS = LOGS / "dramp_labels_model_consensus.csv"
MANIFEST = LOGS / "dramp_audit_manifest.json"
SHEET = LOGS / "dramp_audit_sheet.csv"


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    if n == 0:
        return (0.0, 1.0)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = (z / d) * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (max(0.0, c - h), min(1.0, c + h))


def read_csv_skip_comments(path) -> list[dict]:
    with open(path, encoding="utf-8-sig") as fh:
        body = "".join(l for l in fh if not l.startswith("#"))
    return list(csv.DictReader(io.StringIO(body)))


def load_consensus() -> dict[str, dict]:
    return {r["dramp_id"]: r for r in read_csv_skip_comments(CONSENSUS)}


def raw_record(rid: str) -> dict | None:
    """Raw text for a DRAMP id that is not in the sample file."""
    for f in ("general_amps.xlsx", "clinical_amps.xlsx"):
        wb = openpyxl.load_workbook(RAW / "dramp" / f, read_only=True)
        ws = wb[wb.sheetnames[0]]
        it = ws.iter_rows(values_only=True)
        h = list(next(it))
        ix = {c: h.index(c) for c in h if c}

        def col(row, name):
            return str(row[ix[name]]) if name in ix and row[ix[name]] else ""

        for row in it:
            if row[ix["DRAMP_ID"]] and str(row[ix["DRAMP_ID"]]).strip() == rid:
                wb.close()
                return {
                    "dramp_id": rid,
                    "sequence": col(row, "Sequence").strip(),
                    "activity_raw": col(row, "Activity"),
                    "hemolytic_raw": col(row, "Hemolytic_activity"),
                    "cytotoxicity_raw": col(row, "Cytotoxicity"),
                    "target_organism_raw": col(row, "Target_Organism"),
                }
        wb.close()
    return None


def draw() -> None:
    if SHEET.exists() and "--force" not in sys.argv:
        raise SystemExit(f"{SHEET.relative_to(REPO_ROOT)} exists; it may already "
                         "be labelled. Use --force to redraw deliberately.")

    consensus = load_consensus()
    blank = json.loads((LOGS / "dramp_gold_blank.json").read_text(encoding="utf-8"))
    raw = {r["dramp_id"]: r for r in blank["records"]}

    # Pool: rows unanimous on EVERY axis. Rule-adjudicated rows are excluded,
    # because the audit checks agreement, and they had none.
    pool = sorted(rid for rid, r in consensus.items()
                  if all(r.get(f"adjudicated_{a}") == "0" for a in AXES))

    rng = random.Random(SEED_AUDIT)
    chosen: dict[str, list[str]] = {}
    for axis, cls, want in QUOTAS:
        have = [rid for rid in chosen if consensus[rid][f"label_{axis}"] == cls]
        need = max(0, want - len(have))
        cand = [rid for rid in pool
                if rid not in chosen and consensus[rid][f"label_{axis}"] == cls]
        rng.shuffle(cand)
        for rid in cand[:need]:
            chosen[rid] = [f"quota:{axis}_{cls}"]
        for rid in chosen:
            tag = f"satisfies:{axis}_{cls}"
            if consensus[rid][f"label_{axis}"] == cls and tag not in chosen[rid]:
                chosen[rid].append(tag)

    rest = [rid for rid in pool if rid not in chosen]
    rng.shuffle(rest)
    for rid in rest[:max(0, AUDIT_SIZE - len(chosen))]:
        chosen[rid] = ["random_fill"]

    audit_ids = sorted(chosen)
    extras = []
    for rid in ENUMERATION_EXTRA:
        rec = raw.get(rid) or raw_record(rid)
        if rec:
            extras.append(rec)

    coverage = {a: dict(Counter(consensus[r][f"label_{a}"] for r in audit_ids))
                for a in AXES}
    manifest = {
        "purpose": "human audit of unanimous model-consensus labels",
        "seed": SEED_AUDIT,
        "pool": "records unanimous on all three axes",
        "pool_size": len(pool),
        "audit_size": len(audit_ids),
        "quotas": [{"axis": a, "class": c, "min": n} for a, c, n in QUOTAS],
        "selection": {rid: chosen[rid] for rid in audit_ids},
        "coverage_by_consensus_label": coverage,
        "enumeration_extra": {
            "ids": [r["dramp_id"] for r in extras],
            "reason": ("sixth antibacterial negative in DRAMP; the sequence-keyed "
                       "sampler drew its sequence-twin DRAMP21035 instead, so "
                       "the sample held 5 of 6. Not part of the random audit."),
        },
        "consensus_labels_withheld_from_sheet": True,
    }
    with open(MANIFEST, "w", encoding="utf-8") as fh:
        json.dump(stamped(manifest), fh, indent=2)

    prov = stamp()
    header = GUIDANCE + [
        "#",
        "# ---------------------------------------------------------------------",
        f"# HUMAN AUDIT SHEET  config {prov['config_id']}  seed {SEED_AUDIT}",
        f"# config sha256 {prov['config_sha256']}",
        "#",
        f"# Main block: {len(audit_ids)} records drawn at random from rows on which",
        "# three model labellers agreed unanimously, stratified so every axis's",
        "# minority classes appear. You are the check on whether those models",
        "# shared a blind spot. No model labels and no parser verdicts are shown.",
        "#",
        f"# Final block ({len(extras)} row): enumeration completion, NOT part of",
        "# the random audit. Label it the same way.",
        "# ---------------------------------------------------------------------",
    ]
    cols = COLUMNS + ["block"]
    with open(SHEET, "w", encoding="utf-8-sig", newline="") as fh:
        for line in header:
            fh.write(line + chr(10))
        w = csv.DictWriter(fh, fieldnames=cols, quoting=csv.QUOTE_ALL)
        w.writeheader()
        for i, rid in enumerate(audit_ids, start=1):
            r = raw[rid]
            w.writerow({**{c: "" for c in cols}, "idx": i, "dramp_id": rid,
                        "activity_raw": r["activity_raw"],
                        "hemolytic_raw": r["hemolytic_raw"],
                        "cytotoxicity_raw": r["cytotoxicity_raw"],
                        "target_organism_raw": r["target_organism_raw"],
                        "sequence": r["sequence"], "block": "audit"})
        for j, r in enumerate(extras, start=len(audit_ids) + 1):
            w.writerow({**{c: "" for c in cols}, "idx": j, "dramp_id": r["dramp_id"],
                        "activity_raw": r["activity_raw"],
                        "hemolytic_raw": r["hemolytic_raw"],
                        "cytotoxicity_raw": r["cytotoxicity_raw"],
                        "target_organism_raw": r["target_organism_raw"],
                        "sequence": r["sequence"], "block": "enumeration_extra"})

    print(f"pool (unanimous on all axes): {len(pool)}")
    print(f"audit drawn: {len(audit_ids)}  + {len(extras)} enumeration row")
    print("coverage by consensus label (shown here only, withheld from the sheet):")
    for a in AXES:
        print(f"  {a:<14} {coverage[a]}")
    tags = Counter(t.split(":")[0] for v in chosen.values() for t in v[:1])
    print(f"selection: {dict(tags)}")
    print(f"sheet    -> {SHEET.relative_to(REPO_ROOT)}")
    print(f"manifest -> {MANIFEST.relative_to(REPO_ROOT)}")


def score() -> None:
    if not SHEET.exists():
        raise SystemExit("no audit sheet; run `draw` first")
    rows = read_csv_skip_comments(SHEET)
    filled = [r for r in rows if all((r.get(f"label_{a}") or "").strip() for a in AXES)]
    if len(filled) < len(rows):
        raise SystemExit(f"{len(rows) - len(filled)} of {len(rows)} rows incomplete; "
                         "a partial audit biases the bound")

    from ..conflict.dramp_terms import record_states
    consensus = load_consensus()
    audit = [r for r in rows if r.get("block") == "audit"]
    extra = [r for r in rows if r.get("block") != "audit"]

    print("=" * 74)
    print("HUMAN AUDIT — reliability bound on the model-consensus ground truth")
    print("=" * 74)
    result = {}
    for a in AXES:
        n = len(audit)
        k = sum(1 for r in audit
                if r[f"label_{a}"].strip().lower() == consensus[r["dramp_id"]][f"label_{a}"])
        lo, hi = wilson(k, n)
        blind = []
        for r in audit:
            h = r[f"label_{a}"].strip().lower()
            c = consensus[r["dramp_id"]][f"label_{a}"]
            p = record_states(r["activity_raw"], r["hemolytic_raw"],
                              r["cytotoxicity_raw"])[a]
            if c == p and h != c:
                blind.append({"dramp_id": r["dramp_id"], "human": h,
                              "consensus": c, "parser": p})
        print(f"\n  {a}")
        print(f"    human agrees with consensus : {k}/{n}   "
              f"95% Wilson [{lo:.3f}, {hi:.3f}]")
        print(f"    SHARED BLIND SPOT (consensus = parser != human): {len(blind)}")
        for b in blind:
            print(f"      {b}")
        result[a] = {"agree": k, "n": n, "wilson95": [lo, hi],
                     "consensus_accuracy_lower_bound": lo,
                     "shared_blind_spot": blind}

    for r in extra:
        print(f"\n  enumeration row {r['dramp_id']}: "
              + ", ".join(f"{a}={r[f'label_{a}']}" for a in AXES))

    print("\n  Reading the bound: parser precision measured against consensus is")
    print("  only as good as the consensus. If consensus accuracy is at least L,")
    print("  the parser's true precision is at least (measured precision) - (1 - L)")
    print("  in the worst case, where every consensus error is a shared blind spot.")

    with open(OUT / "audit_reliability_bound.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({"results": result,
                           "enumeration_extra": [
                               {"dramp_id": r["dramp_id"],
                                **{a: r[f"label_{a}"] for a in AXES}} for r in extra]}),
                  fh, indent=2)
    print("\n  report -> outputs/tables/audit_reliability_bound.json")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "draw"
    {"draw": draw, "score": score}[mode]()
