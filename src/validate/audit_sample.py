"""Human audit of the model-consensus ground truth.

Three model runs agreed unanimously on 163 of 166 records. Unanimity between
models is not the same as correctness: models trained on overlapping data can
share a blind spot and agree on the same wrong answer. A human audit of a
sample of the unanimous records is what bounds that risk.

    draw   30 records from the unanimous rows, stratified so every axis's
           minority classes are represented; own seed; stamped with the config
           id. Writes a blank sheet in the same format as the main label sheet,
           with the same pinned definitions and with NO model or parser labels.

    score  on the returned sheet (logs/dramp_audit_human.csv): human vs
           consensus per axis, never pooled, with a Wilson lower bound on
           consensus accuracy where the axis is a validity figure, plus the cell that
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
HUMAN = LOGS / "dramp_audit_human.csv"   # the returned, labelled sheet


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


# Rulings made on audit disagreements. Recorded here because ref-2 is frozen;
# they are pinned in config at ref-3.
#
# 2026-10-30  A negated parent term ("Non-antimicrobial") is an antibacterial
#   NEGATIVE. Entailment direction under negation: a positive parent-term claim
#   does not entail the narrower positive (an antimicrobial may be antifungal
#   alone), but a negative parent-term claim does entail the narrower negative
#   (denying a superset denies its subsets). The asymmetry with the strict
#   reading of bare "Antimicrobial" is logical, not pragmatic. Bounded MICs on
#   the record above the negative floor corroborate it; they are not the basis.
RULED_NEGATED_PARENT_IS_NEGATIVE = True
RULING_NEGATED_PARENT = {
    "ruling": "negated parent term (Non-antimicrobial) is an antibacterial negative",
    "date": "2026-10-30",
    "justification": ("entailment direction under negation: a positive parent-term "
                      "claim does not entail the narrower positive (an "
                      "antimicrobial may be antifungal alone); a negative "
                      "parent-term claim does entail the narrower negative "
                      "(denying a superset denies its subsets). The asymmetry "
                      "is logical, not pragmatic."),
    "corroboration": "bounded MICs on the record above the 4 µM / 4 µg/ml floor",
    "returned_label_overwritten": False,
}


def classify_miss(axis: str, row: dict) -> str:
    """Why the human and the consensus differ on one record.

    `definitional` - the human drew the line elsewhere on a rule the paper
    already reports both ways (the bare-"Antimicrobial" broad/strict split).
    Not an error by anyone; filed with that split.
    `resolved_by_ruling` - a disagreement settled by a recorded ruling in
    favour of the consensus (see RULED_* above). Not a blind spot.
    `genuine` - everything else. A real disagreement about what the record says.
    """
    from ..conflict.dramp_terms import NEG_PREFIXES, bare_antimicrobial_only
    if axis == "antibacterial" and bare_antimicrobial_only(row["activity_raw"]):
        return "definitional"
    terms = [t.strip().lower() for t in (row["activity_raw"] or "").replace(";", ",").split(",")]
    if (axis == "antibacterial" and RULED_NEGATED_PARENT_IS_NEGATIVE
            and any(t.startswith(p) for t in terms for p in NEG_PREFIXES)):
        return "resolved_by_ruling"
    return "genuine"


def strict_dissent(row: dict) -> bool:
    """Did the auditor take the strict reading on this bare-term record?

    Dissent from the configured broad reading may be recorded in the label
    (unlabelled) or in the note with the label left as the rule gives it.
    Either way the judgment is the strict reading.
    """
    label = row["label_antibacterial"].strip().lower()
    return label == "unlabelled" or (label == "positive" and bool((row.get("note") or "").strip()))


def load_pending() -> dict[str, set[str]]:
    path = LOGS / "adjudication_pending.json"
    out: dict[str, set[str]] = {a: set() for a in AXES}
    if path.exists():
        for e in json.loads(path.read_text(encoding="utf-8"))["records"]:
            if e.get("status") == "pending":
                out[e["axis"]].add(e["dramp_id"])
    return out


def score() -> None:
    """Score the human audit PER AXIS. Never pooled.

    The three axes are labelled on the same 30 records by the same person, so
    they are correlated within record. 30/30 + 30/30 is not 60 independent
    trials and must not be reported as 60/60.

    An axis is a validity figure only if the human scored it under the same
    definition the consensus applied. Where the human applied a different
    definition on any audited record, the agreement count mixes two questions
    and is reported as counts only, with no bound.
    """
    sheet = HUMAN if HUMAN.exists() else SHEET
    rows = read_csv_skip_comments(sheet)
    filled = [r for r in rows if all((r.get(f"label_{a}") or "").strip() for a in AXES)]
    if len(filled) < len(rows):
        raise SystemExit(f"{len(rows) - len(filled)} of {len(rows)} rows incomplete; "
                         "a partial audit biases the bound")

    from ..conflict.dramp_terms import bare_antimicrobial_only, record_states
    consensus = load_consensus()
    pending = load_pending()
    audit = [r for r in rows if r.get("block") == "audit"]
    extra = [r for r in rows if r.get("block") != "audit"]

    print("=" * 74)
    print("HUMAN AUDIT - reliability bound on the model-consensus ground truth")
    print(f"sheet: {sheet.relative_to(REPO_ROOT)}")
    print("=" * 74)
    print("  Per axis only. The axes share records and a labeller, so they are")
    print("  correlated within record and are never pooled.")

    result = {}
    for a in AXES:
        n = len(audit)
        misses, blind, parser_wrong_human_agrees, on_track = [], [], [], []
        k = 0
        for r in audit:
            h = r[f"label_{a}"].strip().lower()
            c = consensus[r["dramp_id"]][f"label_{a}"]
            p = record_states(r["activity_raw"], r["hemolytic_raw"],
                              r["cytotoxicity_raw"])[a]
            if h == c:
                k += 1
                if p != c:
                    x = {"dramp_id": r["dramp_id"], "consensus_and_human": c, "parser": p}
                    # A source-disputed cell cannot confirm anything yet.
                    (on_track if r["dramp_id"] in pending[a]
                     else parser_wrong_human_agrees).append(x)
                continue
            m = {"dramp_id": r["dramp_id"], "human_as_returned": h,
                 "consensus": c, "parser": p,
                 "kind": classify_miss(a, r), "activity_raw": r["activity_raw"],
                 "note_as_returned": r.get("note", "")}
            if m["kind"] == "resolved_by_ruling":
                m["adjudication"] = RULING_NEGATED_PARENT
            misses.append(m)
            # A definitional miss is a different line, not a misreading, so it
            # is not a blind spot even when consensus and parser agree.
            if c == p and m["kind"] == "genuine":
                blind.append(m)

        definitional = [m for m in misses if m["kind"] == "definitional"]
        ruled = [m for m in misses if m["kind"] == "resolved_by_ruling"]
        genuine = [m for m in misses if m["kind"] == "genuine"]
        is_validity = not definitional
        lo, hi = wilson(k, n)

        print(f"\n  {a}")
        if is_validity:
            print(f"    human agrees with consensus : {k}/{n}   "
                  f"95% Wilson [{lo:.3f}, {hi:.3f}]   <- validity figure")
        else:
            print(f"    human agrees with consensus : {k}/{n}   NOT a validity figure")
            print(f"    {len(definitional)} of {len(misses)} misses are definitional: the")
            print("    human applied a different reading of a rule the paper reports")
            print("    both ways. This axis is UNBOUNDED by this audit.")
        print(f"    misses: {len(definitional)} definitional, {len(ruled)} resolved by "
              f"ruling, {len(genuine)} genuine")
        for m in misses:
            print(f"      [{m['kind']:<12}] {m['dramp_id']}  human={m['human_as_returned']:<10} "
                  f"consensus={m['consensus']:<10} parser={m['parser']:<10} "
                  f"{m['activity_raw'][:40]!r}")
        print(f"    SHARED BLIND SPOT (consensus = parser != human, genuine): {len(blind)}")
        if parser_wrong_human_agrees:
            print("    parser != consensus = human (human confirms a parser error):")
            for x in parser_wrong_human_agrees:
                print(f"      {x}")
        if on_track:
            print("    parser != consensus = human, cell on the adjudication track (not")
            print("    counted as confirmed):")
            for x in on_track:
                print(f"      {x}")

        bare = [r for r in audit if a == "antibacterial"
                and bare_antimicrobial_only(r["activity_raw"])]
        reading = None
        if bare:
            strict = sum(1 for r in bare if strict_dissent(r))
            reading = {"records": len(bare), "auditor_strict": strict,
                       "as_returned": [
                           {"dramp_id": r["dramp_id"],
                            "label": r[f"label_{a}"].strip().lower(),
                            "note": r.get("note", "")} for r in bare],
                       "unanimous": strict in (0, len(bare)),
                       "dissent_recorded_in": "label or note"}
            print(f"    bare-term records in the audit: {len(bare)}; auditor reading "
                  f"strict on {strict} of {len(bare)}"
                  + (" (unanimous)" if reading["unanimous"] else ""))

        result[a] = {
            "agree": k, "n": n,
            "validity_figure": is_validity,
            "wilson95": [lo, hi] if is_validity else None,
            "consensus_accuracy_lower_bound": lo if is_validity else None,
            "status": ("bounded" if is_validity else
                       "unbounded by this audit: human applied a different "
                       "definition on part of the sample"),
            "misses_definitional": definitional,
            "misses_resolved_by_ruling": ruled,
            "misses_genuine": genuine,
            "shared_blind_spot": blind,
            "parser_error_confirmed_by_human": parser_wrong_human_agrees,
            "parser_disagrees_on_adjudication_track": on_track,
            "bare_term_reading": reading,
        }

    enum = []
    for r in extra:
        p = record_states(r["activity_raw"], r["hemolytic_raw"], r["cytotoxicity_raw"])
        e = {"dramp_id": r["dramp_id"],
             "human_as_returned": {a: r[f"label_{a}"].strip().lower() for a in AXES},
             "note_as_returned": r.get("note", ""),
             "parser": p,
             "activity_raw": r["activity_raw"]}
        enum.append(e)
        print(f"\n  enumeration row {e['dramp_id']} (not in the random audit):")
        for a in AXES:
            flag = "" if e["human_as_returned"][a] == p[a] else "   <- human != parser"
            print(f"    {a:<14} human={e['human_as_returned'][a]:<10} parser={p[a]}{flag}")
        if classify_miss("antibacterial", r) == "resolved_by_ruling" and \
                e["human_as_returned"]["antibacterial"] != p["antibacterial"]:
            e["adjudication"] = {"antibacterial": RULING_NEGATED_PARENT}

    print("\n  Reading the bound: parser precision measured against consensus is")
    print("  only as good as the consensus. If consensus accuracy is at least L,")
    print("  the parser's true precision is at least (measured precision) - (1 - L)")
    print("  in the worst case, where every consensus error is a shared blind spot.")

    with open(OUT / "audit_reliability_bound.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({
            "sheet": str(sheet.relative_to(REPO_ROOT)),
            "sheet_sha256": __import__("hashlib").sha256(sheet.read_bytes()).hexdigest(),
            "human_labels": ("preserved exactly as returned; rulings and "
                             "adjudication are recorded alongside, never in place"),
            "pooling": ("none - axes share records and labeller, so they are "
                        "correlated within record; never report a pooled figure"),
            "results": result,
            "enumeration_extra": enum}), fh, indent=2, ensure_ascii=False)
    print("\n  report -> outputs/tables/audit_reliability_bound.json")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "draw"
    {"draw": draw, "score": score}[mode]()
