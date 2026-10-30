"""Check 1b — score the DRAMP regex parser against HUMAN labels.

Ground truth is `logs/dramp_label_sheet.csv`, filled in by a human. The agent's
own labels in `agent_labels.py` are NOT ground truth and take no part in
scoring: a parser scored against labels produced by whoever wrote the parser
measures self-consistency, not correctness.

Two things are reported, and they answer different questions:

  1. PARSER vs HUMAN — precision, recall, F1 per class on each axis, plus every
     disagreement in full. This is the number that qualifies DRAMP-derived
     results.

  2. THREE-WAY AGREEMENT (human / agent / parser) — reported separately. Where
     human and agent disagree, the labelling rule itself is ambiguous, and a
     parser "error" there means something different from an error on records
     both independent labellers agreed on. Keeping them apart stops a
     rule-ambiguity problem being reported as a parser-accuracy problem.

Everything is keyed by DRAMP_ID rather than row index, because the sample can be
extended (it was, to add the cytotoxic strata) and that shifts every index.

Run:  .venv\\Scripts\\python.exe -m src.validate.score_dramp
"""

from __future__ import annotations

import csv
import pathlib
import io
import json
import sys
from collections import Counter

import openpyxl

from ..conflict.dramp_terms import rule_divergent_reason
from ..utils.provenance import stamped
from ..utils.config import REPO_ROOT, load_config, resolve_path

RAW = resolve_path("raw")
LOGS = resolve_path("logs")
OUT = resolve_path("tables")

CLASSES = ["positive", "negative", "unlabelled"]
AXES = ["antibacterial", "hemolytic", "cytotoxic"]
SHEET = "dramp_label_sheet.csv"
# What the ground truth is. Printed in every heading so a model-consensus
# score can never be read, or pasted into a draft, as a human-validated one.
TRUTH_KIND = "human"


ADJUDICATED: dict[str, set[str]] = {ax: set() for ax in AXES}
# Rows whose label is disputed on SOURCE grounds (e.g. a corrupted DRAMP cell),
# kept in logs/adjudication_pending.json. Excluded from parser-error scoring on
# that axis until settled: neither side of the comparison is trustworthy yet.
PENDING: dict[str, dict[str, str]] = {ax: {} for ax in AXES}


def load_pending() -> None:
    path = LOGS / "adjudication_pending.json"
    if not path.exists():
        return
    for e in json.loads(path.read_text(encoding="utf-8"))["records"]:
        if e.get("status") == "pending":
            PENDING[e["axis"]][e["dramp_id"]] = e["reason"]


def read_human_labels(path=None) -> dict[str, dict[str, str]]:
    """Read a filled label sheet. Refuses to guess at missing or bad values.

    Rows may carry `adjudicated_<axis>` = 1, meaning that axis's label was
    settled by a pinned rule rather than by agreement between labellers. Those
    are excluded from that axis's score: the parser implements the same rule,
    so counting them would score the rule against itself.
    """
    load_pending()
    path = path or (LOGS / SHEET)
    if not path.exists():
        sys.exit(f"missing {path.relative_to(REPO_ROOT)} — run "
                 "`python -m src.validate.export_label_sheet` and fill it in first")

    with open(path, encoding="utf-8-sig") as fh:
        body = "".join(line for line in fh if not line.startswith("#"))
    rows = list(csv.DictReader(io.StringIO(body)))

    labels: dict[str, dict[str, str]] = {}
    blank, bad = [], []
    for row in rows:
        rid = (row.get("dramp_id") or "").strip()
        vals = {ax: (row.get(f"label_{ax}") or "").strip().lower() for ax in AXES}
        for ax in AXES:
            if (row.get(f"adjudicated_{ax}") or "").strip() == "1":
                ADJUDICATED[ax].add(rid)
        if any(not v for v in vals.values()):
            blank.append(rid)
            continue
        if any(v not in CLASSES for v in vals.values()):
            bad.append((rid, vals))
            continue
        labels[rid] = vals

    if bad:
        print("ERROR — values outside {positive, negative, unlabelled}:")
        for rid, vals in bad[:15]:
            print(f"  {rid}: {vals}")
        sys.exit(1)
    if blank:
        print(f"ERROR — {len(blank)} of {len(rows)} rows are incomplete: "
              f"{blank[:15]}{' ...' if len(blank) > 15 else ''}")
        sys.exit("fill every row before scoring; partial sheets bias the result")
    return labels


def parser_verdicts() -> dict[str, dict]:
    """Parser verdict for every sampled record, from that record's OWN text.

    Previously this ran the sequence-keyed probe loader and mapped sequences
    back to ids. DRAMP has 320 sequences carried by more than one record, so
    records sharing a sequence were scored against another record's verdict:
    17 axis-verdicts in the 166-record sample were wrong and 4 records had none.
    The labeller judged the record's own text, so the parser must too.
    """
    from ..conflict.dramp_terms import record_states

    blank = json.loads((LOGS / "dramp_gold_blank.json").read_text(encoding="utf-8"))
    out = {}
    for r in blank["records"]:
        v = record_states(r.get("activity_raw"), r.get("hemolytic_raw"),
                          r.get("cytotoxicity_raw"))
        if PARSER != "ref2":
            v = {**v, **candidate_states(r)}
        out[r["dramp_id"]] = v
    return out


# Which parser is scored. `ref2` is the frozen parser and the default.
#   error_bar      ref-2 with ONLY the "mean ± error" fix: answers whether the
#                  reported ref-2 scores were affected by the error-bar bug
#   ref3_candidate all token fixes in src/conflict/bounds.py. NOT a held-out
#                  figure: "not active up to" in hemolysis was found on this
#                  very sample (DRAMP33723/33727)
PARSER = "ref2"


def candidate_states(r: dict) -> dict:
    from ..conflict import bounds, dramp_terms
    h, c, a = r.get("hemolytic_raw"), r.get("cytotoxicity_raw"), r.get("activity_raw")
    if PARSER == "error_bar":
        def strip(x):
            return None if x is None else bounds.strip_error_bars(str(x))
        return {"hemolytic": dramp_terms.dramp_hemolysis_state(strip(h)),
                "cytotoxic": dramp_terms.dramp_cytotoxic_state(a, strip(c))}
    return {"hemolytic": bounds.dramp_hemolysis_state(h),
            "cytotoxic": bounds.dramp_cytotoxic_state(a, c)}


def prf(tp: int, fp: int, fn: int) -> tuple[float, float, float]:
    p = tp / (tp + fp) if tp + fp else 0.0
    r = tp / (tp + fn) if tp + fn else 0.0
    f = 2 * p * r / (p + r) if p + r else 0.0
    return p, r, f


def score_axis(axis: str, pairs: list[tuple[str, str, str]]) -> dict:
    """pairs = [(dramp_id, human, parser)]"""
    confusion: Counter = Counter()
    for _, gold, pred in pairs:
        confusion[(gold, pred)] += 1

    per_class = {}
    for cls in CLASSES:
        tp = confusion[(cls, cls)]
        fp = sum(confusion[(g, cls)] for g in CLASSES if g != cls)
        fn = sum(confusion[(cls, p)] for p in CLASSES if p != cls)
        p, r, f = prf(tp, fp, fn)
        per_class[cls] = {"tp": tp, "fp": fp, "fn": fn, "precision": p,
                          "recall": r, "f1": f, "support": tp + fn}

    correct = sum(confusion[(c, c)] for c in CLASSES)
    total = sum(confusion.values())

    print()
    print("=" * 78)
    print(f"PARSER vs {TRUTH_KIND.upper()} — axis: {axis}   (n={total})")
    print("=" * 78)
    print(f"  accuracy: {correct}/{total} = {correct / total * 100:.1f}%")
    print()
    print(f"  {'class':<12}{'prec':>8}{'recall':>9}{'F1':>8}{'support':>9}"
          f"{'TP':>5}{'FP':>5}{'FN':>5}")
    for cls in CLASSES:
        m = per_class[cls]
        print(f"  {cls:<12}{m['precision']:>8.3f}{m['recall']:>9.3f}"
              f"{m['f1']:>8.3f}{m['support']:>9}{m['tp']:>5}{m['fp']:>5}{m['fn']:>5}")

    print()
    print(f"  confusion (rows = {TRUTH_KIND}, cols = parser):")
    print(f"    {'':<12}" + "".join(f"{c:>12}" for c in CLASSES))
    for g in CLASSES:
        print(f"    {g:<12}" + "".join(f"{confusion[(g, p)]:>12}" for p in CLASSES))

    return {"per_class": per_class, "accuracy": correct / total if total else 0.0,
            "n": total,
            "confusion": {f"{g}->{p}": confusion[(g, p)]
                          for g in CLASSES for p in CLASSES if confusion[(g, p)]}}


def rule_divergence_report(axis: str, pairs: list[tuple[str, str, str]],
                           reasons: dict[str, str | None]) -> dict:
    """Describe the rule-divergent subset. This is a FINDING, not an error rate.

    These records are ones where the parser and the labeller read the same text
    and applied different definitions. Reporting them as parser precision would
    be a category error, so they get their own section and are excluded from the
    figure that feeds the headline correction.
    """
    agree = sum(1 for _, g, p in pairs if g == p)
    n = len(pairs)
    by_reason: Counter = Counter(reasons[rid] for rid, _, _ in pairs)
    verdicts: Counter = Counter(f"human={g} / parser={p}" for _, g, p in pairs)

    print()
    print("=" * 78)
    print(f"RULE DIVERGENCE — axis: {axis}   (n={n})")
    print("=" * 78)
    print("  A definitional difference, not an extraction error. Excluded from")
    print("  the precision that feeds the headline correction, because the")
    print("  analysis already reports both readings of the rule separately.")
    print()
    print(f"  records affected    : {n}")
    print(f"  labeller agrees     : {agree}  ({agree / n * 100:.1f}%)" if n else "")
    print(f"  labeller diverges   : {n - agree}  "
          f"({(n - agree) / n * 100:.1f}%)" if n else "")
    print(f"  by pinned rule      : {dict(by_reason)}")
    print(f"  verdict pattern     : {dict(verdicts)}")

    return {"n": n, "labeller_agrees": agree, "labeller_diverges": n - agree,
            "divergence_rate": (n - agree) / n if n else 0.0,
            "by_reason": dict(by_reason), "verdict_pattern": dict(verdicts),
            "is_error_rate": False}


def three_way(axis: str, rows: list[tuple[str, str, str, str]]) -> dict:
    """rows = [(dramp_id, human, agent, parser)] — reported, never scored."""
    all_agree = [r for r in rows if r[1] == r[2] == r[3]]
    hum_agent = [r for r in rows if r[1] == r[2] and r[2] != r[3]]
    hum_parser = [r for r in rows if r[1] == r[3] and r[1] != r[2]]
    agent_parser = [r for r in rows if r[2] == r[3] and r[1] != r[2]]
    none_agree = [r for r in rows
                  if r[1] != r[2] and r[2] != r[3] and r[1] != r[3]]

    n = len(rows)
    print()
    print(f"  {axis}  (n={n})")
    print(f"    all three agree                      : {len(all_agree):>4}"
          f"  {len(all_agree) / n * 100:5.1f}%")
    print(f"    human = agent, parser differs        : {len(hum_agent):>4}"
          f"  {len(hum_agent) / n * 100:5.1f}%   <- parser error")
    print(f"    human = parser, agent differs        : {len(hum_parser):>4}"
          f"  {len(hum_parser) / n * 100:5.1f}%   <- agent error")
    print(f"    agent = parser, human differs        : {len(agent_parser):>4}"
          f"  {len(agent_parser) / n * 100:5.1f}%   <- shared blind spot")
    print(f"    all three differ                     : {len(none_agree):>4}"
          f"  {len(none_agree) / n * 100:5.1f}%")

    agreement = sum(1 for r in rows if r[1] == r[2]) / n
    print(f"    human/agent agreement (rule clarity) : {agreement * 100:5.1f}%")

    return {
        "n": n,
        "all_agree": len(all_agree),
        "parser_error_both_labellers_agree": len(hum_agent),
        "agent_error": len(hum_parser),
        "shared_blind_spot_agent_and_parser": len(agent_parser),
        "all_differ": len(none_agree),
        "human_agent_agreement": agreement,
        "examples_shared_blind_spot": [
            {"dramp_id": r[0], "human": r[1], "agent": r[2], "parser": r[3]}
            for r in agent_parser[:15]
        ],
    }


def main() -> None:
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--truth", default=None,
                    help="label CSV to treat as ground truth (default: human sheet)")
    ap.add_argument("--kind", default="human",
                    help="what the ground truth is; anything other than 'human' "
                         "is written to a separate report")
    ap.add_argument("--parser", default="ref2",
                    choices=["ref2", "error_bar", "ref3_candidate"],
                    help="which parser to score (default: the frozen ref-2)")
    args = ap.parse_args()
    global PARSER
    PARSER = args.parser
    truth_path = pathlib.Path(args.truth) if args.truth else (LOGS / SHEET)
    kind = args.kind
    global TRUTH_KIND
    TRUTH_KIND = kind

    human = read_human_labels(truth_path)
    blank = json.loads((LOGS / "dramp_gold_blank.json").read_text(encoding="utf-8"))
    records = blank["records"]
    pop = blank["population_strata_sizes"]
    preds = parser_verdicts()

    try:
        from .agent_labels import LABELS_BY_ID as AGENT
    except Exception:
        AGENT = {}

    pairs: dict[str, list] = {ax: [] for ax in AXES}
    three: dict[str, list] = {ax: [] for ax in AXES}
    divergent_reason: dict[str, dict[str, str | None]] = {ax: {} for ax in AXES}
    disagreements = []

    for rec in records:
        rid = rec["dramp_id"]
        if rid not in human:
            continue
        pred = preds.get(rid, {})
        raw_for = {"antibacterial": rec["activity_raw"],
                   "hemolytic": rec["hemolytic_raw"],
                   "cytotoxic": rec["cytotoxicity_raw"]}
        # Agent labels cover two axes and predate the cytotoxic one.
        agent_vals = AGENT.get(rid)

        for i, ax in enumerate(AXES):
            if rid in ADJUDICATED[ax] or rid in PENDING[ax]:
                continue
            divergent_reason[ax][rid] = rule_divergent_reason(ax, rec)
            gold = human[rid][ax]
            p_val = pred.get(ax, "unlabelled")
            a_val = agent_vals[i] if agent_vals and i < len(agent_vals) else None
            pairs[ax].append((rid, gold, p_val))
            if a_val is not None:
                three[ax].append((rid, gold, a_val, p_val))
            if gold != p_val:
                disagreements.append({
                    "dramp_id": rid, "axis": ax, "human": gold, "parser": p_val,
                    "agent": a_val or "", "text": (raw_for[ax] or "")[:170],
                    "rule_divergent": divergent_reason[ax][rid],
                })

    print("=" * 78)
    print(f"CHECK 1 — DRAMP regex parser validated against {kind.upper()} labels")
    print("=" * 78)
    print(f"  sample : {len(human)} labelled records, stratified, seed {blank['seed']}")
    print(f"  truth  : {truth_path} ({kind})")
    for ax in AXES:
        if ADJUDICATED[ax]:
            print(f"  excluded from {ax}: {len(ADJUDICATED[ax])} rule-adjudicated "
                  f"rows {sorted(ADJUDICATED[ax])}")
        if PENDING[ax]:
            print(f"  excluded from {ax}: {len(PENDING[ax])} on the adjudication "
                  f"track (source dispute) {sorted(PENDING[ax])}")
    print("  agent labels are excluded from scoring; reported separately below")

    # Two precision figures per axis, never pooled. A labeller differing from
    # the parser because they apply a different DEFINITION is not the parser
    # misreading a record, and the two must not be averaged together: the
    # definitional part is already handled by re-running with the rule off, so
    # folding it into precision would subtract the same records twice.
    scores = {}
    for ax in AXES:
        matched = [t for t in pairs[ax] if divergent_reason[ax].get(t[0]) is None]
        diverged = [t for t in pairs[ax] if divergent_reason[ax].get(t[0]) is not None]
        scores[ax] = {
            "definition_matched": score_axis(
                f"{ax}  [definition-matched — feeds the headline correction]", matched),
            "rule_divergent": (
                rule_divergence_report(ax, diverged, divergent_reason[ax])
                if diverged else None),
        }

    print()
    print("=" * 78)
    print(f"PARSER DISAGREEMENTS WITH {TRUTH_KIND.upper()} ({len(disagreements)})")
    print("=" * 78)
    extraction = [d for d in disagreements if not d["rule_divergent"]]
    definitional = [d for d in disagreements if d["rule_divergent"]]
    print(f"  extraction errors : {len(extraction)}")
    print(f"  rule divergences  : {len(definitional)}  (not errors)")
    for title, group in (("EXTRACTION ERRORS — the parser misread the record",
                          extraction),
                         ("RULE DIVERGENCES — same reading, different definition",
                          definitional)):
        if not group:
            continue
        print()
        print(f"  --- {title} ({len(group)}) ---")
        for d in group:
            print()
            print(f"  {d['dramp_id']}  {d['axis']}: human={d['human']}  "
                  f"parser={d['parser']}  agent={d['agent'] or '-'}"
                  + (f"  [{d['rule_divergent']}]" if d["rule_divergent"] else ""))
            print(f"      {d['text']}")

    three_out: dict[str, dict] = {}
    for ax in AXES:
        if not three[ax]:
            continue
        if not three_out:
            print()
            print("=" * 78)
            print("THREE-WAY AGREEMENT (human / agent / parser) — reported, not scored")
            print("=" * 78)
        three_out[ax] = three_way(ax, three[ax])
    if three_out:
        print()
        print("  'shared blind spot' is the row that matters most: agent and")
        print("  parser agreeing against the human means the agent reproduced")
        print("  the parser's assumption instead of reading the record.")
        print("  The cytotoxic axis has no agent labels — they predate it.")

    print()
    print("=" * 78)
    print("POPULATION-WEIGHTED NOTE")
    print("=" * 78)
    print("  Strata sizes in the full DRAMP primary set:")
    for k, v in sorted(pop.items()):
        print(f"    {k:<28} {v:,}")
    print()
    print("  The sample is stratified, so these are not population rates. The")
    print("  antibacterial negative class holds 6 records in 11,123 (0.05%): its")
    print("  scores are exact for those 6 and cannot be extrapolated.")

    report = {
        "sample_size": len(human),
        "seed": blank["seed"],
        "ground_truth": f"{truth_path.as_posix()} ({kind})",
        "ground_truth_kind": kind,
        "parser_scored": PARSER,
        "adjudicated_excluded": {ax: sorted(v) for ax, v in ADJUDICATED.items()},
        "adjudication_pending_excluded": {ax: v for ax, v in PENDING.items() if v},
        "population_strata_sizes": pop,
        "parser_vs_human": scores,
        "three_way_agreement": three_out,
        "n_disagreements": len(disagreements),
        "disagreements": disagreements,
    }
    # A non-human ground truth goes to its own file, so the headline
    # correction (which only accepts human-derived reports) cannot consume it.
    suffix = "" if PARSER == "ref2" else f"__{PARSER}"
    path = OUT / (f"dramp_parser_validation{suffix}.json" if kind == "human"
                  else f"dramp_parser_validation_{kind}{suffix}.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(stamped(report), fh, indent=2, ensure_ascii=False)
    print()
    print(f"  full report -> {path.relative_to(REPO_ROOT)}")


if __name__ == "__main__":
    main()
