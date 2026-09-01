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
import io
import json
import sys
from collections import Counter

import openpyxl

from ..utils.config import REPO_ROOT, load_config, resolve_path

RAW = resolve_path("raw")
LOGS = resolve_path("logs")
OUT = resolve_path("tables")

CLASSES = ["positive", "negative", "unlabelled"]
AXES = ["antibacterial", "hemolytic", "cytotoxic"]
SHEET = "dramp_label_sheet.csv"


def read_human_labels() -> dict[str, dict[str, str]]:
    """Read the human-filled sheet. Refuses to guess at missing or bad values."""
    path = LOGS / SHEET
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
    """Run the parser under test and key its output by DRAMP_ID."""
    from ..probe.negative_labels import load_dramp

    cfg = load_config()["strata"]["dramp"]
    files = {"general": "general_amps.xlsx", "clinical": "clinical_amps.xlsx"}
    seq_to_id: dict[str, str] = {}
    for stratum in cfg["primary"]:
        path = RAW / "dramp" / files[stratum]
        if not path.exists():
            continue
        wb = openpyxl.load_workbook(path, read_only=True)
        ws = wb[wb.sheetnames[0]]
        it = ws.iter_rows(values_only=True)
        header = list(next(it))
        i_id, i_seq = header.index("DRAMP_ID"), header.index("Sequence")
        for row in it:
            if row[i_id] and row[i_seq]:
                seq_to_id.setdefault(str(row[i_seq]).strip(), str(row[i_id]).strip())
        wb.close()

    parsed = load_dramp()
    out: dict[str, dict] = {}
    for stratum in cfg["primary"]:
        for seq, states in parsed.get(stratum, {}).get("records", {}).items():
            rid = seq_to_id.get(seq)
            if rid:
                out[rid] = states
    return out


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
    print(f"PARSER vs HUMAN — axis: {axis}   (n={total})")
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
    print("  confusion (rows = human, cols = parser):")
    print(f"    {'':<12}" + "".join(f"{c:>12}" for c in CLASSES))
    for g in CLASSES:
        print(f"    {g:<12}" + "".join(f"{confusion[(g, p)]:>12}" for p in CLASSES))

    return {"per_class": per_class, "accuracy": correct / total if total else 0.0,
            "n": total,
            "confusion": {f"{g}->{p}": confusion[(g, p)]
                          for g in CLASSES for p in CLASSES if confusion[(g, p)]}}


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
    human = read_human_labels()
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
                })

    print("=" * 78)
    print("CHECK 1 — DRAMP regex parser validated against HUMAN labels")
    print("=" * 78)
    print(f"  sample : {len(human)} labelled records, stratified, seed {blank['seed']}")
    print(f"  truth  : logs/{SHEET} (human)")
    print("  agent labels are excluded from scoring; reported separately below")

    scores = {ax: score_axis(ax, pairs[ax]) for ax in AXES}

    print()
    print("=" * 78)
    print(f"PARSER DISAGREEMENTS WITH HUMAN ({len(disagreements)})")
    print("=" * 78)
    for d in disagreements:
        print()
        print(f"  {d['dramp_id']}  {d['axis']}: human={d['human']}  "
              f"parser={d['parser']}  agent={d['agent'] or '-'}")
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
        "ground_truth": f"logs/{SHEET} (human)",
        "population_strata_sizes": pop,
        "parser_vs_human": scores,
        "three_way_agreement": three_out,
        "n_disagreements": len(disagreements),
        "disagreements": disagreements,
    }
    path = OUT / "dramp_parser_validation.json"
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2, ensure_ascii=False)
    print()
    print(f"  full report -> {path.relative_to(REPO_ROOT)}")


if __name__ == "__main__":
    main()
