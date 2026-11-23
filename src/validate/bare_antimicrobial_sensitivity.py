"""Sensitivity of Type A to the bare-"Antimicrobial" reading rule.

With the rule unstated, two Gemini runs agreed with EACH OTHER on all 101
antibacterial labels (kappa 1.00) and with the parser's rule on 70 of 101
(kappa 0.47). Every one of the 31 disagreements was one rule: whether a DRAMP
record whose only antibacterial evidence is the parent term "Antimicrobial"
(typically "Antimicrobial, Anticancer") asserts antibacterial activity at all.
The labellers were not inconsistent; they read the rule differently from the
parser. That is a statement about the rule, not a validation of either reading.

That rule is not a detail. It decides the label on thousands of records, and
645 of 846 Type A contradictions are DRAMP(+) vs DBAASP(-). So this runs the
whole conflict analysis under both readings and reports them side by side.

NEITHER READING IS TREATED AS CORRECT. They answer different questions:

  broad   "What happens when practitioners pool these databases the way the
          field actually does?" A pipeline that ingests DRAMP and takes its
          activity terms at face value treats bare "Antimicrobial" as an AMP
          label, so this describes the dataset people really train on.

  strict  "Did DRAMP assert antibacterial activity?" The conservative question
          about the record itself: only an explicit antibacterial or anti-Gram
          term counts.

The strict reading is narrower, not truer. Reporting it alone would understate
what pooling does to a training set, which is the thing the paper is about.

It also counts the records directly: how many of the Type A contradictions rest
on DRAMP evidence that is nothing but the bare parent term.

Run:  .venv\\Scripts\\python.exe -m src.validate.bare_antimicrobial_sensitivity
"""

from __future__ import annotations

import importlib
import json
from collections import Counter

import openpyxl

from ..utils.provenance import require_fixed_map, stamped
from ..utils.config import REPO_ROOT, load_config, resolve_path

RAW = resolve_path("raw")
OUT = resolve_path("tables")


def restore_rule() -> None:
    """Leave the process as it was found: the configured value, not the last one tried.

    `run_with_rule` rebinds `dramp_terms.BARE_ANTIMICROBIAL_IS_ANTIBACTERIAL` and
    `typed_conflicts.BARE_ANTIMICROBIAL_IS_ANTIBACTERIAL`, and `main` runs it for
    True and then False. Without this the process exits with the strict reading
    installed although config.yaml says true. The driver starts every producer in
    a fresh subprocess, so the release was never affected; any caller that runs
    producers in one process was. In the floor delta harness it silently removed
    two DRAMP(+) vs DBAASP(-) antibacterial cells whose only antibacterial
    support is the bare term (DRAMP01097, DRAMP21577), and removed the
    `bare_term` bucket from intra_record's output (methods 32c). It does NOT
    explain the 16,053 / 16,291 discrepancy in silent_resolution, which is an
    import-order effect with a different cause.
    """
    from ..conflict import dramp_terms
    from ..conflict import typed_conflicts as tc
    configured = bool(load_config()["dramp_activity_terms"]["bare_antimicrobial_is_antibacterial"])
    dramp_terms.BARE_ANTIMICROBIAL_IS_ANTIBACTERIAL = configured
    tc.BARE_ANTIMICROBIAL_IS_ANTIBACTERIAL = configured


def run_with_rule(enabled: bool) -> dict:
    """Re-run typed conflicts with the rule forced on or off.

    config.yaml is not rewritten. The flag is patched on the already-imported
    rules module and the dependent modules are reloaded, so the setting on disk
    stays whatever the human chose.
    """
    from ..conflict import dramp_terms
    dramp_terms.BARE_ANTIMICROBIAL_IS_ANTIBACTERIAL = enabled

    from ..conflict import typed_conflicts as tc
    importlib.reload(tc)
    tc.BARE_ANTIMICROBIAL_IS_ANTIBACTERIAL = enabled
    # reload() re-imports dramp_terms' names, so re-apply after the reload
    tc.dramp_activity_states = dramp_terms.dramp_activity_states

    sources = {
        "dramp": tc.assertions_dramp(),
        "dbamp": tc.assertions_dbamp(),
        "dbaasp": tc.assertions_dbaasp(),
    }
    all_seqs: set[str] = set()
    for per_seq in sources.values():
        all_seqs |= set(per_seq)
    shared = sum(1 for s in all_seqs
                 if sum(1 for d in sources if sources[d].get(s)) >= 2)

    conflicts = tc.type_conflicts(sources)
    seen: dict = {}
    for c in conflicts:
        seen.setdefault(
            (c.sequence, c.activity, c.matched_organism, c.negative_measurement), c)
    conflicts = list(seen.values())

    by_kind = Counter(c.kind for c in conflicts)
    seqs_by_kind = {k: len({c.sequence for c in conflicts if c.kind == k})
                    for k in by_kind}
    type_a = [c for c in conflicts if c.kind == "A_same_organism"]
    pairs = Counter(f"{c.positive_db}(+) vs {c.negative_db}(-)" for c in type_a)
    same_paper = sum(1 for c in type_a if c.shared_pmid)
    both_cited = sum(1 for c in type_a if c.positive_pmids and c.negative_pmids)

    return {
        "rule_enabled": enabled,
        "sequences_in_2plus_sources": shared,
        "by_kind": dict(by_kind),
        "distinct_sequences_by_kind": seqs_by_kind,
        "rates_pct_of_shared": {
            k: (seqs_by_kind.get(k, 0) / shared * 100 if shared else 0.0)
            for k in ("A_same_organism", "B_different_organism", "U_undetermined")
        },
        "type_a_total": len(type_a),
        "type_a_by_pair": dict(pairs),
        "type_a_same_paper": same_paper,
        "type_a_both_cited": both_cited,
        "type_a_by_activity": dict(Counter(c.activity for c in type_a)),
    }


def count_bare_only_dependence() -> dict:
    """How many Type A contradictions rest on bare-parent-term evidence only?

    Counted directly from the records rather than by differencing the two runs,
    so the two methods can be cross-checked against each other.
    """
    from ..conflict.dramp_terms import bare_antimicrobial_only

    cfg = load_config()["strata"]["dramp"]
    files = {"general": "general_amps.xlsx", "clinical": "clinical_amps.xlsx"}
    bare_seqs: set[str] = set()
    for stratum in cfg["primary"]:
        path = RAW / "dramp" / files[stratum]
        if not path.exists():
            continue
        wb = openpyxl.load_workbook(path, read_only=True)
        ws = wb[wb.sheetnames[0]]
        it = ws.iter_rows(values_only=True)
        header = list(next(it))
        i_seq, i_act = header.index("Sequence"), header.index("Activity")
        for row in it:
            if not row[i_seq]:
                continue
            if bare_antimicrobial_only(row[i_act]):
                bare_seqs.add(str(row[i_seq]).strip())
        wb.close()

    report = json.loads((OUT / "typed_conflicts.json").read_text(encoding="utf-8"))
    examples = report["examples"]["A_same_organism"]
    sampled = sum(1 for e in examples if e["sequence"] in bare_seqs)
    return {"dramp_sequences_with_bare_term_only": len(bare_seqs),
            "sampled_type_a_examples_affected": f"{sampled}/{len(examples)}"}


def main() -> None:
    require_fixed_map(__name__)
    print("=" * 78)
    print('SENSITIVITY — does bare "Antimicrobial" assert antibacterial activity?')
    print("=" * 78)
    print()
    print("  The rule behind all 31 antibacterial disagreements between unpinned")
    print("  labellers and the parser's rule (kappa 0.47); the labellers agreed")
    print("  with each other on all 101 (kappa 1.00).")
    print()
    print("  Neither reading is the correct one; they answer different")
    print("  questions, and both are reported:")
    print("    broad  = what pooling these databases actually produces,")
    print("             which is what practitioners train on")
    print("    strict = whether DRAMP asserted antibacterial activity,")
    print("             answered conservatively about the record itself")

    bare = count_bare_only_dependence()
    print(f"\n  DRAMP primary records whose ONLY antibacterial evidence is the")
    print(f"  bare parent term: {bare['dramp_sequences_with_bare_term_only']:,} sequences")

    try:
        on = run_with_rule(True)
        off = run_with_rule(False)
    finally:
        restore_rule()

    print("\n" + "=" * 78)
    print("  SIDE BY SIDE")
    print("=" * 78)
    print()
    print("  broad  = as the field pools it     strict = as DRAMP asserts it")
    print(f"  {'':<34}{'broad':>14}{'strict':>14}{'delta':>10}")
    rows = [
        ("sequences in >=2 sources", "sequences_in_2plus_sources", None),
        ("Type A contradictions", "type_a_total", None),
        ("  of which same-paper", "type_a_same_paper", None),
        ("  of which both sides cited", "type_a_both_cited", None),
    ]
    for label, key, _ in rows:
        a, b = on[key], off[key]
        print(f"  {label:<34}{a:>14,}{b:>14,}{b - a:>+10,}")

    for kind, label in (("A_same_organism", "Type A sequences"),
                        ("B_different_organism", "Type B sequences"),
                        ("U_undetermined", "Type U sequences")):
        a = on["distinct_sequences_by_kind"].get(kind, 0)
        b = off["distinct_sequences_by_kind"].get(kind, 0)
        print(f"  {label:<34}{a:>14,}{b:>14,}{b - a:>+10,}")

    print(f"\n  {'rate of shared sequences':<34}{'broad':>14}{'strict':>14}")
    for kind, label in (("A_same_organism", "Type A rate"),
                        ("B_different_organism", "Type B rate"),
                        ("U_undetermined", "Type U rate")):
        print(f"  {label:<34}{on['rates_pct_of_shared'][kind]:>13.3f}%"
              f"{off['rates_pct_of_shared'][kind]:>13.3f}%")

    print("\n  Type A by source pair:")
    keys = sorted(set(on["type_a_by_pair"]) | set(off["type_a_by_pair"]))
    print(f"  {'':<34}{'broad':>14}{'strict':>14}{'delta':>10}")
    for k in keys:
        a = on["type_a_by_pair"].get(k, 0)
        b = off["type_a_by_pair"].get(k, 0)
        print(f"  {k:<34}{a:>14,}{b:>14,}{b - a:>+10,}")

    asked_on = on["type_a_by_pair"].get("dramp(+) vs dbaasp(-)", 0)
    asked_off = off["type_a_by_pair"].get("dramp(+) vs dbaasp(-)", 0)
    lost = asked_on - asked_off
    print()
    print("  Type B is where the reading matters: it roughly halves. That is")
    print("  the label-abstraction finding, and it is a statement about pooled")
    print("  datasets, so the broad figure is the relevant one for that claim")
    print("  while the strict figure bounds how much of it rests on DRAMP's")
    print("  parent term rather than on an explicit assertion.")
    print()
    print("  THE ASKED NUMBER — DRAMP(+) vs DBAASP(-) in Type A:")
    print(f"    broad reading  : {asked_on:,}")
    print(f"    strict reading : {asked_off:,}")
    print(f"    rests on the bare parent term alone: {lost:,} "
          f"({lost / asked_on * 100:.1f}% of that cell)" if asked_on else "")

    out = {
        "rule": "dramp_activity_terms.bare_antimicrobial_is_antibacterial",
        "framing": {
            "neither_reading_is_default": True,
            "broad": ("what happens when practitioners pool these databases as "
                      "the field actually does"),
            "strict": "did DRAMP assert antibacterial activity",
            "note": ("the strict reading is narrower, not truer; Type B is the "
                     "figure sensitive to the choice and it is a claim about "
                     "pooled datasets"),
        },
        "bare_term_records": bare,
        "broad_reading_true": on,
        "strict_reading_false": off,
        "asked_cell": {
            "broad": asked_on, "strict": asked_off,
            "dependent_on_bare_term": lost,
            "pct_of_cell": (lost / asked_on * 100) if asked_on else 0.0,
        },
        "config_on_disk_unchanged": True,
    }
    path = OUT / "bare_antimicrobial_sensitivity.json"
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(stamped(out), fh, indent=2)
    print(f"\n  report -> {path.relative_to(REPO_ROOT)}")
    print("  config.yaml on disk was NOT modified by this run.")


if __name__ == "__main__":
    main()
