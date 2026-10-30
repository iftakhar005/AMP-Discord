"""Check 1a — build a BLIND sample of DRAMP records for hand-labelling.

The DRAMP parser is regex over free text, and 645 of 846 Type A contradictions
run through DRAMP. It is also the one source with no measurements, so the
shared-datum suppression that protects dbAMP-vs-DBAASP cannot protect it. Its
precision and recall therefore have to be measured, not assumed.

Method:
  1. This script writes `logs/dramp_gold_blank.json` containing ONLY the raw
     record text. The parser's verdict is deliberately withheld.
  2. A human labels each record from the raw text alone.
  3. `score_dramp.py` joins the labels to the parser output and scores it.

Withholding the verdict matters: seeing "parser says positive" before deciding
makes agreement the path of least resistance, and the resulting score would
measure nothing.

The sample is STRATIFIED, not uniform. DRAMP asserts only 6 antibacterial
negatives in 11,123 records, so a uniform sample of 100 would contain none and
would say nothing about the class the whole analysis depends on. Strata sizes
are recorded so per-stratum rates can be reweighted to population level.

Run:  .venv\\Scripts\\python.exe -m src.validate.dramp_sample
"""

from __future__ import annotations

import json
import random
from collections import Counter, defaultdict

import openpyxl

from ..conflict.dramp_terms import (
    dramp_activity_states,
    dramp_cytotoxicity_state,
    dramp_hemolysis_state,
)
from ..utils.config import REPO_ROOT, load_config, resolve_path

RAW = resolve_path("raw")
LOGS = resolve_path("logs")

SEED = 20260827          # fixed so the sample is reproducible
TARGET_PER_STRATUM = {
    "antibacterial_positive": 30,
    "antibacterial_negative": 6,      # all of them; there are only 6
    "antibacterial_unlabelled": 25,
    "hemolytic_negative": 20,
    "hemolytic_positive": 20,
    # Cytotoxic strata appended AFTER the others so the first 101 draws are
    # unchanged: the shared RNG is consumed in stratum order, so adding strata
    # at the end cannot disturb selections already made.
    "cytotoxic_negative": 20,
    "cytotoxic_positive": 15,
}


def reannotate() -> None:
    """Refresh the recorded strata and population sizes WITHOUT redrawing.

    Needed because the labelling rules were pinned after the sample was drawn.
    Re-drawing would be statistically tidier but would discard labels already
    collected on 101 of the records: only 7 of 136 survive a redraw, because
    the strata populations moved (hemolytic_negative went 194 -> 1,503), so the
    RNG draws from different pools.

    Keeping the membership is sound here because the realised coverage under
    the pinned rules is usable on every class: antibacterial negative sits at
    5 of the 6 that exist in all of DRAMP, which is near-complete enumeration
    rather than a thin draw.

    The cost is recorded honestly in the file: records entered the sample under
    the pre-freeze rules, so the per-stratum simple-random-sample argument is
    exact for the strata as they were and approximate for the strata as they
    now are.
    """
    from ..probe.negative_labels import load_dramp

    cfg = load_config()["strata"]["dramp"]
    files = {"general": "general_amps.xlsx", "clinical": "clinical_amps.xlsx"}

    blank = json.loads((LOGS / "dramp_gold_blank.json").read_text(encoding="utf-8"))
    members = [r["dramp_id"] for r in blank["records"]]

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

    # Per-RECORD verdicts. Keying by sequence gave records that share a
    # sequence another record's verdict.
    from ..conflict.dramp_terms import record_states
    verdicts: dict[str, dict] = {}
    for stratum in cfg["primary"]:
        path = RAW / "dramp" / files[stratum]
        if not path.exists():
            continue
        wb = openpyxl.load_workbook(path, read_only=True)
        ws = wb[wb.sheetnames[0]]
        it = ws.iter_rows(values_only=True)
        header = list(next(it))
        ix = {c: header.index(c) for c in header if c}
        for row in it:
            rid = row[ix["DRAMP_ID"]]
            if not rid or not row[ix["Sequence"]]:
                continue
            verdicts[str(rid).strip()] = record_states(
                row[ix["Activity"]] if "Activity" in ix else None,
                row[ix["Hemolytic_activity"]] if "Hemolytic_activity" in ix else None,
                row[ix["Cytotoxicity"]] if "Cytotoxicity" in ix else None)
        wb.close()

    buckets: dict[str, list[str]] = defaultdict(list)
    for rid, states in verdicts.items():
        for axis in ("antibacterial", "hemolytic", "cytotoxic"):
            st = states.get(axis)
            if st in {"positive", "negative"} or (
                    axis == "antibacterial" and st == "unlabelled"):
                buckets[f"{axis}_{st}"].append(rid)

    realised: dict[str, Counter] = {ax: Counter() for ax in
                                    ("antibacterial", "hemolytic", "cytotoxic")}
    for rid in members:
        for ax in realised:
            realised[ax][verdicts.get(rid, {}).get(ax, "unlabelled")] += 1

    # Record the at-draw sizes once. A second re-annotation must not replace
    # them with the sizes from the previous re-annotation, or the record of
    # what the sample was actually drawn from is lost.
    blank.setdefault("population_strata_sizes_at_draw",
                     blank["population_strata_sizes"])
    blank["population_strata_sizes"] = {k: len(v) for k, v in buckets.items()}
    blank["realised_coverage_under_pinned_rules"] = {
        ax: dict(c) for ax, c in realised.items()}
    blank["membership_note"] = (
        "Records were selected under the pre-freeze labelling rules. Membership "
        "is deliberately unchanged so that labels already collected stay valid; "
        "a redraw retains only 7 of 136. The per-stratum simple-random-sample "
        "argument is therefore exact for the strata as drawn and approximate "
        "for the strata as now defined."
    )
    with open(LOGS / "dramp_gold_blank.json", "w", encoding="utf-8") as fh:
        json.dump(blank, fh, indent=2, ensure_ascii=False)

    print("re-annotated without redrawing. population strata under pinned rules:")
    for k, v in sorted(blank["population_strata_sizes"].items()):
        was = blank["population_strata_sizes_at_draw"].get(k)
        mark = "" if was == v else f"   (was {was:,})" if was else "   (new)"
        print(f"  {k:<28} {v:>7,}{mark}")
    print("\nrealised coverage of the sample under the pinned rules:")
    for ax, c in blank["realised_coverage_under_pinned_rules"].items():
        print(f"  {ax:<16} {dict(c)}")


SEED_TOPUP = 20261022      # distinct from SEED so the two draws are independent
TOPUP_TARGETS = {
    # Only these two strata gained members. hemolytic_positive and
    # cytotoxic_positive strictly SHRANK under the pinned rules, so they have
    # no new-only subpopulation and nothing to top up.
    "hemolytic_negative": 15,
    "cytotoxic_negative": 15,
}


def topup() -> None:
    """Draw fresh records from the part of each stratum that did not exist at
    draw time, and append them as a separately identified block.

    Why this and not a redraw: pinning the rules expanded two strata enormously
    (hemolytic_negative 199 -> 1,503, of which 1,309 are new; cytotoxic_negative
    234 -> 731, of which 497 are new). A clean redraw keeps only 7 of 136
    records and discards labels already collected. A top-up instead samples the
    part that was never eligible, which is precisely where the new rules are
    untested, and lets precision be computed three ways:

        old-stratum records   unbiased for the strata as drawn
        new-only records      unbiased for the subpopulation added by pinning
        weighted combination  unbiased for the strata as now defined

    If the first two agree, the approximation in keeping the original sample is
    demonstrated rather than assumed.

    The draw within new-only is plain random, not stratified by which old-rule
    bug the record exposes. New-only is already enriched for those cases by
    construction, and engineering the draw toward them would forfeit the
    weighting argument. Composition is reported instead of arranged.
    """
    from .legacy_rules import legacy_states

    cfg = load_config()["strata"]["dramp"]
    files = {"general": "general_amps.xlsx", "clinical": "clinical_amps.xlsx"}

    raw_rows: dict[str, dict] = {}
    for stratum in cfg["primary"]:
        path = RAW / "dramp" / files[stratum]
        if not path.exists():
            continue
        wb = openpyxl.load_workbook(path, read_only=True)
        ws = wb[wb.sheetnames[0]]
        it = ws.iter_rows(values_only=True)
        header = list(next(it))
        idx = {c: header.index(c) for c in header if c}
        for row in it:
            rid, seq = row[idx["DRAMP_ID"]], row[idx["Sequence"]]
            if not rid or not seq:
                continue
            raw_rows[str(rid).strip()] = {
                "dramp_id": str(rid).strip(),
                "stratum": stratum,
                "sequence": str(seq).strip(),
                "activity_raw": str(row[idx["Activity"]]) if idx.get("Activity") is not None and row[idx["Activity"]] else "",
                "hemolytic_raw": (str(row[idx["Hemolytic_activity"]])
                                  if idx.get("Hemolytic_activity") is not None
                                  and row[idx["Hemolytic_activity"]] else ""),
                "cytotoxicity_raw": (str(row[idx["Cytotoxicity"]])
                                     if idx.get("Cytotoxicity") is not None
                                     and row[idx["Cytotoxicity"]] else ""),
                "target_organism_raw": (str(row[idx["Target_Organism"]])
                                        if idx.get("Target_Organism") is not None
                                        and row[idx["Target_Organism"]] else ""),
            }
        wb.close()

    new_state, old_state = {}, {}
    for rid, r in raw_rows.items():
        new_state[rid] = {
            "antibacterial": dramp_activity_states(r["activity_raw"]).get("antibacterial"),
            "hemolytic": dramp_hemolysis_state(r["hemolytic_raw"]),
            "cytotoxic": dramp_cytotoxicity_state(r["cytotoxicity_raw"]),
        }
        old_state[rid] = legacy_states(r["activity_raw"], r["hemolytic_raw"],
                                       r["cytotoxicity_raw"])

    blank = json.loads((LOGS / "dramp_gold_blank.json").read_text(encoding="utf-8"))
    existing = {r["dramp_id"] for r in blank["records"]}

    rng = random.Random(SEED_TOPUP)
    added, pops = [], {}
    for stratum, want in TOPUP_TARGETS.items():
        axis, cls = stratum.rsplit("_", 1)
        new_ids = {rid for rid in raw_rows if new_state[rid][axis] == cls}
        old_ids = {rid for rid in raw_rows if old_state[rid][axis] == cls}
        only = sorted((new_ids - old_ids) - existing)
        pops[stratum] = {
            "new_total": len(new_ids),
            "old_eligible": len(new_ids & old_ids),
            "new_only": len(new_ids - old_ids),
        }
        rng.shuffle(only)
        for rid in only[:want]:
            rec = dict(raw_rows[rid])
            rec["sample_stratum"] = f"topup_{stratum}"
            rec["membership"] = "new_only"
            rec["gold_antibacterial"] = None
            rec["gold_hemolytic"] = None
            rec["gold_cytotoxic"] = None
            rec["note"] = ""
            added.append(rec)
            existing.add(rid)

    # Mark the pre-existing records so the scorer can split the two blocks.
    for r in blank["records"]:
        r.setdefault("membership", "old_eligible")

    blank["records"].extend(added)
    blank["topup"] = {
        "seed": SEED_TOPUP,
        "targets": TOPUP_TARGETS,
        "added": len(added),
        "stratum_populations": pops,
        "rationale": (
            "Drawn from the part of each expanded stratum that did not exist "
            "when the original sample was taken, so precision can be reported "
            "on old-stratum records, on new-only records, and as a properly "
            "weighted combination."
        ),
    }
    with open(LOGS / "dramp_gold_blank.json", "w", encoding="utf-8") as fh:
        json.dump(blank, fh, indent=2, ensure_ascii=False)

    print(f"appended {len(added)} top-up records; sample is now "
          f"{len(blank['records'])}")
    for stratum, pop in pops.items():
        print(f"  {stratum:<24} new_total={pop['new_total']:>6,}  "
              f"old_eligible={pop['old_eligible']:>6,}  "
              f"new_only={pop['new_only']:>6,}")

    # Composition of what was drawn, reported rather than arranged.
    import re as _re
    probes = {
        "'>X' or '>=X' bound": _re.compile(r"[>\u2265]\s*=?\s*[\d.]+"),
        "haemolysis spelling": _re.compile(r"ha emoly|haemoly", _re.I),
        "parenthetical gloss": _re.compile(r"\([^()\d]*\)"),
        "percentage reading": _re.compile(r"[\d.]+\s*%"),
        "sub-threshold endpoint": _re.compile(r"\b(?:HC|MHC|IC|CC|LC|LD|EC)\d{1,2}\b", _re.I),
        "viability / survival": _re.compile(r"viabilit|surviv", _re.I),
    }
    print("\n  composition of the drawn top-up (overlapping categories):")
    for name, pat in probes.items():
        n = sum(1 for r in added
                if pat.search((r["hemolytic_raw"] or "") + " "
                              + (r["cytotoxicity_raw"] or "")))
        print(f"    {name:<26} {n:>3} / {len(added)}")


def main() -> None:
    """The ORIGINAL draw procedure, kept as the historical record of how the
    first 136 records were selected. It keyed parser verdicts by sequence, so
    records sharing a sequence were stratified on another record's verdict.
    The sample of record is logs/dramp_gold_blank.json, not a re-run of this.
    It refuses to overwrite that file, which carries labels in flight.
    """
    import sys as _sys
    if (LOGS / "dramp_gold_blank.json").exists() and "--force" not in _sys.argv:
        raise SystemExit("logs/dramp_gold_blank.json exists and is the sample of "
                         "record; a re-draw would discard labelled records. "
                         "Use --reannotate or --topup, or --force deliberately.")
    from ..probe.negative_labels import load_dramp  # parser under test

    cfg = load_config()["strata"]["dramp"]
    files = {"general": "general_amps.xlsx", "clinical": "clinical_amps.xlsx"}

    # Raw rows, keyed by DRAMP_ID
    raw_rows: dict[str, dict] = {}
    seq_to_id: dict[str, str] = {}
    for stratum in cfg["primary"]:
        path = RAW / "dramp" / files[stratum]
        if not path.exists():
            continue
        wb = openpyxl.load_workbook(path, read_only=True)
        ws = wb[wb.sheetnames[0]]
        it = ws.iter_rows(values_only=True)
        header = list(next(it))
        idx = {c: header.index(c) for c in header if c}
        for row in it:
            rid = row[idx["DRAMP_ID"]]
            seq = row[idx["Sequence"]]
            if not rid or not seq:
                continue
            rid = str(rid).strip()
            raw_rows[rid] = {
                "dramp_id": rid,
                "stratum": stratum,
                "sequence": str(seq).strip(),
                "activity_raw": str(row[idx["Activity"]]) if row[idx.get("Activity", -1)] else "",
                "hemolytic_raw": (str(row[idx["Hemolytic_activity"]])
                                  if idx.get("Hemolytic_activity") is not None
                                  and row[idx["Hemolytic_activity"]] else ""),
                "cytotoxicity_raw": (str(row[idx["Cytotoxicity"]])
                                     if idx.get("Cytotoxicity") is not None
                                     and row[idx["Cytotoxicity"]] else ""),
                "target_organism_raw": (str(row[idx["Target_Organism"]])
                                        if idx.get("Target_Organism") is not None
                                        and row[idx["Target_Organism"]] else ""),
            }
            seq_to_id.setdefault(str(seq).strip(), rid)
        wb.close()

    # Parser verdicts (used ONLY to stratify; never written to the blank file)
    parsed = load_dramp()
    verdicts: dict[str, dict] = {}
    for stratum in cfg["primary"]:
        for seq, states in parsed.get(stratum, {}).get("records", {}).items():
            rid = seq_to_id.get(seq)
            if rid:
                verdicts[rid] = states

    buckets: dict[str, list[str]] = defaultdict(list)
    for rid, states in verdicts.items():
        ab = states.get("antibacterial")
        if ab in {"positive", "negative", "unlabelled"}:
            buckets[f"antibacterial_{ab}"].append(rid)
        hem = states.get("hemolytic")
        if hem in {"positive", "negative"}:
            buckets[f"hemolytic_{hem}"].append(rid)
        cyt = states.get("cytotoxic")
        if cyt in {"positive", "negative"}:
            buckets[f"cytotoxic_{cyt}"].append(rid)

    rng = random.Random(SEED)
    chosen: dict[str, str] = {}
    strata_sizes = {k: len(v) for k, v in buckets.items()}
    for stratum, want in TARGET_PER_STRATUM.items():
        pool = sorted(buckets.get(stratum, []))
        rng.shuffle(pool)
        for rid in pool[:want]:
            chosen.setdefault(rid, stratum)

    sample = []
    for rid, stratum in sorted(chosen.items()):
        row = dict(raw_rows[rid])
        row["sample_stratum"] = stratum
        # The label fields the human fills in. No parser verdict is present.
        row["gold_antibacterial"] = None    # positive | negative | unlabelled
        row["gold_hemolytic"] = None        # positive | negative | unlabelled
        row["gold_cytotoxic"] = None        # positive | negative | unlabelled
        row["note"] = ""
        sample.append(row)

    out = {
        "seed": SEED,
        "population_strata_sizes": strata_sizes,
        "target_per_stratum": TARGET_PER_STRATUM,
        "n_records": len(sample),
        "instructions": (
            "Fill gold_antibacterial, gold_hemolytic and gold_cytotoxic from "
            "the raw text ONLY. Use 'positive' if DRAMP asserts the activity, "
            "'negative' if it asserts absence of it, 'unlabelled' if the field "
            "merely says no information was found or is silent. 'No hemolysis "
            "information found in the reference' is UNLABELLED, not negative. "
            "Cytotoxicity is often reported as a viability or death-rate "
            "percentage: judge from the number, not from the presence of the "
            "word 'cytotoxicity'."
        ),
        "records": sample,
    }
    path = LOGS / "dramp_gold_blank.json"
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, ensure_ascii=False)

    print(f"wrote {len(sample)} blind records -> {path.relative_to(REPO_ROOT)}")
    print("\npopulation strata sizes:")
    for k, v in sorted(strata_sizes.items()):
        print(f"  {k:<28} {v:,}")


if __name__ == "__main__":
    import sys
    if "--reannotate" in sys.argv:
        reannotate()
    elif "--topup" in sys.argv:
        topup()
    else:
        main()
