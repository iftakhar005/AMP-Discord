"""One-axis human sheet: antibacterial precision where the headline needs it.

The headline correction propagates DRAMP antibacterial positive precision into
the Type A cells where DRAMP is the positive side. The human audit left that
axis unbounded, because the auditor applied the strict bare-term reading. This
sheet removes the definitional question by construction: every record in the
frame carries an EXPLICIT antibacterial term, so broad and strict agree.

FRAME   DRAMP primary records that (a) carry an explicit antibacterial term in
        Activity (config dramp_activity_terms.antibacterial_specific, not
        negated) and (b) whose sequence carries at least one Type A
        contradiction with DRAMP on the positive side, antibacterial axis,
        under the frozen ref-2 configuration. The 166 records already labelled
        are excluded, so the sample is held out from everything the parser
        was checked or tuned on.
SAMPLE  n = 80, simple random, seed recorded.

A corpus-wide stratum over all explicit-term records is a separate, optional
draw (`--corpus`), reported separately and never pooled with this one.

    .venv\\Scripts\\python.exe -m src.validate.antibacterial_sheet
"""

from __future__ import annotations

import csv
import json
import random
import re
import sys
from collections import Counter

import openpyxl

from ..conflict import typed_conflicts as tc
from ..conflict.dramp_terms import NEG_PREFIXES, SPECIFIC
from ..utils.config import REPO_ROOT, load_config, resolve_path
from ..utils.provenance import stamp, stamped

LOGS = resolve_path("logs")
RAW = resolve_path("raw")
SEED = 20261101
N = 80
SEED_CORPUS = 20261102
N_CORPUS = 80


def explicit_records() -> list[dict]:
    cfg = load_config()["strata"]["dramp"]
    files = {"general": "general_amps.xlsx", "clinical": "clinical_amps.xlsx"}
    out = []
    for stratum in cfg["primary"]:
        wb = openpyxl.load_workbook(RAW / "dramp" / files[stratum], read_only=True)
        ws = wb[wb.sheetnames[0]]
        it = ws.iter_rows(values_only=True)
        h = list(next(it))
        ix = {c: h.index(c) for c in h if c}
        for row in it:
            rid, seq = row[ix["DRAMP_ID"]], row[ix["Sequence"]]
            if not rid or not seq:
                continue
            act = str(row[ix["Activity"]] or "")
            terms = [t.strip().lower() for t in re.split(r"[,;，]", act) if t.strip()]
            if any(t.startswith(p) for t in terms for p in NEG_PREFIXES):
                continue
            if any(s in t for t in terms for s in SPECIFIC):
                out.append({
                    "dramp_id": str(rid).strip(), "stratum": stratum,
                    "sequence": str(seq).strip(), "activity_raw": act,
                    "target_organism_raw": str(row[ix["Target_Organism"]] or ""),
                })
        wb.close()
    return out


def type_a_conflicts() -> list:
    sources = {"dramp": tc.assertions_dramp(), "dbamp": tc.assertions_dbamp(),
               "dbaasp": tc.assertions_dbaasp()}
    distinct = {}
    for c in tc.type_conflicts(sources):
        distinct.setdefault((c.sequence, c.activity, c.matched_organism,
                             c.negative_measurement), c)
    return [c for c in distinct.values() if c.kind == "A_same_organism"]


GUIDANCE = [
    "# DRAMP antibacterial label sheet - ONE AXIS",
    "# Fill label_antibacterial for every row: positive | negative | unlabelled",
    "#",
    "#   positive   = this DRAMP record asserts antibacterial activity",
    "#   negative   = it asserts the peptide is NOT antibacterial",
    "#   unlabelled = it says nothing about antibacterial activity",
    "#",
    "# Read the Activity field (and the target organisms if it helps).",
    "# Every record here was selected because its Activity field contains an",
    "# explicit antibacterial term, so the bare-'Antimicrobial' question does",
    "# not arise. The parser's verdict is not shown.",
    "# Record anything that looks wrong or surprising in `note`.",
]
COLS = ["idx", "dramp_id", "label_antibacterial", "note", "activity_raw",
        "target_organism_raw", "sequence"]


def write_sheet(path, rows, header_lines) -> None:
    with open(path, "w", encoding="utf-8-sig", newline="") as fh:
        for line in header_lines:
            fh.write(line + "\n")
        w = csv.DictWriter(fh, fieldnames=COLS, quoting=csv.QUOTE_ALL)
        w.writeheader()
        for i, r in enumerate(rows, start=1):
            w.writerow({"idx": i, "dramp_id": r["dramp_id"], "label_antibacterial": "",
                        "note": "", "activity_raw": r["activity_raw"],
                        "target_organism_raw": r["target_organism_raw"],
                        "sequence": r["sequence"]})


def main() -> None:
    sheet = LOGS / "antibacterial_sheet.csv"
    if sheet.exists() and "--force" not in sys.argv:
        raise SystemExit(f"{sheet.relative_to(REPO_ROOT)} exists; use --force to redraw")

    labelled = {r["dramp_id"] for r in json.loads(
        (LOGS / "dramp_gold_blank.json").read_text(encoding="utf-8"))["records"]}
    explicit = explicit_records()
    type_a = type_a_conflicts()

    # Reconciliation with the 654 quoted for DRAMP(+) vs DBAASP(-).
    cells = Counter((c.positive_db, c.negative_db, c.activity) for c in type_a)
    dramp_pos = {k: v for k, v in cells.items() if k[0] == "dramp"}
    vs_dbaasp_all = sum(v for (p, n, a), v in dramp_pos.items() if n == "dbaasp")
    antibacterial = [c for c in type_a if c.positive_db == "dramp"
                     and c.activity == "antibacterial"]
    a_per_seq = Counter(c.sequence for c in antibacterial)

    frame_all = [r for r in explicit if r["sequence"] in a_per_seq]
    frame = sorted((r for r in frame_all if r["dramp_id"] not in labelled),
                   key=lambda r: r["dramp_id"])
    rng = random.Random(SEED)
    pick = sorted(rng.sample(frame, N), key=lambda r: r["dramp_id"])

    explicit_seqs = {r["sequence"] for r in explicit}
    covered = sum(v for s, v in a_per_seq.items() if s in explicit_seqs)
    recon = {
        "type_a_total_ref2": len(type_a),
        "type_a_dramp_positive_by_negative_db_and_activity": {
            f"dramp(+) vs {n}(-) | {a}": v for (p, n, a), v in sorted(dramp_pos.items())},
        "dramp_vs_dbaasp_all_activities (the 654)": vs_dbaasp_all,
        "dramp_positive_antibacterial_any_negative_db (the 566)": len(antibacterial),
        "antibacterial_on_sequences_with_an_explicit_term_record": covered,
        "antibacterial_on_bare_term_only_sequences": len(antibacterial) - covered,
    }

    prov = stamp()
    write_sheet(sheet, pick, GUIDANCE + [
        "#",
        f"# config {prov['config_id']}  seed {SEED}  n {N}  frame {len(frame)}",
        f"# config sha256 {prov['config_sha256']}",
    ])
    manifest = {
        "frame_definition": ("DRAMP primary, explicit antibacterial term, not "
                             "negated, sequence carries >=1 Type A DRAMP(+) "
                             "antibacterial contradiction under ref-2, excluding "
                             "the 166 already-labelled records"),
        "explicit_term_records_primary": len(explicit),
        "frame_before_exclusion": len(frame_all),
        "excluded_already_labelled": len(frame_all) - len(frame),
        "frame": len(frame),
        "n": N, "seed": SEED, "design": "simple random sample without replacement",
        "sample_ids": [r["dramp_id"] for r in pick],
        "reconciliation": recon,
        "corpus_stratum": "optional, separate, never pooled (run with --corpus)",
    }

    if "--corpus" in sys.argv:
        pool = sorted((r for r in explicit if r["dramp_id"] not in labelled
                       and r["dramp_id"] not in set(manifest["sample_ids"])),
                      key=lambda r: r["dramp_id"])
        cpick = sorted(random.Random(SEED_CORPUS).sample(pool, N_CORPUS),
                       key=lambda r: r["dramp_id"])
        write_sheet(LOGS / "antibacterial_sheet_corpus.csv", cpick, GUIDANCE + [
            "#", f"# CORPUS STRATUM (separate)  config {prov['config_id']}  seed "
            f"{SEED_CORPUS}  n {N_CORPUS}  frame {len(pool)}"])
        manifest["corpus_stratum"] = {"frame": len(pool), "n": N_CORPUS,
                                      "seed": SEED_CORPUS,
                                      "sample_ids": [r["dramp_id"] for r in cpick]}

    with open(LOGS / "antibacterial_sheet_manifest.json", "w", encoding="utf-8") as fh:
        json.dump(stamped(manifest), fh, indent=2, ensure_ascii=False)

    print(f"explicit-term records (primary): {len(explicit):,}")
    print(f"frame: {len(frame_all)} -> {len(frame)} after excluding the labelled 166")
    print(f"sample: n={N}, seed {SEED}")
    print("\nRECONCILIATION")
    for k, v in recon.items():
        if isinstance(v, dict):
            print(f"  {k}:")
            for kk, vv in v.items():
                print(f"    {vv:>5}  {kk}")
        else:
            print(f"  {v:>5}  {k}")
    print(f"\nsheet    -> {sheet.relative_to(REPO_ROOT)}")


if __name__ == "__main__":
    main()
