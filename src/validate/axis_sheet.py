"""One-axis human sheets — HALTED 2026-10-30. The frames are circular.

Each frame selected records whose Activity field contains an explicit axis
term, and the labelling instruction was that same term test. Human-vs-parser
agreement was therefore fixed by construction: the sheets measure string-match
execution, not precision, and cannot bound anything. It is the same failure as
the pinned-definition kappa: a test whose answer is fixed by its own selection
rule.

    antibacterial  returned (80 rows, all positive). Kept ONLY as a weak check
                   against gross extraction failure in the trivial stratum, with
                   the circularity stated (`weak-check`). No Wilson bound is
                   quoted and nothing is fed to headline_correction.
    antifungal     cancelled unlabelled.

Human labelling now goes where the parser makes a judgment:
src/validate/hard_case_sheet.py. The text below describes the original design
and is kept as the record of what was halted.

Original design
---------------

The headline correction scales the Type A cells whose POSITIVE side is a DRAMP
free-text parse by the parser's precision on that axis. Precision must be
measured on the axis it corrects. Extrapolating antibacterial precision onto
antifungal cells would carry the strongest axis's figure onto the one with
demonstrated extraction failure (36 primary records lose their only antifungal
term to misspellings). So each corrected axis gets its own sheet:

    antibacterial  n=80, seed 20261101   566 Type A DRAMP(+) contradictions
    antifungal     n=60, seed 20261103   127 Type A DRAMP(+) contradictions

The 9 antiparasitic contradictions are not measured and are reported
uncorrected.

FRAME  DRAMP primary records that (a) the ref-2 parser calls POSITIVE on the
       axis from an explicit term in Activity (for antibacterial: an explicit
       antibacterial term, not negated and not the bare parent term, so the
       broad/strict question cannot arise), and (b) whose sequence carries at
       least one Type A contradiction with DRAMP on the positive side on that
       axis under the frozen ref-2 configuration. The 166 records already
       labelled are excluded, so the sample is held out.
SAMPLE simple random without replacement, seed recorded.

An optional corpus-wide stratum over all explicit-term records (`--corpus`) is
drawn separately and never pooled.

    .venv\\Scripts\\python.exe -m src.validate.axis_sheet draw --axis antifungal
    .venv\\Scripts\\python.exe -m src.validate.axis_sheet score --axis antifungal
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
import random
import re
from collections import Counter

import openpyxl

from ..conflict import typed_conflicts as tc
from ..conflict.dramp_terms import NEG_PREFIXES, OTHER_AXES, SPECIFIC
from ..utils.config import REPO_ROOT, load_config, resolve_path
from ..utils.provenance import stamp, stamped

LOGS = resolve_path("logs")
OUT = resolve_path("tables")
RAW = resolve_path("raw")

AXES = {
    "antibacterial": {"n": 80, "seed": 20261101, "seed_corpus": 20261102,
                      "terms": SPECIFIC, "negatable": True,
                      "meaning": "antibacterial activity",
                      "negative": "the peptide is NOT antibacterial",
                      "unlabelled": "antibacterial activity",
                      "explicit_note": ["an", "explicit antibacterial term, so the "
                                        "bare-'Antimicrobial' question does",
                                        "not arise."]},
    "antifungal": {"n": 60, "seed": 20261103, "seed_corpus": 20261104,
                   "terms": OTHER_AXES["antifungal"], "negatable": False,
                   "meaning": "antifungal activity (against fungi or yeasts, e.g. Candida)",
                   "negative": "the peptide is NOT antifungal",
                   "unlabelled": "antifungal activity",
                   "explicit_note": ["an", "antifungal term (Antifungal, Candidacidal or "
                                     "Antiyeast).", ""]},
}
COLS_TMPL = ["idx", "dramp_id", "label_{axis}", "note", "activity_raw",
             "target_organism_raw", "sequence"]


def explicit_records(axis: str) -> list[dict]:
    spec = AXES[axis]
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
            if spec["negatable"] and any(t.startswith(p) for t in terms for p in NEG_PREFIXES):
                continue
            if any(s in t for t in terms for s in spec["terms"]):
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


def guidance(axis: str) -> list[str]:
    spec = AXES[axis]
    return [
        f"# DRAMP {axis} label sheet - ONE AXIS",
        f"# Fill label_{axis} for every row: positive | negative | unlabelled",
        "#",
        f"#   positive   = this DRAMP record asserts {spec['meaning']}",
        f"#   negative   = it asserts {spec['negative']}",
        f"#   unlabelled = it says nothing about {spec['unlabelled']}",
        "#",
        "# Read the Activity field (and the target organisms if it helps).",
        "# Every record here was selected because its Activity field contains "
        + spec["explicit_note"][0],
        f"# {spec['explicit_note'][1]}",
        f"# {spec['explicit_note'][2]} The parser's verdict is not shown.".replace("#  ", "# "),
        "# Record anything that looks wrong or surprising in `note`.",
    ]


def write_sheet(path, axis, rows, header_lines) -> None:
    cols = [c.format(axis=axis) for c in COLS_TMPL]
    with open(path, "w", encoding="utf-8-sig", newline="") as fh:
        for line in header_lines:
            fh.write(line + "\n")
        w = csv.DictWriter(fh, fieldnames=cols, quoting=csv.QUOTE_ALL)
        w.writeheader()
        for i, r in enumerate(rows, start=1):
            w.writerow({"idx": i, "dramp_id": r["dramp_id"], f"label_{axis}": "",
                        "note": "", "activity_raw": r["activity_raw"],
                        "target_organism_raw": r["target_organism_raw"],
                        "sequence": r["sequence"]})


def draw(axis: str, force: bool, corpus: bool) -> None:
    if not force:
        raise SystemExit(f"{axis} sheet {HALTED[axis]}; redraw only with --force "
                         "to reproduce the halted sheet")
    spec = AXES[axis]
    sheet = LOGS / f"{axis}_sheet.csv"
    if sheet.exists() and not force:
        raise SystemExit(f"{sheet.relative_to(REPO_ROOT)} exists; use --force to redraw")

    labelled = {r["dramp_id"] for r in json.loads(
        (LOGS / "dramp_gold_blank.json").read_text(encoding="utf-8"))["records"]}
    explicit = explicit_records(axis)
    type_a = type_a_conflicts()

    cells = Counter((c.positive_db, c.negative_db, c.activity) for c in type_a)
    dramp_pos = {k: v for k, v in cells.items() if k[0] == "dramp"}
    on_axis = [c for c in type_a if c.positive_db == "dramp" and c.activity == axis]
    per_seq = Counter(c.sequence for c in on_axis)

    frame_all = [r for r in explicit if r["sequence"] in per_seq]
    frame = sorted((r for r in frame_all if r["dramp_id"] not in labelled),
                   key=lambda r: r["dramp_id"])
    pick = sorted(random.Random(spec["seed"]).sample(frame, min(spec["n"], len(frame))),
                  key=lambda r: r["dramp_id"])

    explicit_seqs = {r["sequence"] for r in explicit}
    covered = sum(v for s, v in per_seq.items() if s in explicit_seqs)
    recon = {
        "type_a_total_ref2": len(type_a),
        "type_a_dramp_positive_by_negative_db_and_activity": {
            f"dramp(+) vs {n}(-) | {a}": v for (p, n, a), v in sorted(dramp_pos.items())},
        f"dramp_positive_{axis}_any_negative_db": len(on_axis),
        f"{axis}_on_sequences_with_an_explicit_term_record": covered,
        f"{axis}_on_sequences_without_one": len(on_axis) - covered,
    }

    prov = stamp()
    write_sheet(sheet, axis, pick, guidance(axis) + [
        "#",
        f"# config {prov['config_id']}  seed {spec['seed']}  n {len(pick)}  frame {len(frame)}",
        f"# config sha256 {prov['config_sha256']}",
    ])
    manifest = {
        "axis": axis,
        "frame_definition": (f"DRAMP primary, ref-2 parser {axis}-positive from an "
                             f"explicit term, sequence carries >=1 Type A DRAMP(+) "
                             f"{axis} contradiction under ref-2, excluding the 166 "
                             f"already-labelled records"),
        "explicit_term_records_primary": len(explicit),
        "frame_before_exclusion": len(frame_all),
        "excluded_already_labelled": len(frame_all) - len(frame),
        "frame": len(frame),
        "n": len(pick), "seed": spec["seed"],
        "design": "simple random sample without replacement",
        "sample_ids": [r["dramp_id"] for r in pick],
        "reconciliation": recon,
        "corpus_stratum": "optional, separate, never pooled (run with --corpus)",
    }
    if corpus:
        chosen = set(manifest["sample_ids"])
        pool = sorted((r for r in explicit if r["dramp_id"] not in labelled
                       and r["dramp_id"] not in chosen), key=lambda r: r["dramp_id"])
        cpick = sorted(random.Random(spec["seed_corpus"]).sample(pool, spec["n"]),
                       key=lambda r: r["dramp_id"])
        write_sheet(LOGS / f"{axis}_sheet_corpus.csv", axis, cpick, guidance(axis) + [
            "#", f"# CORPUS STRATUM (separate)  config {prov['config_id']}  seed "
            f"{spec['seed_corpus']}  n {spec['n']}  frame {len(pool)}"])
        manifest["corpus_stratum"] = {"frame": len(pool), "n": spec["n"],
                                      "seed": spec["seed_corpus"],
                                      "sample_ids": [r["dramp_id"] for r in cpick]}

    with open(LOGS / f"{axis}_sheet_manifest.json", "w", encoding="utf-8") as fh:
        json.dump(stamped(manifest), fh, indent=2, ensure_ascii=False)

    print(f"{axis}: explicit-term records (primary) {len(explicit):,}")
    print(f"frame: {len(frame_all)} -> {len(frame)} after excluding the labelled 166")
    print(f"sample: n={len(pick)}, seed {spec['seed']}")
    for k, v in recon.items():
        if isinstance(v, dict):
            print(f"  {k}:")
            for kk, vv in v.items():
                print(f"    {vv:>5}  {kk}")
        else:
            print(f"  {v:>5}  {k}")
    print(f"sheet -> {sheet.relative_to(REPO_ROOT)}")


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    if n == 0:
        return (0.0, 1.0)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = (z / d) * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (max(0.0, c - h), min(1.0, c + h))


HALTED = {"antibacterial": "halted: circular frame; weak check only",
          "antifungal": "cancelled unlabelled: circular frame"}


def weak_check(axis: str) -> None:
    """Report a returned sheet as a weak check, with no interval."""
    path = LOGS / f"{axis}_sheet_human.csv"
    with open(path, encoding="utf-8-sig") as fh:
        body = "".join(l for l in fh if not l.startswith("#"))
    rows = list(csv.DictReader(io.StringIO(body)))
    labels = Counter((r.get(f"label_{axis}") or "").strip().lower() or "blank" for r in rows)
    print(f"{axis} weak check: {dict(labels)} over {len(rows)} rows (as returned)")
    with open(OUT / f"{axis}_sheet_weak_check.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({
            "axis": axis, "status": HALTED[axis], "rows": len(rows),
            "labels_as_returned": dict(labels),
            "reading": ("weak check against gross extraction failure in the "
                        "trivial stratum only"),
            "circularity": ("records were selected because the Activity field "
                            "contains an explicit axis term, and the labelling "
                            "instruction was the same term test; agreement is "
                            "fixed by construction"),
            "interval": None,
            "feeds_headline_correction": False,
        }), fh, indent=2, ensure_ascii=False)


def score(axis: str) -> None:
    """Parser positive precision on the axis, from the returned human sheet."""
    raise SystemExit(f"{axis} sheet {HALTED[axis]}; no precision is scored from it. "
                     "Use `weak-check` for the returned antibacterial sheet.")
    path = LOGS / f"{axis}_sheet_human.csv"
    if not path.exists():
        raise SystemExit(f"missing {path.relative_to(REPO_ROOT)}")
    with open(path, encoding="utf-8-sig") as fh:
        body = "".join(l for l in fh if not l.startswith("#"))
    rows = list(csv.DictReader(io.StringIO(body)))
    labels = [(r["dramp_id"], (r.get(f"label_{axis}") or "").strip().lower()) for r in rows]
    bad = [x for x in labels if x[1] not in {"positive", "negative", "unlabelled"}]
    if bad:
        raise SystemExit(f"blank or invalid labels: {bad[:10]}")
    k = sum(1 for _, v in labels if v == "positive")
    lo, hi = wilson(k, len(labels))
    print(f"{axis}: parser-positive confirmed {k}/{len(labels)}  "
          f"precision {k / len(labels):.3f}  95% Wilson [{lo:.3f}, {hi:.3f}]")
    with open(OUT / f"{axis}_precision.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({
            "axis": axis, "ground_truth_kind": "human", "sheet": path.name,
            "n": len(labels), "confirmed_positive": k, "precision": k / len(labels),
            "wilson95": [lo, hi],
            "not_confirmed": [{"dramp_id": i, "label": v} for i, v in labels if v != "positive"],
        }), fh, indent=2, ensure_ascii=False)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["draw", "score", "weak-check"])
    ap.add_argument("--axis", required=True, choices=sorted(AXES))
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--corpus", action="store_true")
    a = ap.parse_args()
    {"draw": lambda: draw(a.axis, a.force, a.corpus), "score": lambda: score(a.axis),
     "weak-check": lambda: weak_check(a.axis)}[a.mode]()
