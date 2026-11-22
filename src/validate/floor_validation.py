"""Supplementary sheet for the 4-unit floor clause, which the flip validation
never exercised.

The pinned rule: a ">X" bound is a negative only if X >= 4 uM or X >= 4 ug/ml;
below that, no_verdict; any other unit, or none, negative. In ref-1 and ref-2
the clause never ran (config key nested under the wrong parent;
floor_inertness.py), so every sub-floor bound counted as a negative. Before
ref-3 relies on the floor, labellers check it against the pinned rule.

    draw   distinct sub-floor bound inputs per source (DBAASP activity rows,
           dbAMP Targets measurements), plus at-or-above-floor bound controls
           so the sheet cannot be passed by answering no_verdict throughout.
           Seeded, simple random. Blank labels, no verdicts shown.
    score  model-run label files in data/external/floor_labels/, unanimous
           label per item, agreement with the floor-applied verdict.

    .venv\\Scripts\\python.exe -m src.validate.floor_validation draw
    .venv\\Scripts\\python.exe -m src.validate.floor_validation score
"""

from __future__ import annotations

import csv
import io
import json
import random
import sys
import zipfile
from collections import defaultdict

import openpyxl

from ..conflict import axes, bounds
from ..conflict import typed_conflicts as tc
from ..utils.config import REPO_ROOT, load_config, resolve_path
from ..utils.provenance import stamp, stamped
from .flip_validation import read_labels

LOGS = resolve_path("logs")
OUT = resolve_path("tables")
RAW = resolve_path("raw")
SEED = 20261117
N_SUB, N_CONTROL = 15, 5
SHEET = LOGS / "floor_validation_sheet.csv"
MANIFEST = LOGS / "floor_validation_manifest.json"
LABEL_DIR = REPO_ROOT / "data" / "external" / "floor_labels"
ADJ_SHEET = LOGS / "floor_adjudication_sheet.csv"
ADJ_HUMAN = LOGS / "floor_adjudication_human.csv"
INTENDED = load_config()["dramp_activity_terms"]["negative_assertion_min_concentration"]

# Items withdrawn from scoring, with the reason. A withdrawn item is not counted
# right or wrong: it is removed from its cell's denominator and listed.
NOT_CHECKED = {
    "L038": "concentration '>16-400 µg/ml' is a bound on a RANGE, not a single bound. "
            "The source is one DBAASP activity row (DBAASPN_17106, Haemophilus Influenzae, "
            "MIC), so it is not pooled across organisms, but our parser reads the first "
            "number (16) as the bound and the labellers were shown the raw string. The "
            "verdict is the same at either end (16 and 400 both clear the 4 µg/ml floor), "
            "and the same holds for all 6 rows of this form in DBAASP (0.017% of 35,339 "
            "'>X' rows: >128-256, >64-256, >8-1560, >16-400, >256-128 — the last written "
            "in reverse order). Withdrawn anyway: a verdict that depends on reading a "
            "range as one bound does not belong in a validation count.",
}

HEADER = """# FLOOR VALIDATION SHEET  config amp-discord-ref-2  seed {seed}
# Supplementary to the flip validation: bounds only.
#
# Label each row against the PINNED rules below. Do not use outside knowledge.
# Allowed values: positive | negative | no_verdict
#
# Unicode and full-width forms mean the same as ASCII: ≥ is >=, ≤ is <=.
# The 4-unit floor: a '>X' bound is a negative only if X >= 4 µM or
#   X >= 4 µg/ml. Below that, no_verdict. Any other unit, or none: negative.
#
# DBAASP ACTIVITY (concentration = an activity measurement such as an MIC)
#   note says not active / no activity / inactive      -> negative
#   '>X', '>=X', '≥X'                                   -> negative (floor)
#   'not active up to X', 'inactive up to X'            -> negative (floor)
#   '<X', '<=X', '≤X'                                   -> positive
#   a number, a range, or mean ± error                  -> positive
#   anything else or empty                              -> no_verdict
#
# dbAMP TARGETS SEGMENT
#   Judge ONLY the FIRST parenthetical measurement, e.g. '(MIC=>64µg/ml)'.
#   '=' is a separator: 'MIC=>64' means MIC >64, and 'MIC=<=1' means MIC <=1.
#   The '=' may be missing: '(MIC > 100 μM)' is a measurement too.
#   '(Not active up to X)' is a measurement.
#   Apply the DBAASP ACTIVITY rules to that measurement.
#   No parenthetical measurement at all -> positive (a bare listing).
#
"""


def read_floor_labels(path):
    """Model runs for this sheet came back in a different schema from the one the
    sheet asks for, so the mapping is written down rather than guessed.

    The sheet asks for `label` in {positive, negative, no_verdict}. All three runs
    answered a binary `negative_assertion` in {yes, no} with a `reason`:
        yes -> negative     the bound asserts absence (it clears the floor)
        no  -> no_verdict   the floor withholds the negative
    `no` is mapped to no_verdict, not to positive, because that is what the pinned
    rule does with a sub-floor bound. The binary schema cannot tell those two
    apart, so agreement on a sub-floor item confirms "not a negative assertion"
    and not the specific class; floor_validation.json records this.
    """
    with open(path, encoding="utf-8-sig") as fh:
        body = "".join(l for l in fh if not l.startswith("#"))
    rows = list(csv.DictReader(io.StringIO(body)))
    if rows and "negative_assertion" in rows[0]:
        out = {}
        for r in rows:
            v = (r.get("negative_assertion") or "").strip().lower()
            if v not in ("yes", "no"):
                raise SystemExit(f"{path.name}: {r.get('item_id')} has negative_assertion {v!r}")
            out[r["item_id"]] = "negative" if v == "yes" else "no_verdict"
        return out
    return read_labels(path)


def verdict(conc, note, unit, floor_on: bool):
    axes._NEG_FLOOR = dict(INTENDED) if floor_on else {}
    try:
        return bounds.activity_state(conc, note, unit)
    finally:
        axes._NEG_FLOOR = {}


def candidates() -> dict:
    """source -> {"sub": {text: info}, "control": {text: info}}"""
    bounds.STRIP_ERROR_BARS = True
    out = defaultdict(lambda: {"sub": {}, "control": {}})

    def add(source, text, conc, note, unit):
        on, off = verdict(conc, note, unit, True), verdict(conc, note, unit, False)
        if off != "negative":
            return
        kind = "sub" if on is None else "control"
        d = out[source][kind].setdefault(text, {"fixed": on or "no_verdict", "stock": off,
                                                 "occurrences": 0})
        d["occurrences"] += 1

    with open(RAW / "dbaasp" / "peptides_detail.jsonl", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue
            for a in rec.get("targetActivities") or []:
                if tc.target_axis((a.get("targetSpecies") or {}).get("name")) in ("mammalian", "unknown"):
                    continue
                conc = str(a.get("concentration") or "")
                if not bounds.clean(conc).strip().startswith(">") and "up to" not in conc.lower():
                    continue
                unit = (a.get("unit") or {}).get("name")
                note = str(a.get("note") or "")
                add("dbaasp_activity", f"concentration: {conc} | unit: {unit or ''} | note: {note}",
                    conc, note, unit)
    with zipfile.ZipFile(RAW / "dbamp" / "dbAMP2024.zip") as zf:
        data = zf.read("dbAMP2024/dbAMP3_pepinfo.xlsx")
    wb = openpyxl.load_workbook(io.BytesIO(data), read_only=True)
    it = wb[wb.sheetnames[0]].iter_rows(values_only=True)
    h = list(next(it))
    i_t = h.index("Targets")
    for row in it:
        for part in str(row[i_t] or "").split("&&"):
            if not part.strip() or tc.target_axis(part) in ("mammalian", "unknown"):
                continue
            measure, value, unit = bounds.parse_dbamp_measurement(part)
            if measure is None:
                continue
            add("dbamp", f"Targets segment: {part}", value, None, unit)
    wb.close()
    return out


def draw() -> None:
    if SHEET.exists() and "--force" not in sys.argv:
        raise SystemExit(f"{SHEET.name} exists; refusing to redraw (labels may be out)")
    rng = random.Random(SEED)
    pool = candidates()
    items, n = {}, 0
    rows = []
    for source in sorted(pool):
        for kind, k in (("sub", N_SUB), ("control", N_CONTROL)):
            texts = sorted(pool[source][kind])
            for text in rng.sample(texts, min(k, len(texts))):
                rows.append((source, kind, text, pool[source][kind][text]))
    rng.shuffle(rows)
    for source, kind, text, info in rows:
        n += 1
        iid = f"L{n:03d}"
        items[iid] = {"source": source, "stratum": kind, "text": text, **info}
    with open(SHEET, "w", encoding="utf-8-sig", newline="") as fh:
        fh.write(HEADER.format(seed=SEED))
        w = csv.DictWriter(fh, fieldnames=["item_id", "source", "label", "note", "text"],
                           quoting=csv.QUOTE_ALL)
        w.writeheader()
        for iid, it in items.items():
            w.writerow({"item_id": iid, "source": it["source"], "label": "", "note": "",
                        "text": it["text"]})
    population = {s: {k: len(v[k]) for k in ("sub", "control")} for s, v in pool.items()}
    MANIFEST.write_text(json.dumps({"provenance": stamp(), "seed": SEED,
                                    "population_distinct_texts": population,
                                    "items": items}, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"population (distinct texts): {population}")
    print(f"{len(items)} items -> {SHEET.relative_to(REPO_ROOT)}")


def score() -> None:
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    runs = {p.stem: read_floor_labels(p) for p in sorted(LABEL_DIR.glob("*.csv"))}
    if len(runs) < 2:
        raise SystemExit(f"need >= 2 model runs in {LABEL_DIR.relative_to(REPO_ROOT)}")
    res = defaultdict(lambda: {"n": 0, "agree_fixed": 0, "split": [], "disagree": [],
                               "not_checked": []})
    for iid, it in manifest["items"].items():
        labels = {k: r.get(iid) for k, r in runs.items()}
        cell = res[f"{it['source']}|{it['stratum']}"]
        if iid in NOT_CHECKED:
            cell["not_checked"].append({"item_id": iid, "reason": NOT_CHECKED[iid],
                                        "labels_as_returned": labels})
            continue
        if len(set(labels.values())) > 1:
            cell["split"].append({"item_id": iid, **labels})
            continue
        lab = next(iter(labels.values()))
        cell["n"] += 1
        cell["agree_fixed"] += lab == it["fixed"]
        if lab != it["fixed"]:
            cell["disagree"].append({"item_id": iid, "label": lab, "fixed": it["fixed"]})
    disputed = sorted({d["item_id"] for v in res.values() for d in v["split"] + v["disagree"]})
    for k, v in sorted(res.items()):
        print(f"  {k:<28} {v['agree_fixed']}/{v['n']}  splits {len(v['split'])}  "
              f"not_checked {len(v['not_checked'])}  {v['disagree']}")
    if disputed:
        # Same path as the flip validation: disputed items to a human, no model
        # labels and no verdicts shown; never discarded.
        with open(SHEET, encoding="utf-8-sig") as fh:
            lines = fh.readlines()
        header = [l for l in lines if l.startswith("#")]
        body = "".join(l for l in lines if not l.startswith("#"))
        rows = {r["item_id"]: r for r in csv.DictReader(io.StringIO(body))}
        with open(ADJ_SHEET, "w", encoding="utf-8-sig", newline="") as fh:
            fh.write("# HUMAN ADJUDICATION of disputed floor-validation items\n")
            fh.writelines(header)
            w = csv.DictWriter(fh, fieldnames=["item_id", "source", "label", "note", "text"],
                               quoting=csv.QUOTE_ALL)
            w.writeheader()
            for iid in disputed:
                w.writerow({"item_id": iid, "source": rows[iid]["source"], "label": "", "note": "",
                            "text": rows[iid]["text"]})
        print(f"  {len(disputed)} disputed -> {ADJ_SHEET.name}; fill as {ADJ_HUMAN.name}, then `adjudicate`")
    with open(OUT / "floor_validation.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({"runs": list(runs), "cells": dict(res), "disputed_items": disputed,
                           "label_provenance": "model consensus with human adjudication of disagreements",
                           "label_schema": "runs answered binary negative_assertion (yes/no), not the "
                                           "sheet's 3-class label; yes->negative, no->no_verdict "
                                           "(read_floor_labels)",
                           "what_agreement_covers": "that a bound is or is not a negative assertion, and "
                                                    "the extraction of its value and unit; NOT the choice "
                                                    "of 4 as the floor (see floor_sensitivity.json), and "
                                                    "NOT the >= boundary, which no item exercises",
                           "final": not disputed}), fh, indent=2, ensure_ascii=False)


def adjudicate() -> None:
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    report = json.loads((OUT / "floor_validation.json").read_text(encoding="utf-8"))
    runs = {p.stem: read_floor_labels(p) for p in sorted(LABEL_DIR.glob("*.csv"))}
    human = read_floor_labels(ADJ_HUMAN)
    gap = set(report["disputed_items"]) - set(human)
    if gap:
        raise SystemExit(f"adjudication missing items: {sorted(gap)}")
    cells = defaultdict(lambda: {"n": 0, "wrong": [], "adjudicated": 0})
    for iid, it in manifest["items"].items():
        if iid in human:
            lab, by = human[iid], "human"
        else:
            lab, by = next(iter({r[iid] for r in runs.values()})), "models"
        c = cells[f"{it['source']}|{it['stratum']}"]
        c["n"] += 1
        c["adjudicated"] += by == "human"
        if lab != it["fixed"]:
            c["wrong"].append({"item_id": iid, "final": lab, "by": by, "fixed": it["fixed"]})
    out = {k: {**v, "status": "admitted" if not v["wrong"] else "rejected"} for k, v in cells.items()}
    for k, v in sorted(out.items()):
        print(f"  {k:<28} {v['n'] - len(v['wrong'])}/{v['n']}  adjudicated {v['adjudicated']}  {v['status']}")
    with open(OUT / "floor_validation.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({**{k: v for k, v in report.items() if k != "provenance"},
                           "after_adjudication": out, "final": True}), fh, indent=2, ensure_ascii=False)


if __name__ == "__main__":
    {"draw": draw, "score": score, "adjudicate": adjudicate}[sys.argv[1] if len(sys.argv) > 1 else "draw"]()
