"""Independent check of the ref-3 candidate token fixes, before they move the headline.

Every candidate fix in src/conflict/bounds.py was written and spot-checked on
examples chosen by the person who wrote it. That is the circularity this
project rules out everywhere else. These fixes change the headline rather than
describe it, so they are validated the same way the parser was: on a random
sample, labelled by the model runs against stated rules, never by the author.

    draw    Instrument every parser entry point that feeds the conflict table,
            collect each DISTINCT input once, and compute its verdict under:
              stock      ref-2 as frozen
              bound      bound-token fixes, error bars NOT stripped
              error_bar  ref-2 plus ONLY the "mean ± error" fix
            A flip is an input whose verdict differs from stock under a fix.
            Cells are (fix, source, flip direction). Direction is stratified
            because errors in opposite directions cancel in aggregate and
            still corrupt Type A. Up to PER_CELL distinct inputs per cell,
            simple random, seeded. Writes a blank sheet with the pinned bound
            rules and NO verdicts, plus a manifest and the error-bar line item.

    score   Read the model-run label files, take the unanimous label per item,
            and report agreement with the FIXED verdict per cell. A cell where
            every item is unanimous and agrees is ADMITTED. A cell with any
            disagreement or split is NOT discarded: its disputed items go to a
            human adjudication sheet. Discarding a demonstrably correct fix on
            one model error would leave a known-wrong parse in the headline.

    adjudicate  Read the human labels for the disputed items. Each item's final
            label is the human's where adjudicated, the unanimous model label
            otherwise. A cell is ADMITTED if every final label equals the fixed
            verdict, and REJECTED otherwise: a confirmed wrong verdict means the
            fix misparses inputs in that cell. A rejected fix that is then
            revised needs a fresh draw; re-scoring the same items would tune it
            on its own test set.

Inputs are sampled as distinct texts, not occurrences: the verdict is a
deterministic function of the text, so validating a distinct input validates
every occurrence of it. Occurrence counts are recorded so a weighted figure can
be given alongside.

    .venv\\Scripts\\python.exe -m src.validate.flip_validation draw
    .venv\\Scripts\\python.exe -m src.validate.flip_validation score
"""

from __future__ import annotations

import csv
import io
import json
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path

from ..conflict import axes, bounds, dramp_terms
from ..conflict import typed_conflicts as tc
from ..utils.config import REPO_ROOT, resolve_path
from ..utils.provenance import stamp, stamped

LOGS = resolve_path("logs")
OUT = resolve_path("tables")
SEED = 20261031
PER_CELL = 15
SHEET = LOGS / "flip_validation_sheet.csv"
MANIFEST = LOGS / "flip_validation_manifest.json"
LABEL_DIR = REPO_ROOT / "data" / "external" / "flip_labels"
ADJ_SHEET = LOGS / "flip_adjudication_sheet.csv"
ADJ_HUMAN = LOGS / "flip_adjudication_human.csv"
CLASSES = {"positive", "negative", "no_verdict"}

SOURCES = ("dbamp", "dbaasp_activity", "dbaasp_hemolysis", "dramp_hemolysis")


# --- verdict functions per source, under each configuration -------------------

def _v(x) -> str:
    """Collapse to the three label classes."""
    if x in (None, "unlabelled"):
        return "no_verdict"
    return str(x)


def _strip(x):
    return None if x is None else bounds.strip_error_bars(str(x))


def verdict(source: str, payload: dict, mode: str) -> str:
    bounds.STRIP_ERROR_BARS = True
    try:
        if source == "dbaasp_activity":
            c, n, u = payload["concentration"], payload["note"], payload["unit"]
            if mode == "stock":
                return _v(axes.activity_state(c, n, u))
            if mode == "error_bar":
                return _v(axes.activity_state(_strip(c), n, u))
            bounds.STRIP_ERROR_BARS = False
            return _v(bounds.activity_state(c, n, u))

        if source == "dbaasp_hemolysis":
            row = payload["row"]
            if mode == "stock":
                return _v(axes.hemolysis_state(row))
            if mode == "error_bar":
                return _v(axes.hemolysis_state({
                    **row, "concentration": _strip(row.get("concentration")),
                    "activityMeasureForLysisValue":
                        _strip(row.get("activityMeasureForLysisValue"))}))
            bounds.STRIP_ERROR_BARS = False
            return _v(bounds.hemolysis_state(row))

        if source == "dbamp":
            part = payload["segment"]
            if mode == "bound":
                bounds.STRIP_ERROR_BARS = False
                m, val, unit = bounds.parse_dbamp_measurement(part)
                state = bounds.activity_state
            else:
                text = part if mode == "stock" else _strip(part)
                m, val, unit = STOCK_PARSE(text)
                state = axes.activity_state
            if m is None:
                return "positive"            # a bare Targets listing
            return _v(state(val, None, unit))

        if source == "dramp_hemolysis":
            t = payload["text"]
            if mode == "stock":
                return _v(dramp_terms.dramp_hemolysis_state(t))
            if mode == "error_bar":
                return _v(dramp_terms.dramp_hemolysis_state(_strip(t)))
            bounds.STRIP_ERROR_BARS = False
            return _v(bounds.dramp_hemolysis_state(t))
    finally:
        bounds.STRIP_ERROR_BARS = True
    raise ValueError(source)


STOCK_PARSE = tc.parse_dbamp_measurement


# --- collect distinct inputs ---------------------------------------------------

def collect() -> dict[tuple, dict]:
    """Distinct inputs reaching each entry point, with occurrence counts."""
    seen: dict[tuple, dict] = {}
    current = {"src": None}
    stock = {n: getattr(tc, n) for n in ("activity_state", "hemolysis_state",
                                         "parse_dbamp_measurement",
                                         "dramp_hemolysis_state")}

    def add(source, key, payload):
        k = (source, key)
        if k not in seen:
            seen[k] = {"source": source, "payload": payload, "occurrences": 0}
        seen[k]["occurrences"] += 1

    def w_act(c, n, u=None):
        if current["src"] == "dbaasp":
            add("dbaasp_activity", (str(c), str(n), str(u)),
                {"concentration": c, "note": n, "unit": u})
        return stock["activity_state"](c, n, u)

    def w_hem(row):
        keep = {k: row.get(k) for k in ("concentration", "activityMeasureForLysisValue",
                                        "note")}
        add("dbaasp_hemolysis", tuple(str(v) for v in keep.values()), {"row": keep})
        return stock["hemolysis_state"](row)

    def w_parse(part):
        add("dbamp", (part,), {"segment": part})
        return stock["parse_dbamp_measurement"](part)

    def w_dh(text):
        add("dramp_hemolysis", (str(text),), {"text": text})
        return stock["dramp_hemolysis_state"](text)

    tc.activity_state, tc.hemolysis_state = w_act, w_hem
    tc.parse_dbamp_measurement, tc.dramp_hemolysis_state = w_parse, w_dh
    try:
        for s in ("dramp", "dbamp", "dbaasp"):
            current["src"] = s
            getattr(tc, f"assertions_{s}")()
    finally:
        for n, f in stock.items():
            setattr(tc, n, f)
    return seen


def display(source: str, payload: dict) -> str:
    if source == "dbaasp_activity":
        return (f"concentration: {payload['concentration']} | unit: {payload['unit']} "
                f"| note: {payload['note'] or ''}")
    if source == "dbaasp_hemolysis":
        r = payload["row"]
        return (f"dose tested: {r.get('concentration')} | lysis reading: "
                f"{r.get('activityMeasureForLysisValue')} | note: {r.get('note') or ''}")
    if source == "dbamp":
        return f"Targets segment: {payload['segment']}"
    return f"DRAMP Hemolytic_activity: {payload['text']}"


RULES = [
    "# Label each row against the PINNED rules below. Do not use outside knowledge.",
    "# Allowed values: positive | negative | no_verdict",
    "#",
    "# Mean ± error: read the MEAN. '84 ± 6.9%' is 84%, never 6.9%.",
    "# Unicode and full-width forms mean the same as ASCII: ≥ is >=, ≤ is <=.",
    "# The 4-unit floor: a '>X' bound is a negative only if X >= 4 µM or",
    "#   X >= 4 µg/ml. Below that, no_verdict. Any other unit, or none: negative.",
    "#",
    "# DBAASP ACTIVITY (concentration = an activity measurement such as an MIC)",
    "#   note says not active / no activity / inactive      -> negative",
    "#   '>X', '>=X', '≥X'                                   -> negative (floor)",
    "#   'not active up to X', 'inactive up to X'            -> negative (floor)",
    "#   '<X', '<=X', '≤X'                                   -> positive",
    "#   a number, a range, or mean ± error                  -> positive",
    "#   anything else or empty                              -> no_verdict",
    "#",
    "# dbAMP TARGETS SEGMENT",
    "#   Judge ONLY the FIRST parenthetical measurement, e.g. '(MIC=>64µg/ml)'.",
    "#   '=' is a separator: 'MIC=>64' means MIC >64, and 'MIC=<=1' means MIC <=1.",
    "#   The '=' may be missing: '(MIC > 100 μM)' is a measurement too.",
    "#   '(Not active up to X)' is a measurement.",
    "#   Apply the DBAASP ACTIVITY rules to that measurement.",
    "#   No parenthetical measurement at all -> positive (a bare listing).",
    "#",
    "# DBAASP HEMOLYSIS (dose = concentration tested; lysis reading = outcome)",
    "#   dose '>X' or '>=X' or '≥X'                         -> negative",
    "#   note says not active / no hemolysis / non-hemolytic -> negative",
    "#   lysis 0%                                            -> negative",
    "#   lysis >= 50% at a numeric dose or a '<X' dose       -> positive",
    "#   lysis above 0 and below 50%                         -> no_verdict",
    "#   no lysis reading                                    -> no_verdict",
    "#",
    "# DRAMP HEMOLYTIC_ACTIVITY (apply in this order; the first that applies wins)",
    "#   no hemolysis information found / not tested         -> no_verdict",
    "#   explicit denial (no / non- / not hemolytic)         -> negative",
    "#   'not active up to X'                                -> negative",
    "#   a '>X' or '>=X' or '≥X' bound anywhere              -> negative",
    "#   percentage readings: the HIGHEST one decides;",
    "#     0% -> negative, below 50% -> negative, >= 50% -> positive",
    "#   a sub-threshold endpoint (HC10, MHC10 = number)     -> negative",
    "#   a numeric HC50 / MHC / LC50 / IC50 / HD50 / EC50     -> positive",
    "#   words asserting hemolysis (strong/significant...)    -> positive",
    "#   otherwise                                           -> no_verdict",
    "#",
]


def draw() -> None:
    if SHEET.exists() and "--force" not in sys.argv:
        raise SystemExit(f"{SHEET.relative_to(REPO_ROOT)} exists; use --force to redraw")
    inputs = collect()
    cells: dict[tuple, list] = defaultdict(list)
    eb_line: dict[str, Counter] = defaultdict(Counter)
    eb_occ: dict[str, Counter] = defaultdict(Counter)
    for (source, key), item in inputs.items():
        s0 = verdict(source, item["payload"], "stock")
        for fix in ("bound", "error_bar"):
            s1 = verdict(source, item["payload"], fix)
            if s1 != s0:
                d = f"{s0}->{s1}"
                cells[(fix, source, d)].append((source, key, item, s0, s1))
                if fix == "error_bar":
                    eb_line[source][d] += 1
                    eb_occ[source][d] += item["occurrences"]

    rng = random.Random(SEED)
    rows, manifest_cells = [], {}
    for cell in sorted(cells):
        pool = sorted(cells[cell], key=lambda x: repr(x[1]))
        pick = rng.sample(pool, min(PER_CELL, len(pool)))
        manifest_cells["|".join(cell)] = {
            "distinct_inputs": len(pool),
            "occurrences": sum(x[2]["occurrences"] for x in pool),
            "sampled": len(pick)}
        for source, key, item, s0, s1 in pick:
            rows.append({"cell": "|".join(cell), "source": source,
                         "text": display(source, item["payload"]),
                         "stock": s0, "fixed": s1,
                         "occurrences": item["occurrences"]})

    # Shuffle so cell membership cannot be read off row order.
    rng.shuffle(rows)
    for i, r in enumerate(rows, start=1):
        r["item_id"] = f"F{i:03d}"

    prov = stamp()
    with open(SHEET, "w", encoding="utf-8-sig", newline="") as fh:
        fh.write(f"# FLIP VALIDATION SHEET  config {prov['config_id']}  seed {SEED}\n")
        fh.write(f"# config sha256 {prov['config_sha256']}\n#\n")
        for line in RULES:
            fh.write(line + "\n")
        w = csv.DictWriter(fh, fieldnames=["item_id", "source", "label", "note", "text"],
                           quoting=csv.QUOTE_ALL)
        w.writeheader()
        for r in sorted(rows, key=lambda r: r["item_id"]):
            w.writerow({"item_id": r["item_id"], "source": r["source"], "label": "",
                        "note": "", "text": r["text"]})

    with open(MANIFEST, "w", encoding="utf-8") as fh:
        json.dump(stamped({
            "seed": SEED, "per_cell": PER_CELL,
            "sampling_unit": "distinct input text within cell",
            "cells": manifest_cells,
            "items": {r["item_id"]: {k: r[k] for k in ("cell", "source", "stock",
                                                       "fixed", "occurrences")}
                      for r in rows},
            "verdicts_withheld_from_sheet": True,
        }), fh, indent=2, ensure_ascii=False)

    with open(OUT / "error_bar_scope.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({
            "fix": "read 'mean ± error' as the mean (ref-2 reads the error bar)",
            "measured_against": "ref-2 with ONLY this fix applied",
            "distinct_inputs_by_source_and_direction": {k: dict(v) for k, v in eb_line.items()},
            "occurrences_by_source_and_direction": {k: dict(v) for k, v in eb_occ.items()},
        }), fh, indent=2, ensure_ascii=False)

    print(f"distinct inputs collected: {len(inputs):,}")
    print("\ncells (fix | source | direction): distinct / occurrences / sampled")
    for c, v in manifest_cells.items():
        print(f"  {c:<58} {v['distinct_inputs']:>5} {v['occurrences']:>7} {v['sampled']:>4}")
    print(f"\nsheet rows: {len(rows)}")
    print("\nERROR-BAR LINE ITEM (ref-2 + error-bar fix only): distinct / occurrences")
    for src in sorted(eb_line):
        for d in sorted(eb_line[src]):
            print(f"  {src:<18} {d:<26} {eb_line[src][d]:>5} {eb_occ[src][d]:>7}")
    print(f"\nsheet    -> {SHEET.relative_to(REPO_ROOT)}")
    print(f"manifest -> {MANIFEST.relative_to(REPO_ROOT)}")
    print("line item -> outputs/tables/error_bar_scope.json")


# --- score ---------------------------------------------------------------------

def read_labels(path: Path) -> dict[str, str]:
    with open(path, encoding="utf-8-sig") as fh:
        body = "".join(l for l in fh if not l.startswith("#"))
    out = {}
    for r in csv.DictReader(io.StringIO(body)):
        v = (r.get("label") or "").strip().lower().replace(" ", "_")
        if v not in CLASSES:
            raise SystemExit(f"{path.name}: {r.get('item_id')} has label {v!r}")
        out[r["item_id"]] = v
    return out


def score() -> None:
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    runs = {p.stem: read_labels(p) for p in sorted(LABEL_DIR.glob("*.csv"))}
    if len(runs) < 2:
        raise SystemExit(f"need >= 2 model runs in {LABEL_DIR.relative_to(REPO_ROOT)}")
    items = manifest["items"]
    missing = {n: sorted(set(items) - set(r)) for n, r in runs.items() if set(items) - set(r)}
    if missing:
        raise SystemExit(f"runs missing items: {missing}")

    per_cell = defaultdict(lambda: {"n": 0, "agree_fixed": 0, "agree_stock": 0,
                                    "split": [], "disagree": []})
    for iid, it in items.items():
        labels = {n: r[iid] for n, r in runs.items()}
        c = per_cell[it["cell"]]
        if len(set(labels.values())) > 1:
            c["split"].append({"item_id": iid, **labels})
            continue
        lab = next(iter(labels.values()))
        c["n"] += 1
        c["agree_fixed"] += lab == it["fixed"]
        c["agree_stock"] += lab == it["stock"]
        if lab != it["fixed"]:
            c["disagree"].append({"item_id": iid, "models": lab, "fixed": it["fixed"],
                                  "stock": it["stock"]})

    print("=" * 78)
    print(f"FLIP VALIDATION - model consensus ({', '.join(runs)}) vs fixed verdict")
    print("=" * 78)
    result, disputed = {}, []
    for cell in sorted(per_cell):
        c = per_cell[cell]
        clean = not c["disagree"] and not c["split"]
        status = "ADMITTED" if clean else "TO ADJUDICATION"
        print(f"  {cell:<58} {c['agree_fixed']:>3}/{c['n']:<3} splits {len(c['split'])}"
              f"   {status}")
        for d in c["disagree"]:
            print(f"      {d}")
        disputed += [d["item_id"] for d in c["disagree"]] + [d["item_id"] for d in c["split"]]
        result[cell] = {**c, "status": status.lower().replace(" ", "_")}

    if disputed:
        write_adjudication_sheet(sorted(disputed))
        print(f"\n  {len(disputed)} disputed items -> {ADJ_SHEET.relative_to(REPO_ROOT)}")
        print("  for human adjudication; fill and save as "
              f"{ADJ_HUMAN.relative_to(REPO_ROOT)}, then run `adjudicate`")
    with open(OUT / "flip_validation.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({"runs": list(runs), "cells": result,
                           "disputed_items": sorted(disputed),
                           "final": not disputed}), fh, indent=2, ensure_ascii=False)
    print("\n  report -> outputs/tables/flip_validation.json")


def write_adjudication_sheet(item_ids: list[str]) -> None:
    """The disputed items, same text and rules, no model labels, no verdicts."""
    with open(SHEET, encoding="utf-8-sig") as fh:
        lines = fh.readlines()
    header = [l for l in lines if l.startswith("#")]
    body = "".join(l for l in lines if not l.startswith("#"))
    rows = {r["item_id"]: r for r in csv.DictReader(io.StringIO(body))}
    with open(ADJ_SHEET, "w", encoding="utf-8-sig", newline="") as fh:
        fh.write("# HUMAN ADJUDICATION of disputed flip-validation items\n")
        fh.writelines(header)
        w = csv.DictWriter(fh, fieldnames=["item_id", "source", "label", "note", "text"],
                           quoting=csv.QUOTE_ALL)
        w.writeheader()
        for iid in item_ids:
            r = rows[iid]
            w.writerow({"item_id": iid, "source": r["source"], "label": "", "note": "",
                        "text": r["text"]})


def adjudicate() -> None:
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    report = json.loads((OUT / "flip_validation.json").read_text(encoding="utf-8"))
    runs = {p.stem: read_labels(p) for p in sorted(LABEL_DIR.glob("*.csv"))}
    human = read_labels(ADJ_HUMAN)
    missing = set(report["disputed_items"]) - set(human)
    if missing:
        raise SystemExit(f"adjudication missing items: {sorted(missing)}")

    final = {}
    for iid, it in manifest["items"].items():
        if iid in human:
            final[iid] = ("human", human[iid])
        else:
            final[iid] = ("models", next(iter({r[iid] for r in runs.values()})))

    print("=" * 78)
    print("FLIP VALIDATION - after human adjudication of disputed items")
    print("=" * 78)
    cells = defaultdict(list)
    for iid, it in manifest["items"].items():
        cells[it["cell"]].append((iid, it, *final[iid]))
    out = {}
    for cell in sorted(cells):
        wrong = [{"item_id": i, "final": lab, "by": by, "fixed": it["fixed"],
                  "stock": it["stock"]}
                 for i, it, by, lab in cells[cell] if lab != it["fixed"]]
        n_adj = sum(1 for _, _, by, _ in cells[cell] if by == "human")
        status = "ADMITTED" if not wrong else "REJECTED"
        print(f"  {cell:<58} {len(cells[cell]) - len(wrong):>3}/{len(cells[cell]):<3} "
              f"adjudicated {n_adj}   {status}")
        for w_ in wrong:
            print(f"      {w_}")
        out[cell] = {"n": len(cells[cell]), "adjudicated": n_adj,
                     "status": status.lower(), "confirmed_wrong": wrong}
    with open(OUT / "flip_validation.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({**{k: v for k, v in report.items() if k != "provenance"},
                           "after_adjudication": out, "final": True}), fh, indent=2,
                  ensure_ascii=False)
    print("\n  report -> outputs/tables/flip_validation.json")


if __name__ == "__main__":
    {"draw": draw, "score": score, "adjudicate": adjudicate}[
        sys.argv[1] if len(sys.argv) > 1 else "draw"]()
