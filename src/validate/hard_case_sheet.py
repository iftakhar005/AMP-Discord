"""Hard-case sheet: human labels where the parser makes a JUDGMENT.

Why the one-axis sheets were halted, and why this generalises
-------------------------------------------------------------
The antibacterial and antifungal sheets selected records whose Activity field
contains an explicit axis term, and the labelling instruction was that same
term test. Human-vs-parser agreement was fixed by the selection rule, so they
measure string-match execution, not precision; the same failure as the
pinned-definition kappa. Activity-field term extraction IS a string match. It is
auditable by code inspection and constructed test cases, and human labelling
adds nothing there. Human labels belong where the parser's verdict is not a
plain term match.

Strata (DRAMP primary; antibacterial and antifungal axes)
---------------------------------------------------------
  S1 negated_or_scoped   an Activity token that negates or scopes an axis term:
                         "Non-antimicrobial", "Antibacterial(membrane)",
                         "Anti-candidal", "Antiendotoxin(bacterial membranes)"
  S2 misspelled          the 41 primary records whose axis term is misspelled
                         and missed ("Anitifungal", "Antbacterial", "Antubacterial")
  S3 kingdom_mismatch    Activity names the axis with an EXPLICIT term, the
                         evidence lists organisms, none of that kingdom (bare
                         "Antimicrobial" is excluded: that is the definitional
                         broad/strict split, not an extraction judgment)
  S4 claim_elsewhere     the parser does NOT call the axis positive, but the
                         claim appears outside the Activity field: an on-axis
                         measured value in Target_Organism, or the axis named
                         in Comments or Title

Population sizes are computed and written to the manifest BEFORE drawing.
Allocation is equal (PER_STRATUM, or the whole stratum if smaller) so no
stratum is swamped. Records already labelled (the 166 sample, the 31-row human audit, and both halted
one-axis sheets) are excluded.

Each row gets TWO labels:
  label_activity_field  what the Activity field alone asserts about the axis
                        (scores the parser's extraction)
  label_record          what the record as a whole asserts (separates the
                        Activity-field claim from the record's evidence)
The header states that the parser may be wrong on any record.

Scoring (`score`) — never pooled
---------------------------------
Inclusion rates differ by stratum (S1 6/6, S2 20/41, S3 20/133, S4 20/229), so
pooling the rows over-weights S1 about 6x and under-weights S4 about 2x. Results
are reported PER STRATUM. A combined figure, when needed, is the stratified
estimate with expansion weights N_h/n_h and the stratified variance with a
finite-population correction; no plain Wilson interval is computed on the
pooled rows. Precision, a ratio (correct positives over parser positives), uses
the stratified ratio estimator with linearised variance.

    .venv\\Scripts\\python.exe -m src.validate.hard_case_sheet          (draw)
    .venv\\Scripts\\python.exe -m src.validate.hard_case_sheet score
"""

from __future__ import annotations

import csv
from pathlib import Path
import io
import json
import random
import re
import sys
from collections import defaultdict

import openpyxl

from ..conflict import dramp_terms
from ..conflict.dramp_evidence import axis_measurements, kingdoms, parse
from ..utils.config import REPO_ROOT, load_config, resolve_path
from ..utils.provenance import stamp, stamped
from .activity_term_misspellings import MISSPELLINGS

LOGS = resolve_path("logs")
RAW = resolve_path("raw")
SEED = 20261105
PER_STRATUM = 20
AXES = ("antibacterial", "antifungal")
SHEET = LOGS / "hard_case_sheet.csv"

AXIS_WORD = {"antibacterial": re.compile(r"anti-?bacterial|bactericid|anti-gram", re.I),
             "antifungal": re.compile(r"anti-?fungal|fungicid|candidacid|anti-?candid", re.I)}
SCOPED = re.compile(r"\(|anti-candid|antiendotoxin")
AXIS_STEM = {"antibacterial": re.compile(r"bacteri|gram|microb", re.I),
             "antifungal": re.compile(r"fung|candid|yeast", re.I)}
UNCAUGHT = {k: v for k, v in MISSPELLINGS.items() if k not in ("antimrobial", "not avaialble")}


def tokens(activity: str) -> list[str]:
    return [re.sub(r"\s+", " ", t.strip().lower()) for t in re.split(r"[,;]", activity)
            if t.strip()]


def strata_for(rec: dict) -> list[tuple[str, str, str]]:
    """(stratum, axis, why) memberships for one record."""
    out = []
    act, toks = rec["activity_raw"], tokens(rec["activity_raw"])
    states = dramp_terms.dramp_activity_states(act)
    entries = parse(rec["target_organism_raw"])
    for axis in AXES:
        # S1: negated or scoped axis token
        for t in toks:
            if not AXIS_STEM[axis].search(t):
                continue
            neg = any(t.startswith(p) for p in dramp_terms.NEG_PREFIXES)
            if (neg and axis == "antibacterial") or (SCOPED.search(t) and "，" not in t):
                out.append(("S1_negated_or_scoped", axis, t))
                break
        # S2: misspelled axis term the parser misses
        for t in toks:
            fix = UNCAUGHT.get(t)
            if fix and ((axis == "antibacterial" and fix in ("antibacterial", "anti-gram"))
                        or (axis == "antifungal" and fix == "antifungal")):
                out.append(("S2_misspelled", axis, t))
                break
        # S3: explicit claim, evidence only other kingdoms
        if (states.get(axis) == "positive"
                and not (axis == "antibacterial" and dramp_terms.bare_antimicrobial_only(act))
                and entries and axis not in kingdoms(entries)):
            out.append(("S3_kingdom_mismatch", axis,
                        "evidence kingdoms: " + ",".join(sorted(kingdoms(entries)))))
        # S4: claim outside the Activity field
        if states.get(axis) != "positive":
            vals = [m for m in axis_measurements(entries, axis) if m.kind == "value"]
            prose = AXIS_WORD[axis].search(rec["comments"] + " " + rec["title"])
            if vals:
                out.append(("S4_claim_elsewhere", axis, "on-axis measured value in Target_Organism"))
            elif prose:
                out.append(("S4_claim_elsewhere", axis, f"'{prose.group(0)}' in Comments/Title"))
    return out


def load_primary() -> list[dict]:
    cfg = load_config()["strata"]["dramp"]
    files = {"general": "general_amps.xlsx", "clinical": "clinical_amps.xlsx"}
    out = []
    for stratum in cfg["primary"]:
        wb = openpyxl.load_workbook(RAW / "dramp" / files[stratum], read_only=True)
        ws = wb[wb.sheetnames[0]]
        it = ws.iter_rows(values_only=True)
        h = list(next(it))
        ix = {c: h.index(c) for c in h if c}

        def col(row, name):
            return str(row[ix[name]]) if name in ix and row[ix[name]] is not None else ""

        for row in it:
            if not row[ix["DRAMP_ID"]] or not row[ix["Sequence"]]:
                continue
            out.append({"dramp_id": str(row[ix["DRAMP_ID"]]).strip(), "entry_type": stratum,
                        "sequence": col(row, "Sequence").strip(),
                        "activity_raw": col(row, "Activity"),
                        "target_organism_raw": col(row, "Target_Organism"),
                        "comments": col(row, "Comments"), "title": col(row, "Title")})
        wb.close()
    return out


def already_labelled() -> set[str]:
    ids = {r["dramp_id"] for r in json.loads(
        (LOGS / "dramp_gold_blank.json").read_text(encoding="utf-8"))["records"]}
    audit = LOGS / "dramp_audit_manifest.json"
    if audit.exists():
        m = json.loads(audit.read_text(encoding="utf-8"))
        ids |= set(m["selection"]) | set(m["enumeration_extra"]["ids"])
    for axis in ("antibacterial", "antifungal"):
        p = LOGS / f"{axis}_sheet_manifest.json"
        if p.exists():
            ids |= set(json.loads(p.read_text(encoding="utf-8"))["sample_ids"])
    return ids


HEADER = [
    "# DRAMP HARD-CASE label sheet",
    "#",
    "# THE PARSER MAY BE WRONG ON ANY RECORD. These records were chosen because",
    "# reading them takes judgment: a negated or qualified activity term, a",
    "# misspelled term, evidence that does not match the claimed activity, or a",
    "# claim made outside the Activity field. Do not assume any field is right.",
    "# The parser's verdict is not shown.",
    "#",
    "# Each row names ONE axis (antibacterial or antifungal). Give two labels:",
    "#",
    "#   label_activity_field  what the Activity field ALONE asserts about that",
    "#                         axis: positive | negative | unlabelled",
    "#   label_record          what the record AS A WHOLE asserts (Activity,",
    "#                         Target_Organism, Comments, Title):",
    "#                         positive | negative | unlabelled | conflicting",
    "#                         'conflicting' = the record's fields contradict",
    "#                         each other on this axis",
    "#",
    "# Fungi and yeasts (Candida, Aspergillus, ...) are the antifungal axis;",
    "# bacteria are the antibacterial axis. A '>X' measurement means no activity",
    "# was seen up to X. Use `note` for anything that needed a judgment call.",
]
COLS = ["idx", "dramp_id", "axis", "label_activity_field", "label_record", "note",
        "activity_raw", "target_organism_raw", "comments", "title", "sequence"]


def main() -> None:
    if SHEET.exists() and "--force" not in sys.argv:
        raise SystemExit(f"{SHEET.relative_to(REPO_ROOT)} exists; use --force to redraw")
    skip = already_labelled()
    records = {r["dramp_id"]: r for r in load_primary()}
    pop: dict[str, list] = defaultdict(list)
    excluded = defaultdict(int)
    for rid, rec in records.items():
        for stratum, axis, why in strata_for(rec):
            if rid in skip:
                excluded[stratum] += 1
                continue
            pop[stratum].append((rid, axis, why))

    sizes = {s: {"population": len(v) + excluded[s], "excluded_already_labelled": excluded[s],
                 "eligible": len(v),
                 "by_axis": {a: sum(1 for x in v if x[1] == a) for a in AXES}}
             for s, v in sorted(pop.items())}
    print("POPULATION SIZES (recorded before drawing)")
    for s, v in sizes.items():
        print(f"  {s:<22} population {v['population']:>5}  excluded {v['excluded_already_labelled']:>3}"
              f"  eligible {v['eligible']:>5}  {v['by_axis']}")

    rng = random.Random(SEED)
    picked, seen = [], set()
    for s in sorted(pop):
        pool = sorted(pop[s])
        rng.shuffle(pool)
        n = 0
        for rid, axis, why in pool:
            if n >= PER_STRATUM:
                break
            if (rid, axis) in seen:     # one row per record and axis
                continue
            seen.add((rid, axis))
            picked.append((s, rid, axis, why))
            n += 1
        sizes[s]["sampled"] = n
    rng.shuffle(picked)

    prov = stamp()
    with open(SHEET, "w", encoding="utf-8-sig", newline="") as fh:
        for line in HEADER + ["#", f"# config {prov['config_id']}  seed {SEED}  rows {len(picked)}"]:
            fh.write(line + "\n")
        w = csv.DictWriter(fh, fieldnames=COLS, quoting=csv.QUOTE_ALL)
        w.writeheader()
        for i, (s, rid, axis, why) in enumerate(picked, start=1):
            r = records[rid]
            w.writerow({"idx": i, "dramp_id": rid, "axis": axis, "label_activity_field": "",
                        "label_record": "", "note": "", "activity_raw": r["activity_raw"],
                        "target_organism_raw": r["target_organism_raw"],
                        "comments": r["comments"], "title": r["title"],
                        "sequence": r["sequence"]})
    with open(LOGS / "hard_case_manifest.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({
            "seed": SEED, "per_stratum": PER_STRATUM,
            "allocation": "equal per stratum, whole stratum if smaller",
            "population_sizes_before_draw": sizes,
            "rows": [{"idx": i, "stratum": s, "dramp_id": rid, "axis": axis,
                      "why": why,
                      "parser_activity_state": dramp_terms.dramp_activity_states(
                          records[rid]["activity_raw"]).get(axis, "unlabelled")}
                     for i, (s, rid, axis, why) in enumerate(picked, start=1)],
            "parser_verdict_withheld_from_sheet": True,
        }), fh, indent=2, ensure_ascii=False)
    print(f"\nsampled per stratum: { {s: v['sampled'] for s, v in sizes.items()} }")
    print(f"rows: {len(picked)}  sheet -> {SHEET.relative_to(REPO_ROOT)}")


HUMAN = LOGS / "hard_case_human.csv"


def _wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    import math
    if n == 0:
        return (0.0, 1.0)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = (z / d) * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (max(0.0, c - h), min(1.0, c + h))


def stratified_proportion(strata: dict) -> dict:
    """p_st = sum W_h p_h, W_h = N_h / N; var with FPC (1 - n_h/N_h)."""
    import math
    N = sum(v["N"] for v in strata.values())
    p = var = 0.0
    for v in strata.values():
        if v["n"] == 0:
            continue
        w, ph = v["N"] / N, v["k"] / v["n"]
        p += w * ph
        if v["n"] > 1:
            var += w * w * (1 - v["n"] / v["N"]) * ph * (1 - ph) / (v["n"] - 1)
    se = math.sqrt(var)
    return {"estimate": p, "se": se, "ci95_normal": [max(0.0, p - 1.96 * se),
                                                    min(1.0, p + 1.96 * se)]}


def stratified_ratio(units: dict) -> dict | None:
    """Ratio R = sum_h (N_h/n_h) sum y / sum_h (N_h/n_h) sum x, linearised var."""
    import math
    Y = X = 0.0
    for v in units.values():
        w = v["N"] / v["n"] if v["n"] else 0.0
        Y += w * sum(y for y, _ in v["pairs"])
        X += w * sum(x for _, x in v["pairs"])
    if X == 0:
        return None
    R = Y / X
    var = 0.0
    for v in units.values():
        n, N = v["n"], v["N"]
        if n < 2:
            continue
        e = [y - R * x for y, x in v["pairs"]]
        m = sum(e) / n
        s2 = sum((x - m) ** 2 for x in e) / (n - 1)
        var += N * N * (1 - n / N) * s2 / n
    se = math.sqrt(var) / X
    return {"estimate": R, "se": se,
            "ci95_normal": [max(0.0, R - 1.96 * se), min(1.0, R + 1.96 * se)]}


MODEL_DIR = REPO_ROOT / "data" / "external" / "hard_case_labels"
ADJ_SHEET = LOGS / "hard_case_adjudication_sheet.csv"
ADJ_HUMAN = LOGS / "hard_case_adjudication_human.csv"
FINAL = LOGS / "hard_case_final_labels.csv"
LABEL_COLS = ("label_activity_field", "label_record")
PROVENANCE_MODELS = "model consensus with human adjudication of disagreements"


def _read(path: Path) -> list[dict]:
    with open(path, encoding="utf-8-sig") as fh:
        body = "".join(l for l in fh if not l.startswith("#"))
    return list(csv.DictReader(io.StringIO(body)))


def consensus() -> None:
    """n model runs -> unanimous labels; disagreements -> human adjudication.

    Every run in data/external/hard_case_labels/ is read. A row is final when
    all runs give the same label_activity_field AND label_record. Otherwise
    the row goes to a blank adjudication sheet (no model labels shown). When
    logs/hard_case_adjudication_human.csv covers every disputed row, the final
    label file is written and scored under the provenance label "model
    consensus with human adjudication of disagreements", never as human
    ground truth.
    """
    runs = {f.stem: {r["idx"]: r for r in _read(f)} for f in sorted(MODEL_DIR.glob("*.csv"))}
    if len(runs) < 2:
        raise SystemExit(f"need >= 2 model runs in {MODEL_DIR}")
    sheet = {r["idx"]: r for r in _read(SHEET)}
    missing = {n: sorted(set(sheet) - set(r)) for n, r in runs.items() if set(sheet) - set(r)}
    if missing:
        raise SystemExit(f"runs missing rows: {missing}")
    final, disputed = {}, []
    for idx in sheet:
        labs = {tuple((runs[n][idx][c] or "").strip().lower() for c in LABEL_COLS) for n in runs}
        if len(labs) == 1:
            final[idx] = (*labs.pop(), "models")
        else:
            disputed.append(idx)
    print(f"{len(runs)} runs ({', '.join(runs)}): {len(final)} unanimous, {len(disputed)} disputed")
    if disputed and not ADJ_HUMAN.exists():
        with open(ADJ_SHEET, "w", encoding="utf-8-sig", newline="") as fh:
            fh.write("# HUMAN ADJUDICATION of disputed hard-case rows. Same rules as the sheet.\n")
            w = csv.DictWriter(fh, fieldnames=list(next(iter(sheet.values())).keys()),
                               quoting=csv.QUOTE_ALL)
            w.writeheader()
            for idx in disputed:
                w.writerow({**sheet[idx], "label_activity_field": "", "label_record": "", "note": ""})
        raise SystemExit(f"{len(disputed)} disputed rows -> {ADJ_SHEET.name}; "
                         f"fill and save as {ADJ_HUMAN.name}, then rerun")
    if disputed:
        human = {r["idx"]: r for r in _read(ADJ_HUMAN)}
        gap = sorted(set(disputed) - set(human))
        if gap:
            raise SystemExit(f"adjudication missing rows: {gap}")
        for idx in disputed:
            final[idx] = (*(human[idx][c].strip().lower() for c in LABEL_COLS), "human")
    with open(FINAL, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["idx", "dramp_id", "axis", *LABEL_COLS, "decided_by", "note"],
                           quoting=csv.QUOTE_ALL)
        w.writeheader()
        for idx, (a, r, by) in final.items():
            w.writerow({"idx": idx, "dramp_id": sheet[idx]["dramp_id"], "axis": sheet[idx]["axis"],
                        "label_activity_field": a, "label_record": r, "decided_by": by, "note": ""})
    score(FINAL, f"{PROVENANCE_MODELS} ({len(runs)} runs: {', '.join(runs)}; "
                 f"{len(disputed)} adjudicated)")


def score(path: Path = HUMAN, provenance: str = "human labels") -> None:
    manifest = json.loads((LOGS / "hard_case_manifest.json").read_text(encoding="utf-8"))
    sizes = manifest["population_sizes_before_draw"]
    meta = {r["idx"]: r for r in manifest["rows"]}
    rows = _read(path)
    print(f"label provenance: {provenance}")
    ok_a = {"positive", "negative", "unlabelled"}
    bad = [r["idx"] for r in rows
           if (r["label_activity_field"] or "").strip().lower() not in ok_a
           or (r["label_record"] or "").strip().lower() not in ok_a | {"conflicting"}]
    if bad:
        raise SystemExit(f"blank or invalid labels on rows {bad[:15]}")

    per = defaultdict(lambda: {"agree": 0, "n": 0, "tp": 0, "pp": 0, "pairs": [],
                               "record_differs": 0, "disagreements": []})
    for r in rows:
        m = meta[int(r["idx"])]
        st = per[m["stratum"]]
        parser = m["parser_activity_state"] if m["parser_activity_state"] != "absent" \
            else "unlabelled"
        lab = r["label_activity_field"].strip().lower()
        st["n"] += 1
        st["agree"] += parser == lab
        if parser == "positive":
            st["pp"] += 1
            st["tp"] += lab == "positive"
        st["pairs"].append((1 if (parser == "positive" and lab == "positive") else 0,
                            1 if parser == "positive" else 0))
        st["record_differs"] += lab != r["label_record"].strip().lower()
        if parser != lab:
            st["disagreements"].append({"dramp_id": r["dramp_id"], "axis": r["axis"],
                                        "parser": parser, "activity_field": lab,
                                        "record": r["label_record"].strip().lower(),
                                        "note": r.get("note", "")})

    print("=" * 78)
    print("HARD-CASE SHEET - per stratum (never pooled)")
    print("=" * 78)
    out, agree_units, prec_units = {}, {}, {}
    for s_ in sorted(per):
        v, N = per[s_], sizes[s_]["eligible"]
        lo, hi = _wilson(v["agree"], v["n"])
        plo, phi = _wilson(v["tp"], v["pp"]) if v["pp"] else (None, None)
        print(f"  {s_:<22} N={N:<4} n={v['n']:<3} weight N/n={N / v['n']:.2f}")
        print(f"    parser = Activity-field label : {v['agree']}/{v['n']}  "
              f"Wilson [{lo:.3f}, {hi:.3f}]")
        if v["pp"]:
            print(f"    precision (parser positives)  : {v['tp']}/{v['pp']}  "
                  f"Wilson [{plo:.3f}, {phi:.3f}]")
        print(f"    record label differs from Activity-field label: {v['record_differs']}")
        out[s_] = {"N": N, "n": v["n"], "agree": v["agree"], "agree_wilson95": [lo, hi],
                   "precision": {"tp": v["tp"], "parser_positive": v["pp"],
                                 "wilson95": [plo, phi]} if v["pp"] else None,
                   "record_differs_from_activity_field": v["record_differs"],
                   "disagreements": v["disagreements"]}
        agree_units[s_] = {"N": N, "n": v["n"], "k": v["agree"]}
        prec_units[s_] = {"N": N, "n": v["n"], "pairs": v["pairs"]}

    comb_a = stratified_proportion(agree_units)
    comb_p = stratified_ratio(prec_units)
    print("\n  COMBINED, stratified (weights N_h/n_h; normal CI with FPC):")
    print(f"    agreement  {comb_a['estimate']:.3f}  SE {comb_a['se']:.3f}  "
          f"CI [{comb_a['ci95_normal'][0]:.3f}, {comb_a['ci95_normal'][1]:.3f}]")
    if comb_p:
        print(f"    precision  {comb_p['estimate']:.3f}  SE {comb_p['se']:.3f}  "
              f"CI [{comb_p['ci95_normal'][0]:.3f}, {comb_p['ci95_normal'][1]:.3f}]  "
              "(ratio estimator, linearised)")
    print("  A hard-case figure is a LOWER bound on overall precision, not an")
    print("  estimate of it: hard cases are where errors concentrate by construction.")
    with open(resolve_path("tables") / "hard_case_scores.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({"label_provenance": provenance, "label_file": path.name,
                           "per_stratum": out,
                           "combined_stratified": {"agreement": comb_a, "precision": comb_p},
                           "pooled_rows_reported": False}), fh, indent=2, ensure_ascii=False)
    print("\n  report -> outputs/tables/hard_case_scores.json")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "draw"
    {"draw": main, "score": score, "consensus": consensus}[cmd]()
