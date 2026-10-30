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

    .venv\\Scripts\\python.exe -m src.validate.hard_case_sheet
"""

from __future__ import annotations

import csv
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


if __name__ == "__main__":
    main()
