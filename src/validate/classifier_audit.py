"""Exhaustive audit of the organism / cell-type classifier. No sampling.

Four bugs were found one record at a time (MIC=> bounds, error bar before %,
the DBAASP non-bacterial genus leak, \\brbc\\b vs "RBCs"). The classifier is a
pure function of the target string, so every DISTINCT string the pipeline
classifies is enumerated here with the classifier's verdict, and written to a
reviewable table. Sampling is what let the four through.

Classifier pieces audited (all ref-2, unchanged):
  axes.target_axis(text)   -> antifungal | antiviral | antiparasitic |
                              mammalian | antibacterial (DEFAULT) | unknown
                              used on DBAASP activity species and on every
                              dbAMP Targets segment
  axes.ERYTHROCYTE         -> erythrocyte or not, on DBAASP cell names
                              (hemolysis rows)
  dramp_evidence._kingdom  -> kingdom of a DRAMP Target_Organism entry, from
                              the section header first, then target_axis
  organism.normalise       -> canonical name and rank (species / genus /
                              group / unresolved), used for organism matching

For each string: source, the string, how often it occurs, the verdict, WHICH
RULE produced it (a named pattern, or the default fall-through), and the
canonical/rank. For dbAMP the classifier sees the whole segment including its
measurement, so a name-level rollup flags any organism name whose verdict
changes with the measurement text attached to it.

Outputs:
  outputs/tables/classifier_audit_strings.csv   every distinct string
  outputs/tables/classifier_audit_summary.json  counts by source x verdict x rule

    .venv\\Scripts\\python.exe -m src.validate.classifier_audit
"""

from __future__ import annotations

import csv
import io
import json
import re
import zipfile
from collections import Counter, defaultdict

import openpyxl

from ..conflict import axes
from ..conflict.dramp_evidence import _HEADER, _REF, _SECTION_SPLIT, _ENTRY, _kingdom
from ..conflict.bounds import normalise as norm_tokens
from ..conflict.organism import normalise
from ..utils.config import load_config, resolve_path
from ..utils.provenance import stamped

RAW = resolve_path("raw")
OUT = resolve_path("tables")


def rule_fired(text: str) -> str:
    """Which branch of axes.target_axis produced the verdict."""
    if not text:
        return "empty"
    s = str(text)
    for name, pat in (("FUNGAL", axes.FUNGAL), ("VIRAL", axes.VIRAL),
                      ("PARASITIC", axes.PARASITIC), ("MAMMALIAN_CELL", axes.MAMMALIAN_CELL)):
        m = pat.search(s)
        if m:
            return f"{name}:{m.group(0).lower()}"
    return "DEFAULT->antibacterial"


def name_of(segment: str) -> str:
    """Organism name of a dbAMP segment: parentheticals removed."""
    s = re.sub(r"\([^()]*\)", " ", segment)
    s = re.sub(r"\([^()]*$", " ", s)          # an unclosed trailing bracket
    return re.sub(r"\s+", " ", s).strip(" .;,:")


def dbaasp_strings():
    species, cells = Counter(), Counter()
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
                species[str((a.get("targetSpecies") or {}).get("name") or "")] += 1
            for h in rec.get("hemoliticCytotoxicActivities") or []:
                cells[str((h.get("targetCell") or {}).get("name") or "")] += 1
    return species, cells


def dbamp_segments():
    with zipfile.ZipFile(RAW / "dbamp" / "dbAMP2024.zip") as zf:
        data = zf.read("dbAMP2024/dbAMP3_pepinfo.xlsx")
    wb = openpyxl.load_workbook(io.BytesIO(data), read_only=True)
    ws = wb[wb.sheetnames[0]]
    it = ws.iter_rows(values_only=True)
    h = list(next(it))
    i_t = h.index("Targets")
    seg = Counter()
    for row in it:
        for part in str(row[i_t] or "").split("&&"):
            if part.strip():
                seg[part] += 1      # exactly the string the pipeline classifies
    wb.close()
    return seg


def dramp_entries():
    cfg = load_config()["strata"]["dramp"]
    files = {"general": "general_amps.xlsx", "clinical": "clinical_amps.xlsx"}
    ent = Counter()
    for stratum in cfg["primary"]:
        wb = openpyxl.load_workbook(RAW / "dramp" / files[stratum], read_only=True)
        ws = wb[wb.sheetnames[0]]
        it = ws.iter_rows(values_only=True)
        h = list(next(it))
        if "Target_Organism" not in h:
            wb.close()
            continue
        i_t = h.index("Target_Organism")
        for row in it:
            text = _REF.sub(" ", norm_tokens(str(row[i_t] or "")))
            for section in _SECTION_SPLIT.split(text):
                section = section.strip().strip(".;")
                if not section:
                    continue
                hm = _HEADER.match(section)
                header, body = (hm.group(1).strip(), hm.group(2)) if hm else ("", section)
                for em in _ENTRY.finditer(body):
                    org = em.group(1).strip(" .;:")
                    if org:
                        ent[(header, org)] += 1
        wb.close()
    return ent


def main() -> None:
    rows = []
    summary = defaultdict(Counter)

    species, cells = dbaasp_strings()
    for s, n in species.items():
        o = normalise(s)
        v, r = axes.target_axis(s), rule_fired(s)
        rows.append(["dbaasp_species", "", s, n, v, r, o.canonical, o.rank])
        summary["dbaasp_species"][f"{v}|{r.split(':')[0]}"] += 1
    for s, n in cells.items():
        v = "erythrocyte" if axes.ERYTHROCYTE.search(s) else "other_cell"
        r = rule_fired(s)
        rows.append(["dbaasp_cell", "", s, n, v, r, "", ""])
        summary["dbaasp_cell"][f"{v}|{r.split(':')[0]}"] += 1

    seg = dbamp_segments()
    by_name = defaultdict(set)
    for s, n in seg.items():
        v, r = axes.target_axis(s), rule_fired(s)
        o = normalise(s)
        nm = name_of(s)
        by_name[nm].add(v)
        rows.append(["dbamp_segment", nm, s, n, v, r, o.canonical, o.rank])
        summary["dbamp_segment"][f"{v}|{r.split(':')[0]}"] += 1
    unstable = {nm: sorted(v) for nm, v in by_name.items() if len(v) > 1}

    for (header, org), n in dramp_entries().items():
        k, src = _kingdom(header, org)
        o = normalise(org)
        rows.append(["dramp_entry", header, org, n, k, f"{src}:{rule_fired(header + ' ' + org)}",
                     o.canonical, o.rank])
        summary["dramp_entry"][f"{k}|{src}"] += 1

    with open(OUT / "classifier_audit_strings.csv", "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["source", "context", "string", "occurrences", "verdict", "rule",
                    "canonical", "rank"])
        w.writerows(sorted(rows, key=lambda r: (r[0], -r[3])))

    print("=" * 78)
    print("CLASSIFIER AUDIT - every distinct target string (ref-2 classifier)")
    print("=" * 78)
    for src, c in summary.items():
        print(f"\n  {src}: {sum(c.values()):,} distinct strings")
        for k, v in c.most_common():
            print(f"    {v:>7,}  {k}")
    print(f"\n  dbAMP organism names whose verdict changes with the measurement text: "
          f"{len(unstable):,}")
    with open(OUT / "classifier_audit_summary.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({
            "distinct_strings": {s: sum(c.values()) for s, c in summary.items()},
            "by_source_verdict_rule": {s: dict(c) for s, c in summary.items()},
            "dbamp_names_with_unstable_verdict": dict(list(unstable.items())[:200]),
            "dbamp_names_with_unstable_verdict_count": len(unstable),
        }), fh, indent=2, ensure_ascii=False)
    print("  -> outputs/tables/classifier_audit_strings.csv, classifier_audit_summary.json")


if __name__ == "__main__":
    main()
