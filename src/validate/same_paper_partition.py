"""Type A cells whose two sides cite the same article: what did that article report?

Population: Type A cells of the headline configuration ((b2) removed), where
the positive and the negative side both carry a PubMed ID and share one.
Only DRAMP and DBAASP assertions carry PMIDs, so every such cell pairs those
two. Join key: (sequence, shared PMID, organism), the organism matched with
headline_split.org_match against the cell's matched organism.

For each cell, everything that article contributes for that peptide and that
organism is collected:
  DBAASP  rows of the same sequence citing the PMID, each with its strain
          string and recorded conditions (medium, pH, ionic strength, salt
          type, inoculum)
  DRAMP   Target_Organism entries for the organism in records of the same
          sequence citing the PMID (an entry's text carries the strain and any
          condition prefix, e.g. "In 20% TSB in PIL Escherichia coli")

  multiple_results  the article reports more than one strain or condition for
                    the organism: the databases may have selected different
                    results from one paper (condition-dependence at
                    cross-database level). Split into strain differs /
                    conditions only.
  single_result     one strain and one recorded condition. Split by DRAMP's own
                    entry for the organism: a value (the teams read one result
                    oppositely), a bound (both read it as inactive; DRAMP's
                    record-level label disagrees with both), or no reading (DRAMP's
                    label against DBAASP's result)
  not_located       the article's rows for the organism were not found

    .venv\\Scripts\\python.exe -m src.validate.same_paper_partition
"""

from __future__ import annotations

import json
import re
from collections import Counter, defaultdict

from ..conflict import typed_conflicts as tc
from ..conflict.dramp_evidence import parse
from ..utils.config import resolve_path
from ..utils.provenance import require_fixed_map, stamped
from .hard_case_sheet import load_primary
from .headline_split import org_match
from .silent_resolution import conditions
from .type_a_sensitivity import b2_checker, distinct_type_a

OUT = resolve_path("tables")
RAW = resolve_path("raw")


def dbaasp_rows() -> dict:
    """(sequence, pmid) -> [(species string, conditions, concentration)]."""
    out = defaultdict(list)
    with open(RAW / "dbaasp" / "peptides_detail.jsonl", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue
            seqs = [str(rec["sequence"]).strip()] if rec.get("sequence") else []
            seqs += [str(m["sequence"]).strip() for m in rec.get("monomers") or []
                     if m.get("sequence")]
            arts = [str((a.get("pubmed") or {}).get("pubmedId") or "").strip()
                    for a in rec.get("articles") or []]
            all_pm = {p for p in arts if p}
            for a in rec.get("targetActivities") or []:
                try:
                    i = int(str(a.get("reference")).strip()) - 1
                    pms = {arts[i]} if 0 <= i < len(arts) and arts[i] else all_pm
                except (TypeError, ValueError):
                    pms = all_pm
                sp = str((a.get("targetSpecies") or {}).get("name") or "").strip()
                row = (sp, conditions(a), str(a.get("concentration")))
                for s in seqs:
                    for pm in pms:
                        out[(s, pm)].append(row)
    return out


def dramp_pmids() -> dict:
    """DRAMP_ID -> PMIDs, primary strata, read the way assertions_dramp reads them."""
    import re
    import openpyxl
    from ..utils.config import load_config
    files = {"general": "general_amps.xlsx", "clinical": "clinical_amps.xlsx"}
    out = {}
    for stratum in load_config()["strata"]["dramp"]["primary"]:
        wb = openpyxl.load_workbook(RAW / "dramp" / files[stratum], read_only=True)
        it = wb[wb.sheetnames[0]].iter_rows(values_only=True)
        h = list(next(it))
        i_id, i_pm = h.index("DRAMP_ID"), h.index("Pubmed_ID")
        for row in it:
            if row[i_id]:
                out[str(row[i_id]).strip()] = set(re.findall(r"\d{6,9}", str(row[i_pm] or "")))
        wb.close()
    return out


def main() -> None:
    require_fixed_map(__name__)
    b2_ids = b2_checker()
    sources = {"dramp": tc.assertions_dramp(), "dbamp": tc.assertions_dbamp(),
               "dbaasp": tc.assertions_dbaasp()}
    cells = [c for c in distinct_type_a(sources) if b2_ids(c) is None]
    cited = [c for c in cells if c.positive_pmids and c.negative_pmids]
    shared = [c for c in cited if c.shared_pmid]

    db = dbaasp_rows()
    pmids = dramp_pmids()
    dramp = defaultdict(list)
    for rec in load_primary():
        for pm in pmids.get(rec["dramp_id"], ()):
            dramp[(rec["sequence"], pm)].append(rec)

    out, by_pair, examples = Counter(), Counter(), defaultdict(list)
    for c in shared:
        pms = set(c.positive_pmids) & set(c.negative_pmids)
        rows = {r for pm in pms for r in db.get((c.sequence, pm), [])
                if org_match(r[0], c.matched_organism)}
        entries = [e for pm in pms for rec in dramp.get((c.sequence, pm), [])
                   for e in parse(rec["target_organism_raw"])
                   if org_match(e.organism, c.matched_organism)]
        entry_texts = {(e.header, e.organism) for e in entries}
        # Multiplicity is judged WITHIN each source: one result recorded once
        # in DBAASP and once in DRAMP is still one result.
        db_results = {(r[0], r[1][:4]) for r in rows}
        db_strains = {r[0] for r in rows}
        # DRAMP's organism text can open with a condition ("In 20% TSB in PIL
        # Escherichia coli"); the strain is what follows the binomial's start.
        dr_strains = {re.sub(r"^.*?(?=[A-Z][a-z]+ [a-z]{3,})", "", o).strip()
                      for _, o in entry_texts}
        named = {x for x in db_strains | dr_strains if len(x.split()) > 2}
        if not rows and not entries:
            k = "not_located"
        elif len(db_results) > 1 or len(entry_texts) > 1:
            if len(named) > 1:
                k = "multiple_results|named_strains_differ"
            elif len(db_strains) > 1 or len(dr_strains) > 1:
                k = "multiple_results|named_vs_unnamed_strain_only"
            else:
                k = "multiple_results|conditions_only"
        else:
            # One strain and one recorded condition. What does DRAMP's own
            # entry for the organism say about that result?
            kinds = {m.kind for e in entries for m in e.measurements}
            k = ("single_result|opposite_readings:dramp_value_vs_dbaasp_negative"
                 if "value" in kinds else
                 "single_result|same_reading:dramp_entry_also_inactive_label_positive"
                 if "bound" in kinds else
                 "single_result|no_dramp_reading:dramp_label_vs_dbaasp_result")
            # DBAASP may itself hold a value and a negative under that one
            # strain and recorded condition: two numbers the record cannot tell apart.
            states = {"neg" if r[2].strip().startswith(">") or r[2].strip().upper() == "NA"
                      else "val" for r in rows}
            if states == {"neg", "val"}:
                out["single_result_where_dbaasp_holds_a_value_and_a_negative"] += 1
        out[k] += 1
        by_pair[f"{c.positive_db}(+) vs {c.negative_db}(-)|{k.split('|')[0]}"] += 1
        if len(examples[k]) < 6:
            examples[k].append({"pmids": sorted(pms), "axis": c.activity,
                                "organism": c.matched_organism,
                                "dbaasp_rows": sorted([[r[0], list(r[1]), r[2]] for r in rows])[:6],
                                "dramp_entries": sorted(f"{h} | {o}" for h, o in entry_texts)[:6]})
    summary = {"population": "Type A cells, headline configuration, (b2) removed",
               "type_a_cells": len(cells), "both_sides_cite_a_pmid": len(cited),
               "share_a_pmid": len(shared),
               "join_key": "(sequence, shared PMID, organism via org_match)",
               "partition": dict(out), "by_db_pair": dict(by_pair), "examples": dict(examples)}
    print(json.dumps({k: v for k, v in summary.items() if k != "examples"}, indent=1))
    with open(OUT / "same_paper_partition.json", "w", encoding="utf-8") as fh:
        json.dump(stamped(summary), fh, indent=2, ensure_ascii=False)
    print("-> same_paper_partition.json")


if __name__ == "__main__":
    main()
