"""Raw records behind the 616 same-study pairs that are identical on every recorded field.

Question: does DBAASP carry any field, note or reference text that distinguishes "the peptide
failed to inhibit" from "X was the highest concentration tested" for a `>X` MIC? For a seeded draw
of twenty pairs the full raw activity records, the peptide's own note field and the cited
article's metadata are written out verbatim; over all 616 pairs the free-text fields of the bound
record are scanned for wording that bears on the question. The ids come from
ladder_and_same_study.json (its `fully_matched_pairs`).

    .venv\\Scripts\\python.exe -m src.validate.same_study_raw_read
"""

from __future__ import annotations

import json
import re
from collections import Counter

import numpy as np

from ..utils.atomic import atomic_open
from ..utils.config import resolve_path
from ..utils.provenance import stamped

RAW = resolve_path("raw")
OUT = resolve_path("tables") / "ref3_orgmap"
SEED = 20261219
WORDS = {
    "tested_max": r"highest|maximum|max\.|upper limit|limit of|solubil|not (?:further )?tested|up to|no further|top concentration",
    "no_activity": r"no activity|inactive|not active|no inhibition|did not inhibit|failed|resistan",
    "bound_wording": r"greater than|exceed",
}


def main() -> None:
    src = json.loads((OUT / "ladder_and_same_study.json").read_text(encoding="utf-8"))
    fm = src["same_study_pairs"]["fully_matched_pairs"]
    need = {c[0] for p in fm for c in p["combos"]} | {c[2] for p in fm for c in p["combos"]}
    recs = {}
    with open(RAW / "dbaasp" / "peptides_detail.jsonl", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                r = json.loads(line)
            except json.JSONDecodeError:
                continue
            if r.get("dbaaspId") in need:
                recs[r["dbaaspId"]] = r

    def activity(pid, rid):
        for a in recs[pid].get("targetActivities") or []:
            if a.get("id") == rid:
                return a
        return None

    def article(pid, a):
        arts = recs[pid].get("articles") or []
        try:
            x = arts[int(str(a.get("reference")).strip()) - 1]
        except (TypeError, ValueError, IndexError):
            return None
        return {"title": x.get("title"), "journal": x.get("journal"), "year": x.get("year"),
                "pubmed": (x.get("pubmed") or {}).get("pubmedId"), "keys": sorted(x.keys())}

    # free-text fields scanned over all 616 pairs (bound record and value record)
    text_fields = ("note",)
    hits = {k: Counter() for k in WORDS}
    nonempty = Counter()
    field_inventory = Counter()
    for p in fm:
        pid_b, rid_b, pid_v, rid_v = p["combos"][0]
        for role, pid, rid in (("bound", pid_b, rid_b), ("value", pid_v, rid_v)):
            a = activity(pid, rid)
            field_inventory.update(k for k, v in a.items() if v not in (None, "", []))
            txt = " ".join(str(a.get(f) or "") for f in text_fields) + " " + str(recs[pid].get("noteReference") or "")
            nonempty[role] += bool(txt.strip())
            for k, rx in WORDS.items():
                if re.search(rx, txt, re.I):
                    hits[k][role] += 1

    # do the two DBAASP entries describe the same molecule? compare the structure-bearing fields
    STRUCT = ("nTerminus", "cTerminus", "unusualAminoAcids", "intrachainBonds", "interchainBonds",
              "coordinationBonds", "monomers", "smiles", "synthesisType", "complexity")
    rel = Counter()
    differing = Counter()
    for p in fm:
        pid_b, _, pid_v, _ = p["combos"][0]
        if pid_b == pid_v:
            rel["same_entry"] += 1
            continue
        d = [f for f in STRUCT if json.dumps(recs[pid_b].get(f), sort_keys=True, default=str)
             != json.dumps(recs[pid_v].get(f), sort_keys=True, default=str)]
        rel["different_entry_structure_fields_differ" if d else "different_entry_structure_fields_identical"] += 1
        if [f for f in d if f != "smiles"]:
            rel["different_entry_a_non_smiles_structure_field_differs"] += 1
        differing.update(d)
        if recs[pid_b].get("name") != recs[pid_v].get("name"):
            rel["different_entry_names_differ"] += 1
    rng = np.random.default_rng(SEED)
    pick = sorted(rng.choice(len(fm), size=20, replace=False))
    sample = []
    for i in pick:
        p = fm[i]
        pid_b, rid_b, pid_v, rid_v = p["combos"][0]
        ab, av = activity(pid_b, rid_b), activity(pid_v, rid_v)
        sample.append({"pair": p["pair"], "n_combos": len(p["combos"]), "same_entry": pid_b == pid_v,
                       "bound_peptide": {"id": pid_b, "name": recs[pid_b].get("name"), "noteReference": recs[pid_b].get("noteReference")},
                       "value_peptide": {"id": pid_v, "name": recs[pid_v].get("name"), "noteReference": recs[pid_v].get("noteReference")},
                       "bound_record": ab, "value_record": av,
                       "article": article(pid_b, ab), "article_value_record": article(pid_v, av)})
    same_pairs = [p for p in fm if p["combos"][0][0] == p["combos"][0][2]]
    se_sample = []
    for i in sorted(rng.choice(len(same_pairs), size=min(8, len(same_pairs)), replace=False)):
        p = same_pairs[i]
        pid, rb, _, rv = p["combos"][0]
        ab, av = activity(pid, rb), activity(pid, rv)
        se_sample.append({"pair": p["pair"], "entry": pid, "name": recs[pid].get("name"), "n_combos": len(p["combos"]),
                          "bound_record": ab, "value_record": av, "article": article(pid, ab)})
    out = {"same_entry_sample": se_sample, "pairs": len(fm), "seed": SEED, "fields_nonempty_in_any_record_of_the_616": dict(field_inventory),
           "records_with_free_text": dict(nonempty),
           "entry_relation_of_the_616": dict(rel), "structure_fields_that_differ": dict(differing),
           "wording_hits_in_note_fields": {k: dict(v) for k, v in hits.items()},
           "wording_regexes": WORDS, "sample": sample}
    with atomic_open(OUT / "same_study_raw_read.json") as fh:
        json.dump(stamped(out), fh, indent=2, ensure_ascii=False)
    print(json.dumps({k: v for k, v in out.items() if k != "sample"}, indent=1))
    for s in sample:
        b, v = s["bound_record"], s["value_record"]
        a = s["article"] or {}
        print(f"\n{s['pair'][1][:24]} | entries {s['bound_peptide']['id']}/{s['value_peptide']['id']} | combos {s['n_combos']}")
        print("  BOUND", {k: b[k] for k in ("id", "concentration", "unit", "activityMeasureValue", "medium", "cfu", "note", "activity")})
        print("  VALUE", {k: v[k] for k in ("id", "concentration", "unit", "activityMeasureValue", "medium", "cfu", "note", "activity")})
        print("  ART", a.get("pubmed"), a.get("year"), (a.get("title") or "")[:90])
        if s["bound_peptide"]["noteReference"] or s["value_peptide"]["noteReference"]:
            print("  PEPNOTE", s["bound_peptide"]["noteReference"], "|", s["value_peptide"]["noteReference"])


if __name__ == "__main__":
    main()
