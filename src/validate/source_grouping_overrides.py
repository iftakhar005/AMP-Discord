"""Every case where the organism map overrides a source's own grouping.

A source groups targets in its own way:
  DRAMP   section headers inside Target_Organism ("Fungi:", "Gram-positive bacteria:")
  dbAMP   the same kind of header inside a Targets segment
  DBAASP  record-level targetGroups (Gram-, Gram+, Fungus, Virus, ...)

Taxonomy outranks the header in the map, so C. albicans filed under
"Gram-positive bacteria:" is antifungal. Each such decision is a curation
finding, and each is counted here rather than absorbed silently. DBAASP's
groups are per record, so a row is counted only when NONE of its record's
groups covers the map's axis.

Also the oomycete census: oomycetes are their own class, and both DRAMP and
DBAASP file them with fungi.

Reads outputs/tables/ref3_orgmap/strings.csv. Writes
source_grouping_overrides.json and .csv beside it.

    .venv\\Scripts\\python.exe -m src.validate.source_grouping_overrides
"""

from __future__ import annotations

import csv
import json
from collections import Counter, defaultdict

from ..conflict import organism_map as om
from ..utils.config import resolve_path
from ..utils.atomic import atomic_open
from ..utils.provenance import require_fixed_map, stamped

RAW = resolve_path("raw")
OUT = resolve_path("tables") / "ref3_orgmap"

DBAASP_GROUPS = {
    "antibacterial": {"Gram-", "Gram+", "Mollicute", "Biofilm"},
    "antifungal": {"Fungus"},
    "antiviral": {"Virus"},
    "antiparasitic": {"Parasite", "Nematode", "Protista"},
    "mammalian": {"Mammalian Cell", "Cancer"},
    "oomycete": set(),
    "other": {"Insect", "Archaea"},
}


def header_axis(header: str) -> str | None:
    for pat, axis in om.HEADER_RULES:
        if header and pat.search(header):
            return axis
    return None


def main() -> None:
    require_fixed_map(__name__)
    rows = list(csv.DictReader(open(OUT / "strings.csv", encoding="utf-8")))
    matrix = defaultdict(lambda: Counter())
    listing = []
    oomycete = defaultdict(Counter)
    for r in rows:
        n = int(r["occurrences"])
        if r["candidate_verdict"] == "oomycete":
            oomycete[r["source"]]["strings"] += 1
            oomycete[r["source"]]["occurrences"] += n
        if r["source"] == "dramp_entry":
            header = r["context"]
        elif r["source"] == "dbamp_segment":
            header = om._header_split(r["string"])[0]
        else:
            continue
        if r["candidate_verdict"] == "oomycete":
            ha = header_axis(header) or "no_header"
            oomycete[r["source"]][f"filed_under:{ha}"] += n
        ha = header_axis(header)
        v = r["candidate_verdict"]
        if not ha or v == "unknown" or v == ha or r["candidate_rule"].startswith("header_fallback"):
            continue
        matrix[r["source"]][f"{ha} -> {v}"] += n
        listing.append([r["source"], header[:60], r["string"][:140], n, ha, v, r["candidate_rule"]])

    dbaasp = defaultdict(Counter)
    with open(RAW / "dbaasp" / "peptides_detail.jsonl", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue
            groups = {g.get("name") if isinstance(g, dict) else g
                      for g in rec.get("targetGroups") or []}
            for a in rec.get("targetActivities") or []:
                sp = (a.get("targetSpecies") or {}).get("name")
                ax = om.classify(sp)[0]
                if ax == "unknown" or not groups:
                    continue
                dbaasp[ax]["rows"] += 1
                if not groups & DBAASP_GROUPS[ax]:
                    dbaasp[ax]["no_record_group_covers_it"] += 1
                if ax == "oomycete" and "Fungus" in groups:
                    dbaasp[ax]["record_grouped_as_Fungus"] += 1

    with atomic_open(OUT / "source_grouping_overrides.csv", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["source", "header", "string", "occurrences", "header_axis", "map_axis", "rule"])
        w.writerows(sorted(listing, key=lambda x: (x[0], -x[3])))
    totals = {s: {"occurrences": sum(c.values()),
                  "strings": sum(1 for x in listing if x[0] == s)} for s, c in matrix.items()}
    print("overrides of a header:", totals)
    for s, c in matrix.items():
        print(f"  {s}: {c.most_common()}")
    print("DBAASP record groups :", {k: dict(v) for k, v in dbaasp.items()})
    print("oomycetes            :", {k: dict(v) for k, v in oomycete.items()})
    with atomic_open(OUT / "source_grouping_overrides.json") as fh:
        json.dump(stamped({"header_overrides_totals": totals,
                           "header_overrides_matrix": {s: dict(c) for s, c in matrix.items()},
                           "dbaasp_record_groups": {k: dict(v) for k, v in dbaasp.items()},
                           "oomycete_census": {k: dict(v) for k, v in oomycete.items()}}),
                  fh, indent=2, ensure_ascii=False)
    print("-> ref3_orgmap/source_grouping_overrides.json, .csv")


if __name__ == "__main__":
    main()
