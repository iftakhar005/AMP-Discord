"""Validate the fixed organism map against ete NCBITaxa (QMAP's approach).

QMAP (Lavertu et al., Sci Rep 16:25387, 2026) decides whether a DBAASP target
is a bacterial species "using the ete4 package with NCBITaxa". ete4 has no
Windows wheel and fails to build from source here (Cython compile error in
ete4/core/operations.pyx), so ete3's NCBITaxa is used. It is the same
component: it downloads NCBI's taxdump and resolves scientific names against
it locally.

For every distinct target string (outputs/tables/ref3_orgmap/strings.csv), the
Latin name is taken from the string (binomial first, then genus, with
abbreviations expanded by the map's corpus expansion table), translated by
NCBITaxa to a taxid, and its lineage mapped to an axis with the same
kingdom -> axis rule the map uses. Compared with the fixed map's verdict:

    agree              ete and the map give the same axis
    disagree           both resolve, to different axes -> residue table
    ete_unresolved     no Latin name ete can translate (cell lines, virus
                       acronyms, prose); outside ete's scope, not a check

    .venv\\Scripts\\python.exe -m src.validate.ete_validation
"""

from __future__ import annotations

import csv
import json
import re
from collections import Counter

from ..utils.config import REPO_ROOT, resolve_path
from ..utils.atomic import atomic_open
from ..utils.provenance import require_fixed_map, stamped
from .build_organism_map import axis_of_lineage

TABLES = resolve_path("tables")


def main() -> None:
    require_fixed_map(__name__)
    from ete3 import NCBITaxa
    # update=False: use the database built from the pinned taxdump
    # (data/raw/ncbi/manifest.json). With the default, ete3 re-downloads
    # taxdump into the working directory whenever it thinks the DB is stale,
    # which both changes the reference and dirties the repository.
    ncbi = NCBITaxa(update=False)
    table = json.loads((REPO_ROOT / "data" / "reference" / "organism_map_table.json")
                       .read_text(encoding="utf-8"))
    rows = list(csv.DictReader(open(TABLES / "ref3_orgmap" / "strings.csv", encoding="utf-8")))

    def latin(s: str) -> list[str]:
        s = re.sub(r"\[Ref[^\]]*\]", "", s)
        s = re.sub(r"\([^()]*\)?", " ", s)
        s = re.sub(r"^\s*[^:()]{2,60}:\s*(?=[A-Z])", "", s).strip()
        m = re.match(r"^([A-Z])\.\s?([a-z]{3,})", s)
        if m:
            g = table["expansions"].get(f"{m.group(1)}. {m.group(2)}")
            return [f"{g} {m.group(2)}", g] if g else []
        m = re.match(r"^([A-Z][a-z]{2,})(?: ([a-z]{3,}))?", s)
        if not m:
            return []
        return [f"{m.group(1)} {m.group(2)}", m.group(1)] if m.group(2) else [m.group(1)]

    names = sorted({n for r in rows for n in latin(r["string"])})
    trans = ncbi.get_name_translator(names)
    taxids = sorted({t for v in trans.values() for t in v})
    lineage_names = {}
    for t in taxids:
        try:
            lin = ncbi.get_lineage(t)
        except ValueError:
            continue
        nm = ncbi.get_taxid_translator(lin)
        # ete lineages start at "root"; E-utilities lineages (which the
        # kingdom rule was written against) start below it.
        lineage_names[t] = "; ".join(nm[x] for x in lin if nm[x] != "root")

    def ete_axis(s: str) -> str | None:
        for n in latin(s):
            ax = {axis_of_lineage(lineage_names[t], "") for t in trans.get(n, [])
                  if t in lineage_names}
            if len(ax) == 1:
                return ax.pop()
            if len(ax) > 1:
                micro = [a for a in ax if a in ("antibacterial", "antifungal",
                                                "antiviral", "antiparasitic")]
                return micro[0] if len(micro) == 1 else "homonym"
        return None

    out, occ, residue = Counter(), Counter(), Counter()
    for r in rows:
        e = ete_axis(r["string"])
        v = r["candidate_verdict"]
        k = ("ete_unresolved" if e is None else "agree" if e == v else "disagree")
        out[(r["source"], k)] += 1
        occ[(r["source"], k)] += int(r["occurrences"])
        if k == "disagree":
            residue[(r["source"], v, e, r["string"][:60])] += int(r["occurrences"])

    print("fixed map vs ete NCBITaxa (distinct strings / occurrences):")
    for k in sorted(out):
        print(f"  {k[0]:<15} {k[1]:<15} {out[k]:>7,}  {occ[k]:>8,}")
    print("\nresidue (top disagreements by occurrences):")
    for k, n in residue.most_common(30):
        print(f"  {n:>5}  {k}")
    with atomic_open(TABLES / "ref3_orgmap" / "ete_validation.json") as fh:
        json.dump(stamped({
            "tool": "ete3 NCBITaxa (ete4 not installable on this platform)",
            "names_queried": len(names), "names_translated": len(trans),
            "by_source_distinct": {f"{s}|{k}": n for (s, k), n in out.items()},
            "by_source_occurrences": {f"{s}|{k}": n for (s, k), n in occ.items()},
            "residue": [{"source": s, "map": v, "ete": e, "string": st, "occurrences": n}
                        for (s, v, e, st), n in residue.most_common()],
        }), fh, indent=2, ensure_ascii=False)
    print("-> outputs/tables/ref3_orgmap/ete_validation.json")


if __name__ == "__main__":
    main()
