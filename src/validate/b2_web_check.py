"""Do DRAMP's web structured tables carry anything the bulk text does not?

Since 2026-02-28 DRAMP's web record shows Target_Organism as structured
tables (organism | activity). The bulk xlsx still ships the free text, which
src/conflict/dramp_evidence.py parses. For every DRAMP record behind a (b2)
cell, the web table rows (fetched politely, cached in
data/raw/dramp_snapshots/<date>/b2_web_tables.json) are compared with the
parse of the bulk text in BOTH snapshots, as multisets of
(normalised organism, measurement kind) where kind is value or bound.

    identical     the web table and the bulk parse agree exactly
    web_only      the web table holds rows the bulk parse lacks
    bulk_only     the bulk parse holds rows the web table lacks
    both_differ   each holds rows the other lacks

    .venv\\Scripts\\python.exe -m src.validate.b2_web_check <snapshot-date>
"""

from __future__ import annotations

import json
import re
import sys
from collections import Counter

import openpyxl

from ..conflict.dramp_evidence import measurements, parse
from ..utils.config import resolve_path
from ..utils.provenance import stamped

RAW = resolve_path("raw")
OUT = resolve_path("tables")


def norm(org: str) -> str:
    s = re.sub(r"\s+", " ", org.lower()).strip(" .;:,")
    return " ".join(s.split()[:2])


def bulk(path, ids):
    wb = openpyxl.load_workbook(path, read_only=True)
    ws = wb[wb.sheetnames[0]]
    it = ws.iter_rows(values_only=True)
    h = list(next(it))
    i_id, i_t = h.index("DRAMP_ID"), h.index("Target_Organism")
    out = {}
    for row in it:
        if row[i_id] in ids:
            out[row[i_id]] = Counter((norm(e.organism), m.kind)
                                     for e in parse(row[i_t]) for m in e.measurements)
    wb.close()
    return out


def main() -> None:
    date = sys.argv[1]
    web = json.loads((RAW / "dramp_snapshots" / date / "b2_web_tables.json").read_text(
        encoding="utf-8"))["records"]
    ids = set(web)
    web_c = {i: Counter((norm(o), m.kind) for o, act in rows for m in measurements(act))
             for i, rows in web.items() if isinstance(rows, list)}
    result = {}
    for label, path in (("phase1", RAW / "dramp" / "general_amps.xlsx"),
                        ("snapshot", RAW / "dramp_snapshots" / date / "general_amps.xlsx")):
        b = bulk(path, ids)
        c, ex = Counter(), {}
        for i in sorted(web_c):
            w, k = web_c[i], b.get(i, Counter())
            wo, bo = bool(w - k), bool(k - w)
            cls = ("identical" if not wo and not bo else "both_differ" if wo and bo
                   else "web_only" if wo else "bulk_only")
            c[cls] += 1
            if cls != "identical" and len(ex) < 10:
                ex[i] = {"web_minus_bulk": [list(x) for x in (w - k)],
                         "bulk_minus_web": [list(x) for x in (k - w)]}
        result[label] = {"by_class": dict(c), "examples": ex}
        print(f"{label}: {dict(c)}")
    with open(OUT / "b2_web_check.json", "w", encoding="utf-8") as fh:
        json.dump(stamped({"records": len(web_c), "comparison": result,
                           "unit": "(normalised organism, measurement kind) multiset"}), fh,
                  indent=2, ensure_ascii=False)
    print("-> outputs/tables/b2_web_check.json")


if __name__ == "__main__":
    main()
