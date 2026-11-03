"""Fetch DRAMP web-record Target Organism tables for a list of DRAMP IDs.

Since 2026-02-28 (DRAMP update log) the web record renders Target_Organism as
structured tables (organism | activity). This fetches those rows for the
records behind the (b2) cells, sequentially and politely, and caches them in
data/raw/dramp_snapshots/<date>/b2_web_tables.json for b2_web_check.py.

Standard library HTML parsing only (no new dependency).

    .venv\\Scripts\\python.exe -m src.acquire.dramp_web_tables <snapshot-date>
"""

from __future__ import annotations

import json
import re
import sys
from datetime import datetime, timezone
from html.parser import HTMLParser

from ..utils.config import resolve_path
from ..utils.http import PoliteSession

URL = "https://dramp.cpu-bioinfor.org/browse/All_Information.php?id={}"


class _Tables(HTMLParser):
    """Collect rows of every <table> as lists of cell texts."""

    def __init__(self):
        super().__init__()
        self.tables, self._row, self._cell, self._depth = [], None, None, 0

    def handle_starttag(self, tag, attrs):
        if tag == "table":
            self.tables.append([])
            self._depth += 1
        elif tag == "tr" and self._depth:
            self._row = []
        elif tag in ("td", "th") and self._row is not None:
            self._cell = []

    def handle_endtag(self, tag):
        if tag in ("td", "th") and self._cell is not None and self._row is not None:
            self._row.append(re.sub(r"\s+", " ", "".join(self._cell)).strip())
            self._cell = None
        elif tag == "tr" and self._row is not None and self.tables:
            self.tables[-1].append(self._row)
            self._row = None
        elif tag == "table" and self._depth:
            self._depth -= 1

    def handle_data(self, data):
        if self._cell is not None:
            self._cell.append(data)


def rows_for(html: str) -> list[list[str]]:
    p = _Tables()
    p.feed(html)
    out = []
    for t in p.tables:
        if any(r and r[0].strip().lower() == "target organism" for r in t):
            for r in t:
                if len(r) >= 2 and r[0].strip().lower() != "target organism":
                    out.append(r[:2])
    return out


def main() -> None:
    date = sys.argv[1]
    snap = resolve_path("raw") / "dramp_snapshots" / date
    ids = json.loads((resolve_path("tables") / "b2_resolution.json").read_text(
        encoding="utf-8"))["dramp_ids_for_web_check"]
    records = {}
    with PoliteSession(0.4) as s:
        for i in ids:
            records[i] = rows_for(s.get(URL.format(i)).text)
    out = {"fetched_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
           "source": URL.format("<id>"), "politeness": "sequential, 0.4 s",
           "records": records}
    (snap / "b2_web_tables.json").write_text(json.dumps(out, ensure_ascii=False, indent=1),
                                             encoding="utf-8")
    print(f"{len(records)} records, {sum(len(v) for v in records.values())} rows "
          f"-> {snap / 'b2_web_tables.json'}")


if __name__ == "__main__":
    main()
