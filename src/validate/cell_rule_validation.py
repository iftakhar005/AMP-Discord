"""Validate the map's cell rule against Cellosaurus directly.

ete / NCBI agreement says nothing about this rule. The strings it fired on
wrongly (`MIC for Escherichia coli ...`) never resolve in ete, so they sit in
ete's "unresolved" pile and cannot show up as disagreement. The rule gets its
own check:

  1. every string that reaches the cell rule: each field must be a name that
     Cellosaurus lists for a cell line, compared as a WHOLE name (identifier
     or synonym), and the line's species must give the axis the map assigned
  2. the whole-field constraint itself: strings that begin with a known
     cell-line token but failed the constraint, listed with their final verdict
  3. fixed controls: strings that must not reach the rule, and strings that must

`--extend` first adds any rejected multi-word field that Cellosaurus lists as a
whole name ("MRC-5 SV2") to the registry cache, ahead of a table rebuild.

    .venv\\Scripts\\python.exe -m src.validate.cell_rule_validation
"""

from __future__ import annotations

import csv
import json
import re
import sys
import time
from collections import Counter

import requests

from ..conflict import organism_map as om
from ..utils.config import resolve_path
from ..utils.atomic import atomic_open
from ..utils.provenance import require_fixed_map, stamped
from .build_organism_map import axis_of_lineage
from .taxonomy_reference import CACHE, CELLO, PAUSE, _norm_id

OUT = resolve_path("tables") / "ref3_orgmap"
LOOKUP = CELLO.parent / "whole_field_cache.json"

MUST_NOT_REACH = [
    "MIC for Escherichia coli (MTCC 723) = >100 microgram/ml",
    "MIC and MBC against S. epidermidis",
    "MIC and MBC against A. flavus",
    "MIC [MIC at 4% BSA] for S. aureus ATCC 29213 = 8 [256]",
    "MIC and MFC against Bacillus sp.",
    "MS-1 (methicillin-susceptible S. aureus)(MIC=2 microg/ml)",
    "L100 Staphylococcus aureus ATCC6538P",
    "L44 Streptococcus pneumoniae",
    "100 mM NaCl: Escherichia coli DH5a",
    "MIC = 16 microgram/ml",
    "EC50 = 3 uM",
    "64",
    "H6 does not display any microbicidal activity against all the microorganisms tested.",
]
MUST_REACH = ["HeLa", "HeLa cells", "A549 cells", "Vero", "MT-4 cells", "HeLa, A549"]


def lookup(sess, name: str, cache: dict) -> list[dict]:
    """Cellosaurus lines with a name equal to `name` (whole name, hyphen- and
    case-insensitive; `exact` marks a character-for-character match)."""
    if name in cache:
        return cache[name]
    want = _norm_id(name)
    hits = {}
    variants = [f'id:"{name}"', f'sy:"{name}"']
    hyph = re.sub(r"^([A-Za-z]+)(\d)", r"\1-\2", name)
    if hyph != name:
        variants.append(f'id:"{hyph}"')
    for q in variants:
        r = sess.get("https://api.cellosaurus.org/search/cell-line",
                     params={"q": q, "fields": "ac,id,sy,ox", "format": "json", "rows": 200},
                     timeout=60)
        r.raise_for_status()
        time.sleep(PAUSE)
        for cl in r.json().get("Cellosaurus", {}).get("cell-line-list", []):
            names = [n.get("value", "") for n in cl.get("name-list", [])]
            if any(_norm_id(n) == want for n in names):
                ac = (cl.get("accession-list") or [{}])[0].get("value", "")
                hits[ac] = {"accession": ac, "exact": name in names,
                            "taxids": [s.get("accession") for s in cl.get("species-list", [])]}
        if hits:
            break
    cache[name] = sorted(hits.values(), key=lambda h: (not h["exact"], h["accession"]))
    return cache[name]


def session() -> requests.Session:
    s = requests.Session()
    s.headers["User-Agent"] = "amp-discord"
    return s


def core_of(string: str) -> str:
    return om._core(om._header_split(string)[1])


def rejected_rows(rows, keys):
    """Strings whose first token is a known cell line but that failed the rule."""
    out = []
    for r in rows:
        if r["candidate_rule"] == "cell":
            continue
        c = core_of(r["string"])
        tok = re.split(r"[\s,;]", c)[0] if c else ""
        if tok and f"cell|{tok}" in keys:
            out.append((r, c, tok))
    return out


def extend() -> None:
    """Add rejected fields that Cellosaurus lists as whole names."""
    sess = session()
    cache = json.loads(LOOKUP.read_text(encoding="utf-8")) if LOOKUP.exists() else {}
    cello = json.loads(CELLO.read_text(encoding="utf-8"))
    keys = om.table()["keys"]
    rows = list(csv.DictReader(open(OUT / "strings.csv", encoding="utf-8")))
    fields = set()
    for r, c, _ in rejected_rows(rows, keys):
        for f in re.split(r"[,;]|\s+and\s+", c):
            f = f.strip(" .:")
            if f and re.search(r"[A-Za-z]", f) and len(f.split()) <= 3 and "=" not in f:
                fields.add(f)
    added = {}
    for f in sorted(fields):
        hits = lookup(sess, f, cache)
        ids = sorted({t for h in hits for t in h["taxids"] if t})
        if ids and f not in cello:
            cello[f] = ids
            added[f] = ids
    CELLO.write_text(json.dumps(cello, ensure_ascii=False, indent=1), encoding="utf-8")
    LOOKUP.write_text(json.dumps(cache, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"fields checked {len(fields)}; added {len(added)}: {added}")


def main() -> None:
    require_fixed_map(__name__)
    if "--extend" in sys.argv:
        extend()
        return
    t = om.table()
    keys = t["keys"]
    taxa = json.loads(CACHE.read_text(encoding="utf-8"))["taxa"]
    rows = list(csv.DictReader(open(OUT / "strings.csv", encoding="utf-8")))
    cache = json.loads(LOOKUP.read_text(encoding="utf-8")) if LOOKUP.exists() else {}
    sess = session()

    tallies, names, problems = Counter(), Counter(), []
    for r in rows:
        if r["candidate_rule"] != "cell":
            continue
        n = int(r["occurrences"])
        tallies["strings"] += 1
        tallies["occurrences"] += n
        fields = om.cell_fields(core_of(r["string"]), keys)
        if not fields:
            tallies["whole_field_failed_on_recheck"] += n
            problems.append({"string": r["string"][:100], "why": "whole-field recheck failed"})
            continue
        for f in fields:
            names[f] += n
    verdicts = {}
    for f in sorted(names):
        hits = lookup(sess, f, cache)
        LOOKUP.write_text(json.dumps(cache, ensure_ascii=False, indent=1), encoding="utf-8")
        axes = {axis_of_lineage(taxa[x]["lineage"], taxa[x]["name"], True)
                for h in hits for x in h["taxids"] if x in taxa}
        verdicts[f] = {
            "occurrences": names[f], "cellosaurus_lines": len(hits),
            "exact_character_match": any(h["exact"] for h in hits),
            "accession": hits[0]["accession"] if hits else "",
            "species_axes": sorted(axes), "map_axis": keys[f"cell|{f}"]}
        if not hits:
            problems.append({"string": f, "why": "not a whole name in Cellosaurus"})
        elif keys[f"cell|{f}"] not in axes:
            problems.append({"string": f, "why": f"species axes {sorted(axes)}"})

    rej = rejected_rows(rows, keys)
    rej_v = Counter()
    for r, _, _ in rej:
        rej_v[r["candidate_verdict"]] += int(r["occurrences"])
    with atomic_open(OUT / "cell_rule_rejected.csv", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["source", "string", "occurrences", "first_token", "final_verdict", "rule"])
        for r, _, tok in sorted(rej, key=lambda x: -int(x[0]["occurrences"])):
            w.writerow([r["source"], r["string"][:140], r["occurrences"], tok,
                        r["candidate_verdict"], r["candidate_rule"]])

    controls = {"must_not_reach_rule": {s: om.classify(s) for s in MUST_NOT_REACH},
                "must_reach_rule": {s: om.classify(s) for s in MUST_REACH}}
    failed = ([s for s, v in controls["must_not_reach_rule"].items() if v[1] == "cell"]
              + [s for s, v in controls["must_reach_rule"].items() if v[1] != "cell"])
    summary = {"reaching_rule": dict(tallies), "distinct_names": len(names),
               "names_confirmed": sum(1 for v in verdicts.values() if v["cellosaurus_lines"]),
               "names_confirmed_exact": sum(1 for v in verdicts.values() if v["exact_character_match"]),
               "problems": problems,
               "rejected_by_whole_field": {"strings": len(rej),
                                           "occurrences": sum(int(r["occurrences"]) for r, _, _ in rej),
                                           "final_verdict_occurrences": dict(rej_v)},
               "controls": {k: {s: list(v) for s, v in d.items()} for k, d in controls.items()},
               "controls_failed": failed, "names": verdicts}
    print(json.dumps({k: v for k, v in summary.items() if k not in ("names", "controls")},
                     indent=1, ensure_ascii=False))
    with atomic_open(OUT / "cell_rule_validation.json") as fh:
        json.dump(stamped(summary), fh, indent=2, ensure_ascii=False)
    print("-> ref3_orgmap/cell_rule_validation.json, cell_rule_rejected.csv")


if __name__ == "__main__":
    main()
