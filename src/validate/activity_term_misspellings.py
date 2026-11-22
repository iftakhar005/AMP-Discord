"""Misspelled DRAMP activity terms — an extraction-RECALL check.

This is a different problem from the bare-"Antimicrobial" question. That one is
definitional: the parser read the term correctly and the question is what the
term means. This one is extraction: the curator meant "Antibacterial", typed
"Anitibacterial", and a substring matcher never sees it.

The audit surfaced it. DRAMP37462 reads "Antimrobial; Antiviral". The parser
does catch that one, but only because "antimrobial" is listed by name in
config.yaml. A typo the config does not list is silently dropped.

What this reports, per DRAMP stratum (primary = general + clinical; patent):

  1. every Activity term the parser does not match that is a near-spelling of
     a term it does match, so the reviewed list below cannot go stale silently
  2. how many records carry a misspelled term, caught or not
  3. which parser verdicts change if the misspellings are corrected, under the
     broad AND the strict bare-term reading
  4. what the correction does to the typed-conflict table under both readings

Nothing here changes the parser or the config. Corrections are applied to a
copy of the text inside this script only.

Run:  .venv\\Scripts\\python.exe -m src.validate.activity_term_misspellings
"""

from __future__ import annotations

import difflib
import importlib
import json
import re
from collections import Counter, defaultdict

import openpyxl

from ..conflict import dramp_terms
from ..utils.config import load_config, resolve_path
from ..utils.provenance import require_fixed_map, stamped

RAW = resolve_path("raw")
OUT = resolve_path("tables")
FILES = {"general": "general_amps.xlsx", "clinical": "clinical_amps.xlsx",
         "patent": "patent_amps.xlsx"}
SPLIT = re.compile(r"([,;，])")  # DRAMP also uses the full-width comma

# Reviewed by hand from the near-spelling candidates. Each maps a misspelled
# token to the term the curator evidently meant.
MISSPELLINGS = {
    "antimrobial": "antimicrobial",   # caught: listed in config by name
    "anitibacterial": "antibacterial",
    "antbacterial": "antibacterial",
    "antubacterial": "antibacterial",
    "anitigram": "anti-gram",         # sign lost; antibacterial either way
    "anitifungal": "antifungal",
    "antifunga": "antifungal",
    "not avaialble": "not available",  # no parser effect; counted for completeness
}
# Near-spellings that are real, distinct terms rather than typos.
NOT_MISSPELLINGS = {
    "non-antimicrobial", "non-antibacterial", "cytotoxicity", "anti-cancer",
    "antibacterial，anti-gram-", "antibacterial，anti-gram+，anti-gram-",
}


def _norm(t: str) -> str:
    return re.sub(r"\s+", " ", t.strip().lower())


def corrected(activity: str) -> str:
    return "".join(MISSPELLINGS.get(_norm(t), t) if t not in ",;，" else t
                   for t in SPLIT.split(activity))


def load_records() -> list[tuple[str, str, str, str]]:
    out = []
    for stratum, f in FILES.items():
        wb = openpyxl.load_workbook(RAW / "dramp" / f, read_only=True)
        ws = wb[wb.sheetnames[0]]
        it = ws.iter_rows(values_only=True)
        h = list(next(it))
        i_id, i_act, i_seq = h.index("DRAMP_ID"), h.index("Activity"), h.index("Sequence")
        for row in it:
            if row[i_id] and row[i_seq]:
                out.append((stratum, str(row[i_id]).strip(),
                            str(row[i_seq]).strip(), str(row[i_act] or "")))
        wb.close()
    return out


def parser_terms() -> list[str]:
    t = dramp_terms
    return t.SPECIFIC + t.BROAD + [x for v in t.OTHER_AXES.values() for x in v] \
        + t.CYTO_TERMS + t.CYTO_TERMS_WEAK


def candidates(records) -> dict:
    """Unmatched tokens that are near-spellings of a matched parser term."""
    vocab = Counter()
    for _, _, _, act in records:
        for t in re.split(r"[,;，]", act):
            if _norm(t):
                vocab[_norm(t)] += 1
    terms = parser_terms()
    found = {}
    for tok, n in vocab.items():
        if any(p in tok for p in terms) or len(tok) > 40:
            continue
        m = difflib.get_close_matches(tok, terms, n=1, cutoff=0.8)
        if m:
            found[tok] = {"records": n, "nearest_parser_term": m[0]}
    unreviewed = sorted(set(found) - set(MISSPELLINGS) - NOT_MISSPELLINGS)
    return {"near_spellings": found, "unreviewed": unreviewed}


def verdict_changes(records) -> dict:
    out: dict[str, Counter] = defaultdict(Counter)
    ids: dict[str, list[str]] = defaultdict(list)
    for broad in (True, False):
        dramp_terms.BARE_ANTIMICROBIAL_IS_ANTIBACTERIAL = broad
        reading = "broad" if broad else "strict"
        for stratum, rid, _, act in records:
            grp = "patent" if stratum == "patent" else "primary"
            toks = {_norm(t) for t in re.split(r"[,;，]", act)}
            typos = toks & set(MISSPELLINGS)
            if broad:
                out[grp]["records"] += 1
                if typos:
                    out[grp]["records_with_misspelled_term"] += 1
                    for t in typos:
                        out[grp][f"token:{t}"] += 1
                if typos - {"antimrobial", "not avaialble"}:
                    out[grp]["records_with_uncaught_misspelling"] += 1
            if not typos:
                continue
            a = dramp_terms.dramp_activity_states(act)
            b = dramp_terms.dramp_activity_states(corrected(act))
            for axis in sorted(set(a) | set(b)):
                va, vb = a.get(axis, "absent"), b.get(axis, "absent")
                if va != vb:
                    key = f"{reading}:{axis}:{va}->{vb}"
                    out[grp][key] += 1
                    ids[f"{grp}:{key}"].append(rid)
    dramp_terms.BARE_ANTIMICROBIAL_IS_ANTIBACTERIAL = bool(
        load_config()["dramp_activity_terms"]["bare_antimicrobial_is_antibacterial"])
    return {"counts": {k: dict(v) for k, v in out.items()},
            "ids": {k: v for k, v in ids.items() if len(v) <= 40}}


def conflict_table(broad: bool, fix: bool, tc, other_sources) -> dict:
    """Typed conflicts with the DRAMP rule and spelling set as asked."""
    original = dramp_terms._ORIGINAL_ACTIVITY_STATES
    dramp_terms.BARE_ANTIMICROBIAL_IS_ANTIBACTERIAL = broad
    tc.dramp_activity_states = ((lambda t: original(corrected(str(t or ""))))
                                if fix else original)
    sources = {"dramp": tc.assertions_dramp(), **other_sources}
    distinct = {}
    for c in tc.type_conflicts(sources):
        distinct.setdefault((c.sequence, c.activity, c.matched_organism,
                             c.negative_measurement), c)
    cs = list(distinct.values())
    by_kind = Counter(c.kind for c in cs)
    seqs = {k: len({c.sequence for c in cs if c.kind == k}) for k in by_kind}
    pair_act = Counter(f"{c.kind}|{c.positive_db}(+) vs {c.negative_db}(-)|{c.activity}"
                       for c in cs)
    return {"by_kind": dict(by_kind), "distinct_sequences_by_kind": seqs,
            "by_kind_pair_activity": dict(pair_act)}


def main() -> None:
    require_fixed_map(__name__)
    records = load_records()
    cand = candidates(records)
    changes = verdict_changes(records)

    print("=" * 74)
    print("MISSPELLED DRAMP ACTIVITY TERMS — extraction recall, not definition")
    print("=" * 74)
    print("\n  near-spellings of parser terms that the parser does not match:")
    for tok, v in sorted(cand["near_spellings"].items(), key=lambda x: -x[1]["records"]):
        tag = ("reviewed: typo" if tok in MISSPELLINGS else
               "reviewed: real term" if tok in NOT_MISSPELLINGS else "UNREVIEWED")
        print(f"    {v['records']:>5}  {tok!r:<28} ~ {v['nearest_parser_term']!r:<16} {tag}")
    if cand["unreviewed"]:
        print(f"\n  !! {len(cand['unreviewed'])} unreviewed candidate(s): {cand['unreviewed']}")
    for grp, c in changes["counts"].items():
        print(f"\n  {grp}: {c['records']:,} records")
        for k in sorted(c):
            if k != "records":
                print(f"    {c[k]:>6}  {k}")

    # Conflict-table impact. dbAMP and DBAASP do not depend on DRAMP's rules,
    # so they are built once.
    dramp_terms._ORIGINAL_ACTIVITY_STATES = dramp_terms.dramp_activity_states
    from ..conflict import typed_conflicts as tc
    importlib.reload(tc)
    others = {"dbamp": tc.assertions_dbamp(), "dbaasp": tc.assertions_dbaasp()}
    runs = {}
    for broad in (True, False):
        for fix in (False, True):
            key = f"{'broad' if broad else 'strict'}_{'corrected' if fix else 'as_spelled'}"
            runs[key] = conflict_table(broad, fix, tc, others)
            print(f"\n  {key:<22} by_kind={runs[key]['by_kind']}  "
                  f"sequences={runs[key]['distinct_sequences_by_kind']}")
    tc.dramp_activity_states = dramp_terms._ORIGINAL_ACTIVITY_STATES
    dramp_terms.BARE_ANTIMICROBIAL_IS_ANTIBACTERIAL = bool(
        load_config()["dramp_activity_terms"]["bare_antimicrobial_is_antibacterial"])

    delta = {}
    for reading in ("broad", "strict"):
        a, b = runs[f"{reading}_as_spelled"], runs[f"{reading}_corrected"]
        keys = set(a["by_kind_pair_activity"]) | set(b["by_kind_pair_activity"])
        delta[reading] = {k: b["by_kind_pair_activity"].get(k, 0)
                          - a["by_kind_pair_activity"].get(k, 0)
                          for k in sorted(keys)
                          if b["by_kind_pair_activity"].get(k, 0)
                          != a["by_kind_pair_activity"].get(k, 0)}
        print(f"\n  {reading}: cells that move when spellings are corrected: "
              f"{delta[reading] or 'none'}")

    dramp_negative_cells = {k: v for k, v in
                            runs["broad_as_spelled"]["by_kind_pair_activity"].items()
                            if "dramp(-)" in k}
    print(f"\n  conflicts resting on a DRAMP negative (broad, as spelled): "
          f"{dramp_negative_cells or 'none'}")

    out = {
        "question": "does the parser miss misspelled DRAMP activity terms, "
                    "and does it matter",
        "distinct_from": "the bare-Antimicrobial definitional question",
        "reviewed_misspellings": MISSPELLINGS,
        "reviewed_not_misspellings": sorted(NOT_MISSPELLINGS),
        "candidates": cand,
        "verdict_changes": changes,
        "conflict_tables": runs,
        "conflict_delta_corrected_minus_as_spelled": delta,
        "conflicts_resting_on_dramp_negative": dramp_negative_cells,
        "parser_and_config_unchanged": True,
    }
    with open(OUT / "activity_term_misspellings.json", "w", encoding="utf-8") as fh:
        json.dump(stamped(out), fh, indent=2, ensure_ascii=False)
    print("\n  report -> outputs/tables/activity_term_misspellings.json")


if __name__ == "__main__":
    main()
