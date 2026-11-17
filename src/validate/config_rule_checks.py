"""Two config rules that no code reads, measured against what the code does.

config_audit.py found them among the values nothing reads:

  conflict_typing.organism_match_level: "species"
      organism.same_organism compares species when both sides have an epithet,
      but falls back to the GENUS when either side lacks one. Counted: headline
      Type A cells whose match is genus-level.

  sequence.lowercase_means_d_form: {dbaasp: true, dramp: false, dbamp: false}
      Sequence keys are compared exactly (case-sensitive) for every source, so
      lowercase is treated as meaningful everywhere. Counted: DRAMP and dbAMP
      sequences containing lowercase, and how many would merge with another
      source's sequence if their case were ignored, as the config implies.

Configuration: fixed organism map, note rows, (b2) removed (the section 0
headline).

    .venv\\Scripts\\python.exe -m src.validate.config_rule_checks
"""

from __future__ import annotations

import json
import re
from collections import Counter

from ..conflict import typed_conflicts as tc
from ..utils.config import resolve_path
from ..utils.provenance import stamped
from .type_a_sensitivity import b2_checker, distinct_type_a

OUT = resolve_path("tables")
LOWER = re.compile(r"[a-z]")


def main() -> None:
    src = {"dramp": tc.assertions_dramp(), "dbamp": tc.assertions_dbamp(),
           "dbaasp": tc.assertions_dbaasp()}
    b2 = b2_checker()
    cells = [c for c in distinct_type_a(src) if b2(c) is None]
    genus_level = [c for c in cells if c.matched_organism and " " not in c.matched_organism]
    # For each genus-level cell: the organism names on the two matched rows, and
    # whether they name the same organism once lower-cased and stripped of
    # strain and measurement text.
    def names(c):
        out = []
        for e in c.evidence:
            tail = e.split(" vs ", 1)[1] if " vs " in e else e.split("Targets = ", 1)[-1]
            out.append(re.sub(r"\(.*", "", tail).strip().lower())
        return out
    pairs = Counter()
    for c in genus_level:
        n = names(c)
        pairs[" | ".join(n)] += 1
    same = sum(v for k, v in pairs.items() if len(set(k.split(" | "))) == 1)
    org = {"type_a": len(cells), "genus_level_matches": len(genus_level),
           "by_axis": dict(Counter(c.activity for c in genus_level)),
           "matched_words": dict(Counter(c.matched_organism for c in genus_level)),
           "evidence_name_pairs": dict(pairs.most_common()),
           "same_name_on_both_rows": same,
           "different_names": len(genus_level) - same}

    keys = {db: set(per) for db, per in src.items()}
    case = {}
    for db in ("dramp", "dbamp"):
        lower = {s for s in keys[db] if LOWER.search(s)}
        others = set().union(*(keys[o] for o in keys if o != db))
        others_upper = {s.upper() for s in others}
        would_merge = {s for s in lower if s not in others and s.upper() in others_upper}
        case[db] = {"sequences_with_lowercase": len(lower),
                    "currently_shared_with_another_source": sum(1 for s in lower if s in others),
                    "would_newly_match_if_case_ignored": len(would_merge),
                    "examples": sorted(would_merge)[:6]}
    summary = {"organism_match_level": {"config": "species", "code": "species, genus fallback", **org},
               "lowercase_means_d_form": {"config": {"dbaasp": True, "dramp": False, "dbamp": False},
                                          "code": "case-sensitive exact keys for every source",
                                          **case}}
    print(json.dumps(summary, indent=1, ensure_ascii=False))
    with open(OUT / "config_rule_checks.json", "w", encoding="utf-8") as fh:
        json.dump(stamped(summary), fh, indent=2, ensure_ascii=False)
    print("-> config_rule_checks.json")


if __name__ == "__main__":
    main()
