"""Are the QMAP labels that did not join different from those that did?

1,313 released labels were not joined because the peptide's sequence differs
between QMAP's DBAASP v3 pull and our V4 snapshot. If they differ
systematically from the joined labels, the bound-only shares (22.0%, 23.8%)
need a selection caveat; if they resemble them, the question closes.

Compared, unjoined labels vs joined labels (each label = peptide x species):
  sequence length; non-standard residues (outside the 20, incl. QMAP's O and
  B); terminal modification; intrachain bonds; test-split membership; QMAP's
  label value; and how the two sequences differ (case only, length, other).
Plus the bound on each headline share if every unjoined label were, or were
not, bound-only.

    .venv\\Scripts\\python.exe -m src.validate.qmap_unjoined
"""

from __future__ import annotations

import json
import math
import statistics
from collections import Counter

from ..conflict.organism import normalise
from ..utils.config import resolve_path
from ..utils.provenance import stamped
from .silent_resolution import parse_conc

OUT = resolve_path("tables")
RAW = resolve_path("raw")
STD = set("ACDEFGHIKLMNPQRSTVWY")


def two_prop(a, n, b, m):
    p1, p2 = a / n, b / m
    pool = (a + b) / (n + m)
    se = math.sqrt(pool * (1 - pool) * (1 / n + 1 / m)) if 0 < pool < 1 else 0
    z = (p1 - p2) / se if se else 0.0
    return {"unjoined": f"{a}/{n}", "joined": f"{b}/{m}", "p_unjoined": p1, "p_joined": p2,
            "z": z, "p_two_sided": math.erfc(abs(z) / math.sqrt(2))}


def main() -> None:
    q = json.loads((RAW / "qmap" / "dbaasp.json").read_text(encoding="utf-8"))
    test = set()
    for i in range(5):
        test |= {e["id"] for e in json.loads((RAW / "qmap" / f"benchmark_split_{i}.json").read_text(encoding="utf-8"))}
    ours, rows_by = {}, {}
    with open(RAW / "dbaasp" / "peptides_detail.jsonl", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if line:
                try:
                    r = json.loads(line)
                except json.JSONDecodeError:
                    continue
                ours[r.get("id")] = str(r.get("sequence") or "").strip()
                rows = {}
                for a_ in r.get("targetActivities") or []:
                    if (a_.get("activityMeasureGroup") or {}).get("name") != "MIC":
                        continue
                    o = normalise((a_.get("targetSpecies") or {}).get("name"))
                    if o.rank != "species":
                        continue
                    kind, vals = parse_conc(a_.get("concentration"))
                    if kind:
                        rows.setdefault(o.canonical, []).append((kind, vals))
                rows_by[r.get("id")] = rows

    def encoding_equivalent(a, b):
        """Same length, and every mismatch sits where one side has a non-standard
        residue (QMAP writes ornithine O and Dab B where DBAASP writes X)."""
        return len(a) == len(b) and all((x.upper() not in STD) or (y.upper() not in STD)
                                        for x, y in zip(a, b) if x != y)
    enc = Counter()
    groups = {"unjoined": [], "joined": []}
    how = Counter()
    for e in q:
        mine = ours.get(e["id"])
        if mine is None:
            continue
        g = "joined" if mine == e["sequence"] else "unjoined"
        if g == "unjoined":
            a, b = e["sequence"], mine
            how["case_only" if a.upper() == b.upper() else
                "our_sequence_empty" if not b else
                "length_differs" if len(a) != len(b) else "same_length_residues_differ"] += len(e.get("targets") or {})
        eq = g == "unjoined" and encoding_equivalent(e["sequence"], mine)
        for sp, lab in (e.get("targets") or {}).items():
            if eq:
                rows = rows_by.get(e["id"], {}).get(sp.lower().strip(), [])
                kinds = {r_[0] for r_ in rows}
                k = ("no_mic_row" if not rows else "pure_bound" if kinds == {"bound_gt"} else
                     "has_bound" if "bound_gt" in kinds else "values_only")
                enc["labels"] += 1
                enc[k] += 1
                if e["id"] in test:
                    enc["test|labels"] += 1
                    enc[f"test|{k}"] += 1
            seq = e["sequence"]
            groups[g].append({"len": len(seq), "nonstd": any(ch.upper() not in STD for ch in seq),
                              "lower": any(ch.islower() for ch in seq),
                              "term": bool(e.get("nterminal") or e.get("cterminal")),
                              "bonds": bool(e.get("bonds")), "test": e["id"] in test,
                              "label": lab[2] if isinstance(lab, list) and len(lab) >= 3 else None})
    U, Jn = groups["unjoined"], groups["joined"]

    def share(rows, k):
        return sum(1 for r in rows if r[k])

    feats = {k: two_prop(share(U, k), len(U), share(Jn, k), len(Jn))
             for k in ("nonstd", "lower", "term", "bonds", "test")}
    lens = {g: {"median": statistics.median([r["len"] for r in rows]),
                "q1_q3": [statistics.quantiles([r["len"] for r in rows], n=4)[i] for i in (0, 2)]}
            for g, rows in groups.items()}
    labs = {g: statistics.median([r["label"] for r in rows if r["label"] is not None]) for g, rows in groups.items()}

    a = json.loads((OUT / "qmap_label_audit.json").read_text(encoding="utf-8"))
    c = a["counts"]
    n_all, n_un = a["complete_label_set"], c["sequence_differs"]
    t_all, t_un = a["test_split_labels"], c["test_split|sequence_differs"]
    bounds = {"complete_set": {"if_no_unjoined_label_is_bound_only": c["pure_bound"] / n_all,
                               "if_every_unjoined_label_is_bound_only": (c["pure_bound"] + n_un) / n_all,
                               "as_reported_over_joined": c["pure_bound"] / a["labels_joined"]},
              "test_splits": {"if_no_unjoined_label_is_bound_only": c["test_split|pure_bound"] / t_all,
                              "if_every_unjoined_label_is_bound_only": (c["test_split|pure_bound"] + t_un) / t_all,
                              "as_reported_over_joined": c["test_split|pure_bound"] / a["test_split_joined"]}}
    summary = {"encoding_equivalent_unjoined": dict(enc),
               "encoding_equivalent_pure_bound_share": enc["pure_bound"] / enc["labels"] if enc["labels"] else None,
               "encoding_equivalent_test_pure_bound_share": enc["test|pure_bound"] / enc["test|labels"] if enc["test|labels"] else None,
               "unjoined_labels": len(U), "joined_labels": len(Jn),
               "how_sequences_differ": dict(how), "features": feats, "length": lens,
               "median_qmap_label_uM": labs, "headline_share_bounds": bounds}
    print(json.dumps(summary, indent=1))
    with open(OUT / "qmap_unjoined.json", "w", encoding="utf-8") as fh:
        json.dump(stamped(summary), fh, indent=2, ensure_ascii=False)
    print("-> qmap_unjoined.json")


if __name__ == "__main__":
    main()
