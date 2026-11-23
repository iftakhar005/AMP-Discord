"""Score the 120-row organism-measurement audit, weighted by stratum.

The draw is stratified, 30 rows from each of four strata whose populations are
very different: (a)-antibacterial 346, (b) 105, (c)-DRAMP 133, (c)-dbAMP 299,
883 in all. So the unweighted mean over 120 rows is not an estimate of anything:
it weights (b) — 12% of the population — equally with (a), which is 39%. Every
figure here is therefore the stratified estimate

    p = Σ_h (N_h / N) · p_h

with the standard variance for a stratified proportion, including the finite
population correction (1 − n_h/N_h), which is substantial here because each
sample is between 9% and 29% of its stratum. The unweighted figure is printed
beside it so the difference is visible rather than implied.

What is scored, per the sheet's own questions:
  q1  does the record contain a measurement for this organism — value,
      bound_only, none, or unclear. The parser's kind for the same cell is in
      the draw manifest, so q1 scores the parser: agreement is the rate at
      which our extraction matches a reader of the record.
  q2  does the cited article report a measurement for this organism — yes, no,
      not_checked, or no_pmid. The 16 rows with no PMID anywhere (methods §0.3b)
      are reported as their own category and excluded from the q2 denominator,
      never counted as "no".

Refuses to run until the labels exist; it does not invent a partial score.

    .venv\\Scripts\\python.exe -m src.validate.organism_audit_score
"""

from __future__ import annotations

import csv
import io
import json
import math
from collections import Counter, defaultdict

from ..utils.atomic import atomic_open
from ..utils.config import REPO_ROOT, resolve_path
from ..utils.provenance import stamped

LOGS = resolve_path("logs")
OUT = resolve_path("tables")
MANIFEST = LOGS / "organism_measurement_audit_manifest.json"
PASSAGES = LOGS / "organism_measurement_audit_passages_manifest.json"
HUMAN = LOGS / "organism_measurement_audit_human.csv"
# the parser kind each q1 answer corresponds to, for scoring agreement
Q1_TO_KIND = {"value": "value", "bound_only": "bound", "none": "none"}


def stratified(counts: dict, population: dict) -> dict:
    """counts: stratum -> (hits, n). -> weighted proportion with a 95% interval."""
    N = sum(population.values())
    est = var = 0.0
    parts = {}
    for h, (hits, n) in sorted(counts.items()):
        Nh = population[h]
        if not n:
            continue
        p = hits / n
        w = Nh / N
        fpc = 1 - n / Nh
        v = (p * (1 - p) / (n - 1) * fpc) if n > 1 else 0.0
        est += w * p
        var += (w ** 2) * v
        parts[h] = {"population": Nh, "weight": w, "n": n, "hits": hits, "rate": p,
                    "finite_population_correction": fpc}
    se = math.sqrt(var)
    unweighted_n = sum(n for _, n in counts.values())
    unweighted = sum(h for h, _ in counts.values()) / unweighted_n if unweighted_n else None
    return {"weighted_estimate": est, "se": se,
            "ci95": [max(0.0, est - 1.96 * se), min(1.0, est + 1.96 * se)],
            "unweighted_estimate": unweighted,
            "weighted_minus_unweighted": (est - unweighted) if unweighted is not None else None,
            "population_total": N, "per_stratum": parts}


def read_rows(path):
    with open(path, encoding="utf-8-sig") as fh:
        body = "".join(l for l in fh if not l.startswith("#"))
    return {r["item_id"]: r for r in csv.DictReader(io.StringIO(body))}


def main() -> None:
    man = json.loads(MANIFEST.read_text(encoding="utf-8"))
    items, population = man["items"], man["population"]
    if not HUMAN.exists():
        raise SystemExit(
            f"{HUMAN.relative_to(REPO_ROOT)} does not exist: the 120-row audit has not been "
            f"returned.\nThis producer scores it; it does not estimate from a partial sheet. "
            f"The sheet to fill is\n  data/raw/audit/organism_measurement_audit_sheet_with_passages.csv")
    rows = read_rows(HUMAN)
    missing = sorted(set(items) - set(rows))
    assert not missing, f"labels missing for {len(missing)} items: {missing[:8]}"

    passages = json.loads(PASSAGES.read_text(encoding="utf-8"))["rows"] if PASSAGES.exists() else {}
    q1_agree, q2_yes, q1_unclear = defaultdict(lambda: [0, 0]), defaultdict(lambda: [0, 0]), Counter()
    no_pmid, not_checked, by_answer = Counter(), Counter(), Counter()
    for iid, it in items.items():
        r = rows[iid]
        h = it["stratum"]
        q1 = (r.get("q1_measurement_in_record") or "").strip().lower()
        q2 = (r.get("q2_measurement_in_cited_article") or "").strip().lower()
        by_answer[f"q1|{q1}"] += 1
        by_answer[f"q2|{q2}"] += 1
        if q1 == "unclear":
            q1_unclear[h] += 1
        else:
            q1_agree[h][1] += 1
            q1_agree[h][0] += Q1_TO_KIND.get(q1) == it["parser_kind"]
        if q2 == "no_pmid":
            no_pmid[h] += 1
        elif q2 == "not_checked":
            not_checked[h] += 1
        elif q2 in ("yes", "no"):
            q2_yes[h][1] += 1
            q2_yes[h][0] += q2 == "yes"

    summary = {
        "design": "stratified, 30 per stratum; the unweighted 120-row mean is not an estimate "
                  "because the strata have populations 346/105/133/299",
        "estimator": "p = sum_h (N_h/N) p_h, with the finite population correction (1 - n_h/N_h)",
        "population": population,
        "answers": dict(sorted(by_answer.items())),
        "q1_parser_agreement": stratified({h: tuple(v) for h, v in q1_agree.items()}, population),
        "q1_unclear_by_stratum": dict(q1_unclear),
        "q2_article_reports_measurement": stratified({h: tuple(v) for h, v in q2_yes.items()},
                                                     population),
        "q2_excluded": {"no_pmid": dict(no_pmid), "not_checked": dict(not_checked),
                        "note": "rows with no PMID anywhere are their own category (methods 0.3b) "
                                "and are not counted as 'no'"},
        "passage_coverage_at_draw": {k: v for k, v in
                                     Counter(r["article_source"] for r in passages.values()).items()}
        if passages else None,
    }
    with atomic_open(OUT / "organism_audit_score.json") as fh:
        json.dump(stamped(summary), fh, indent=2, ensure_ascii=False)
    for name in ("q1_parser_agreement", "q2_article_reports_measurement"):
        s = summary[name]
        print(f"{name}: weighted {s['weighted_estimate']:.3f} "
              f"[{s['ci95'][0]:.3f}, {s['ci95'][1]:.3f}]  "
              f"unweighted {s['unweighted_estimate']:.3f} "
              f"(difference {s['weighted_minus_unweighted']:+.3f})")
        for h, p in sorted(s["per_stratum"].items()):
            print(f"    {h:18s} {p['hits']}/{p['n']} = {p['rate']:.3f}  weight {p['weight']:.3f}")
    print("-> organism_audit_score.json")


if __name__ == "__main__":
    main()
