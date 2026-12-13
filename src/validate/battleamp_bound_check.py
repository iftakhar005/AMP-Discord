"""BATTLE-AMP (Szymczak et al., Brief Bioinform 27(6):bbag649, 2026): does its released data carry a
DBAASP bound as a value, and is a sub-threshold bound labelled active?

STATED TEST (set before the data were read). BATTLE-AMP labels a peptide active when its minimum MIC
over the qualifying DBAASP rows is <= 32 µg/ml and inactive when it is >= 128 µg/ml (supplement S1).
The pipeline's cleaning step keeps a row when its `concentration` is non-empty (not when it is numeric),
and the classification step takes the minimum of the `activity` column. If `activity` holds the number
with the relation removed, a record `>16 µg/ml` is the value 16 and the peptide is labelled active.
Prediction: such peptides exist in the released tables. It FAILS if no released row has a `>` relation
with an `activity` value at or below 32, or if every active label also rests on a non-bound row.
Nothing here says what the authors intended or whether any model result depends on it.

Inputs are read, never run: a clone of github.com/szczurek-lab/battleamp-snakemake (commit recorded in the
artefact), passed as a path. Only `data/dbaasp/dbaasp_activity.csv` and `data/activity/**/*.csv` are read.

  A  the filtered population: rows by relation of the `concentration` string; for `>` rows, where the
     `activity` value falls against 32 and 128 µg/ml; whether `activity` equals the stated number.
  B  per released classification table: peptides labelled active, and those whose active label rests
     ONLY on `>` rows (every row at or below 32 is a bound), split by bound < 32 and bound = 32.
  C  the two MIC-regression tables: peptides whose target (minimum activity) is set by `>` rows only.
  D  the prevalence check used on the other five artefacts: on (sequence, species) pairs where our
     DBAASP snapshot holds only `>X` rows, does the table's value equal the bound (5%, mass in µg/ml),
     against a null that shuffles the table's values among those pairs? Control: pairs with values only.

    .venv\\Scripts\\python.exe -m src.validate.battleamp_bound_check <battleamp clone dir>
"""

from __future__ import annotations

import csv
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from ..utils.atomic import atomic_open
from ..utils.config import resolve_path
from ..utils.provenance import require_fixed_map, stamped

OUT = resolve_path("tables") / "ref3_orgmap"
ACTIVE_MAX, INACTIVE_MIN = 32.0, 128.0
TOL = 0.05
SEED = 20261217
DRAWS = 2000


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def rel_of(conc, parse_rel):
    """-> 'gt' | 'lt' | 'range' | 'eq' | None for a concentration string."""
    try:
        r, _ = parse_rel(conc)
    except Exception:
        return None
    return r


def read_csv(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def peptide_summary(rows, parse_rel):
    """rows of one peptide in one table -> (min activity, label, rows at/below 32, ...)."""
    acts = [(f(r["activity"]), rel_of(r["concentration"], parse_rel), r) for r in rows]
    acts = [a for a in acts if a[0] is not None]
    return acts


def classification_table(path, parse_rel):
    rows = read_csv(path)
    by = defaultdict(list)
    label = {}
    for r in rows:
        by[r["id"]].append(r)
        lab = (r.get("class") or "").strip()
        if lab in ("1", "1.0", "0", "0.0"):
            label[r["id"]] = int(float(lab))
    out = Counter()
    ex = []
    for pid, rs in by.items():
        acts = peptide_summary(rs, parse_rel)
        if not acts:
            continue
        m = min(a[0] for a in acts)
        lab = label.get(pid)
        out["peptides"] += 1
        if lab == 1:
            out["labelled_active"] += 1
            assert m <= ACTIVE_MAX, (path, pid, m)
            low = [a for a in acts if a[0] <= ACTIVE_MAX]
            only_b = all(a[1] == "gt" for a in low)
            if only_b:
                out["active_only_through_gt_rows"] += 1
                below = all(a[0] < ACTIVE_MAX for a in low)
                out["active_only_through_gt_rows_all_below_32"] += below
                out["active_only_through_gt_rows_some_equal_32"] += not below
                if len(ex) < 6:
                    ex.append({"id": pid, "sequence": rs[0]["sequence"], "rows_at_or_below_32": [
                        {"concentration": a[2]["concentration"], "unit": a[2]["unit"], "activity_ug_ml": a[0],
                         "species": a[2]["targetSpecies"]} for a in low][:4]})
            if all(a[1] == "gt" for a in acts):
                out["active_and_every_row_is_gt"] += 1
        elif lab == 0:
            out["labelled_inactive"] += 1
            if all(a[1] == "gt" for a in acts if a[0] == m):
                out["inactive_whose_minimum_is_set_by_gt_rows"] += 1
        else:
            out["unlabelled_grey_zone_or_none"] += 1
    out["rows"] = len(rows)
    out["rows_gt"] = sum(1 for r in rows if rel_of(r["concentration"], parse_rel) == "gt")
    return dict(out), ex


def regression_table(rows_path, mic_path, parse_rel):
    rows = read_csv(rows_path)
    mic = {r["id"]: f(r["MIC"]) for r in read_csv(mic_path)}          # ids carry a DBAASP_ prefix
    by = defaultdict(list)
    for r in rows:
        by[r["id"]].append(r)
    out = Counter()
    for pid, rs in by.items():
        acts = peptide_summary(rs, parse_rel)
        if not acts:
            continue
        m = min(a[0] for a in acts)
        out["peptides"] += 1
        stored = mic.get("DBAASP_" + pid)
        out["target_equals_minimum_activity"] += (stored is not None and abs(stored - m) <= 1e-9 * max(1, m))
        at_min = [a for a in acts if abs(a[0] - m) <= 1e-9 * max(1, m)]
        if all(a[1] == "gt" for a in at_min):
            out["target_set_by_gt_rows_only"] += 1
            out["target_set_by_gt_rows_only_and_at_or_below_32"] += (m <= ACTIVE_MAX)
        if all(a[1] == "gt" for a in acts):
            out["every_row_is_gt"] += 1
    out["peptides_in_mic_table"] = len(mic)
    return dict(out)


def main() -> None:
    from .recompute_orgmap import patch
    patch()
    require_fixed_map(__name__)
    from ..conflict.organism import normalise
    from .ampbench_bound_scan import dbaasp_pairs, pair_class
    from .laundering_check import parse_rel
    from .qmap_label_audit import mw

    root = Path(sys.argv[1])
    data = root / "data"
    commit = subprocess.run(["git", "-C", str(root), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    out = {"source": {"repository": "szczurek-lab/battleamp-snakemake", "commit": commit,
                      "files_read": "data/dbaasp/dbaasp_activity.csv; data/activity/**/*.csv"},
           "thresholds_ug_per_ml": {"active_max": ACTIVE_MAX, "inactive_min": INACTIVE_MIN}}

    # ---- A. the filtered population
    pop = read_csv(data / "dbaasp" / "dbaasp_activity.csv")
    byrel, gt = Counter(), Counter()
    for r in pop:
        rel = rel_of(r["concentration"], parse_rel)
        byrel[rel or "unparsed"] += 1
        if rel == "gt":
            a = f(r["activity"])
            if a is None:
                gt["activity_missing"] += 1
                continue
            gt["rows"] += 1
            gt["activity_below_32"] += a < ACTIVE_MAX
            gt["activity_equal_32"] += a == ACTIVE_MAX
            gt["activity_32_to_128_exclusive"] += ACTIVE_MAX < a < INACTIVE_MIN
            gt["activity_at_or_above_128"] += a >= INACTIVE_MIN
            u = (r["unit"] or "").replace("μ", "µ")
            m = re.search(r"\d+(?:\.\d+)?", r["concentration"].replace(",", "."))
            if u == "µg/ml" and m:
                gt["ugml_rows"] += 1
                gt["ugml_rows_activity_equals_the_stated_number"] += abs(a - float(m.group(0))) <= 1e-6 * max(1, a)
            if u == "µM":
                gt["uM_rows"] += 1
                gt["uM_rows_activity_above_the_stated_number"] += (m is not None and a > float(m.group(0)))
    out["A_filtered_population"] = {
        "rows": len(pop), "by_relation_of_concentration": dict(byrel), "gt_rows": dict(gt),
        "gt_rows_by_unit": dict(Counter((r["unit"] or "none") for r in pop if rel_of(r["concentration"], parse_rel) == "gt"))}

    # ---- B. released classification tables
    tables = [("broad", data / "activity" / "broad.csv"), ("gramplus", data / "activity" / "gramplus.csv"),
              ("gramminus", data / "activity" / "gramminus.csv")]
    for sub in ("species", "strain"):
        for p in sorted((data / "activity" / sub).glob("*.csv")):
            if not p.stem.endswith("_mic"):
                tables.append((f"{sub}/{p.stem}", p))
    out["B_classification_tables"] = {}
    examples = {}
    for name, p in tables:
        res, ex = classification_table(p, parse_rel)
        out["B_classification_tables"][name] = res
        if name == "broad":
            examples = ex
    out["B_examples_in_broad"] = examples

    # ---- C. regression tables
    out["C_regression_tables"] = {}
    for stem in ("escherichiacoliatcc25922", "staphylococcusaureusatcc25923"):
        d = data / "activity" / "strain"
        out["C_regression_tables"][stem] = regression_table(d / f"{stem}.csv", d / f"{stem}_mic.csv", parse_rel)

    # ---- D. prevalence check on our snapshot's pure-bound pairs (species-level tables)
    ours = dbaasp_pairs()
    stored = defaultdict(list)                                       # (UPPER sequence, canonical species) -> [µg/ml]
    for p in sorted((data / "activity" / "species").glob("*.csv")):
        if p.stem.endswith("_mic"):
            continue
        for r in read_csv(p):
            o = normalise(r["species"])
            a = f(r["activity"])
            if o.rank == "species" and a is not None:
                stored[(r["sequence"].upper(), o.canonical)].append(a)

    def to_ugml(x, unit, seq):
        u = (unit or "").replace("μ", "µ")
        if u == "µg/ml":
            return x
        if u == "µM":
            m_ = mw(seq)
            return x * m_ / 1000 if m_ else None
        return None

    def near(a, b):
        return b and b > 0 and abs(a / b - 1) <= TOL

    pb, ctl = [], []
    for key, rows in ours.items():
        if key not in stored:
            continue
        c = pair_class(rows)
        if c == "pure_bound":
            b = [to_ugml(x, u, key[0]) for k, x, u in rows if k == "bound_gt"]
            b = [v for v in b if v]
            if b:
                pb.append((min(stored[key]), b))
        elif c == "values_only":
            v = [to_ugml(x, u, key[0]) for k, x, u in rows if k in ("value", "range", "bound_lt")]
            v = [x for x in v if x]
            if v:
                ctl.append((min(stored[key]), [min(v)]))
    hit = sum(any(near(s, x) for x in b) for s, b in pb)
    rng = np.random.default_rng(SEED)
    svals = [s for s, _ in pb]
    null = [sum(any(near(svals[i], x) for x in pb[j][1]) for j, i in enumerate(rng.permutation(len(pb))))
            for _ in range(DRAWS)]
    out["D_prevalence_on_our_pure_bound_pairs"] = {
        "join_key": "(UPPER sequence, canonical species); the table's value is the minimum activity over its rows for that species",
        "our_snapshot_pairs_of_the_five_species_present_in_the_table": {"pure_bound": len(pb), "values_only": len(ctl)},
        "value_within_5pct_of_a_bound": hit, "share": hit / len(pb) if pb else None,
        "null_mean": float(np.mean(null)) if null else None, "null_p97_5": float(np.percentile(null, 97.5)) if null else None,
        "null_max": int(max(null)) if null else None,
        "control_values_only_pairs_within_5pct_of_the_minimum_value": {
            "n": len(ctl), "hits": sum(near(s, v[0]) for s, v in ctl),
            "note": "their pull and ours differ, so this is the ceiling the test can reach"}}

    with atomic_open(OUT / "battleamp_bound_check.json") as fh:
        import json
        json.dump(stamped(out), fh, indent=2, ensure_ascii=False, default=str)
    print(json.dumps({k: out[k] for k in ("A_filtered_population", "C_regression_tables",
                                          "D_prevalence_on_our_pure_bound_pairs")}, indent=1, default=str))
    print(json.dumps(out["B_classification_tables"]["broad"]), json.dumps(out["B_examples_in_broad"][:3], ensure_ascii=False))
    print("-> battleamp_bound_check.json")


if __name__ == "__main__":
    main()
