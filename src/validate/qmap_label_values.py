"""How concentrated are QMAP's bound-derived labels, against the rest?

A label that encodes ">X" as the point value X inherits the tested ceiling of the
assay, and assays use a small set of round ceilings (64, 100, 128, 200 ...). If the
bound-derived labels sit on a few values far more than value-derived labels do,
the test set partly scores whether a model predicts the ceiling convention, not
potency. That is measurable from the released labels alone; no model is needed.

Population: QMAP released labels joined to our DBAASP snapshot (qmap_label_audit:
DBAASP id, sequence check, canonical species).
  bound-derived  class pure_bound (every MIC row for that peptide x species is ">X")
  value-derived  classes values_only, coexisting, bound_and_higher_values (at
                 least one measured value row); values_only is also reported alone
  excluded       no_mic_row (no rows to classify) and unjoined labels
Test = the peptide is in any of QMAP's five test splits (the 35,361 / 8,405
denominators of qmap_label_audit).

Value: QMAP's released consensus label (µM, the third element of [min, max,
mean]), rounded to 4 significant figures so float noise does not split a value.
Unit: the original DBAASP unit of the rows behind the label (bound rows for
bound-derived labels, all MIC rows otherwise): µM, µg/ml, mixed, other.

Concentration statistics per group: share of labels on the 1 / 5 / 10 most
common values, number of distinct values, effective number of values
(exp of Shannon entropy), and the top ten values with counts.
Pooling control: QMAP's label is the mean of the pooled rows, so a value-derived
label backed by several rows is scattered by averaging alone. The *_single_row
groups keep labels backed by exactly one DBAASP MIC row, on both sides.
Top-k is chosen per group, so the comparison is also made against a fixed set:
CEILINGS, the round two-fold and decimal ceilings an assay stops at, fixed here
and not read off either group's distribution. Reported with Wilson intervals and
the difference with a Newcombe interval.
Secondary: the same for the source bound in its native unit (">128 µg/ml" -> 128).

    .venv\\Scripts\\python.exe -m src.validate.qmap_label_values
"""

from __future__ import annotations

import math
from collections import Counter, defaultdict

from ..utils.atomic import atomic_open
from ..utils.config import resolve_path
from ..utils.provenance import stamped
from .qmap_label_audit import classify, load_qmap, load_snapshot

OUT = resolve_path("tables") / "ref3_orgmap"
VALUE_DERIVED = ("values_only", "coexisting", "bound_and_higher_values")
# Round ceilings a broth-dilution assay stops at: the two-fold series and the
# decimal series. Fixed in advance, not read off either group's distribution.
CEILINGS = (16.0, 32.0, 64.0, 128.0, 256.0, 512.0, 1024.0,
            10.0, 20.0, 25.0, 50.0, 100.0, 200.0, 250.0, 500.0, 1000.0)


def sig(x: float, n: int = 4) -> float:
    if x == 0 or not math.isfinite(x):
        return x
    return round(x, n - 1 - int(math.floor(math.log10(abs(x)))))


def unit_group(units) -> str:
    u = {(x or "").replace("μ", "µ") for x in units}
    if u == {"µM"}:
        return "uM"
    if u == {"µg/ml"}:
        return "ug_per_ml"
    if len(u) > 1 and u <= {"µM", "µg/ml", "nM", "mM"}:
        return "mixed"
    return "other"


def wilson(k: int, n: int, z: float = 1.96):
    if not n:
        return None, None
    p, d = k / n, 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def newcombe(k1, n1, k2, n2):
    """95% interval for p1 - p2 (Newcombe's hybrid-score method)."""
    l1, u1 = wilson(k1, n1)
    l2, u2 = wilson(k2, n2)
    d = k1 / n1 - k2 / n2
    return d, d - math.sqrt((k1 / n1 - l1) ** 2 + (u2 - k2 / n2) ** 2), \
        d + math.sqrt((u1 - k1 / n1) ** 2 + (k2 / n2 - l2) ** 2)


def concentration(values) -> dict:
    c = Counter(values)
    n = sum(c.values())
    if not n:
        return {"n": 0}
    top = c.most_common()
    ent = -sum(v / n * math.log(v / n) for v in c.values())
    on_ceiling = sum(1 for v in values if v in CEILINGS)
    lo, hi = wilson(on_ceiling, n)
    return {"n": n,
            "top1_share": top[0][1] / n,
            "top5_share": sum(v for _, v in top[:5]) / n,
            "top10_share": sum(v for _, v in top[:10]) / n,
            "distinct_values": len(c),
            "effective_number_of_values": math.exp(ent),
            "on_fixed_ceiling_set": on_ceiling,
            "on_fixed_ceiling_set_share": on_ceiling / n,
            "on_fixed_ceiling_set_ci95": [lo, hi],
            "top10": [[k, v] for k, v in top[:10]]}


def main() -> None:
    q, splits = load_qmap()
    ours = load_snapshot()
    vals = defaultdict(list)     # (scope, group, unit) -> released label values
    native = defaultdict(list)   # (scope, unit) -> source bound values, native unit
    n_cls = Counter()
    for e in q:
        mine = ours.get(e["id"])
        for sp, lab in (e.get("targets") or {}).items():
            k = classify(mine, e["sequence"], sp)
            scopes = ("all", "test") if e["id"] in splits else ("all",)
            for sc in scopes:
                n_cls[(sc, k)] += 1
            if k == "pure_bound":
                group = "bound_derived"
            elif k in VALUE_DERIVED:
                group = "value_derived"
            else:
                continue
            rows = mine[1][sp.lower().strip()]
            src = [r for r in rows if r[0] == "bound_gt"] if group == "bound_derived" else rows
            unit = unit_group(r[2] for r in src)
            v = sig(float(lab[2]))
            # Pooling control: a label backed by one DBAASP row is not a mean of
            # several values, so averaging cannot scatter it.
            single = len(rows) == 1
            for sc in scopes:
                for u in (unit, "any"):
                    vals[(sc, group, u)].append(v)
                    if k == "values_only":
                        vals[(sc, "values_only", u)].append(v)
                    if single:
                        vals[(sc, group + "_single_row", u)].append(v)
                if group == "bound_derived":
                    for u in (unit, "any"):
                        native[(sc, u)].extend(sig(r[1][0]) for r in src)

    table = {f"{sc}|{g}|{u}": concentration(v) for (sc, g, u), v in sorted(vals.items())}
    native_table = {f"{sc}|{u}": concentration(v) for (sc, u), v in sorted(native.items())}
    assert table["all|bound_derived|any"]["n"] == n_cls[("all", "pure_bound")] == 13528
    assert table["test|bound_derived|any"]["n"] == n_cls[("test", "pure_bound")] == 8405
    summary = {
        "population": "QMAP released labels joined to our DBAASP snapshot (qmap_label_audit join)",
        "join_key": "(DBAASP numeric id, sequence check, canonical species)",
        "value": "released consensus label in uM, rounded to 4 significant figures",
        "unit": "original DBAASP unit of the rows behind the label",
        "groups": {"bound_derived": "pure_bound", "value_derived": list(VALUE_DERIVED),
                   "values_only": "values_only", "excluded": "no_mic_row, unjoined"},
        "class_counts": {f"{sc}|{k}": v for (sc, k), v in sorted(n_cls.items())},
        "fixed_ceiling_set": list(CEILINGS),
        "fixed_ceiling_set_difference": {
            f"{sc}|{u}|{suffix or 'all_rows'}": dict(zip(
                ("bound_derived_share", "value_derived_share", "difference", "ci95_low", "ci95_high"),
                (table[f"{sc}|bound_derived{suffix}|{u}"]["on_fixed_ceiling_set_share"],
                 table[f"{sc}|value_derived{suffix}|{u}"]["on_fixed_ceiling_set_share"],
                 *newcombe(table[f"{sc}|bound_derived{suffix}|{u}"]["on_fixed_ceiling_set"],
                           table[f"{sc}|bound_derived{suffix}|{u}"]["n"],
                           table[f"{sc}|value_derived{suffix}|{u}"]["on_fixed_ceiling_set"],
                           table[f"{sc}|value_derived{suffix}|{u}"]["n"]))))
            for sc in ("all", "test") for u in ("any", "uM", "ug_per_ml") for suffix in ("", "_single_row")},
        "released_label_concentration": table,
        "source_bound_native_unit_concentration": native_table,
    }
    with atomic_open(OUT / "qmap_label_values.json") as fh:
        import json
        json.dump(stamped(summary), fh, indent=2, ensure_ascii=False)
    for key in sorted(table):
        t = table[key]
        print(f"{key:42s} n={t['n']:6d} top1={t['top1_share']:.3f} top5={t['top5_share']:.3f} "
              f"top10={t['top10_share']:.3f} distinct={t['distinct_values']:5d} "
              f"eff={t['effective_number_of_values']:8.1f}")
    print("-> ref3_orgmap/qmap_label_values.json")


if __name__ == "__main__":
    main()
