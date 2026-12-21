"""The matching rule and its permutation null.

unit        one (UPPER sequence, canonical species) pair
population  pairs whose snapshot MIC rows are bounds only (`>X`) and that the dataset also holds
stored side every value the dataset holds for the pair, in µM
bound side  every `>X` bound of the pair, in µM (µg/ml through the average mass)
match       any stored value within ±tol of any bound: |stored / bound - 1| <= tol
null        the stored-value lists are permuted among the same pairs (a list moves as one unit); each pair's bounds
            are tested against the list it receives; one set of permutations serves every tolerance
"""

from __future__ import annotations

from collections import Counter

import numpy as np

from .chem import UNIT_CLASS, to_um

VALUE_KINDS = ("value", "range", "bound_lt")


def pair_class(rows) -> str:
    kinds = {k for k, _, _ in rows}
    has_b, has_v = "bound_gt" in kinds, bool(kinds & set(VALUE_KINDS))
    return "pure_bound" if has_b and not has_v else "coexisting" if has_b else "values_only"


def build_items(stored: dict, snapshot_pairs: dict):
    """-> (items, counts). An item is one pure-bound pair with a positive stored value and a positive bound."""
    counts = Counter()
    items = []
    for key, vals in stored.items():
        rows = snapshot_pairs.get(key)
        if not rows:
            counts["dataset_pair_without_a_snapshot_mic_row"] += 1
            continue
        cls = pair_class(rows)
        counts[f"dataset_pair_is_{cls}_in_the_snapshot"] += 1
        if cls != "pure_bound":
            continue
        bounds = []
        for k, x, u in rows:
            if k != "bound_gt":
                continue
            um = to_um(x, u, key[0]) if u else None
            if um is None or um <= 0:
                counts["bound_rows_not_convertible_to_uM"] += 1
                continue
            bounds.append((um, UNIT_CLASS[u], x, u))
        if not bounds:
            counts["pure_bound_pairs_with_no_convertible_bound"] += 1
            continue
        items.append({"key": key, "stored": sorted({v[0] for v in vals}), "stored_with_class": sorted(set(vals)),
                      "bounds": sorted(set(bounds))})
    return items, dict(counts)


def _pad(lists):
    k = max(len(x) for x in lists)
    a = np.full((len(lists), k), np.nan)
    for i, x in enumerate(lists):
        a[i, :len(x)] = x
    return a


def _min_rel_rows(S, B, budget=4_000_000):
    """Row-wise min over stored and bound slots of |s / b - 1| (inf where a slot is padding)."""
    m = S.shape[0]
    out = np.full(m, np.inf)
    step = max(1, budget // max(1, S.shape[1] * B.shape[1]))
    with np.errstate(invalid="ignore", divide="ignore"):
        for lo in range(0, m, step):
            r = np.abs(S[lo:lo + step, :, None] / B[lo:lo + step, None, :] - 1)
            r = np.where(np.isnan(r), np.inf, r)
            out[lo:lo + step] = r.reshape(r.shape[0], -1).min(axis=1)
    return out


def _min_rel_matrix(S, B):
    n = S.shape[0]
    E = np.full((n, n), np.inf, dtype=np.float32)
    with np.errstate(invalid="ignore", divide="ignore"):
        for a in range(S.shape[1]):
            for c in range(B.shape[1]):
                for lo in range(0, n, 1024):
                    rel = np.abs(S[lo:lo + 1024, a][:, None] / B[:, c][None, :] - 1)
                    rel = np.where(np.isnan(rel), np.inf, rel)
                    np.minimum(E[lo:lo + 1024], rel.astype(np.float32), out=E[lo:lo + 1024])
    return E


def evaluate(items, tolerances, draws=2000, seed=20261218, max_matrix_pairs=12000):
    """-> {tol: {n, matches, rate, null_rate_mean, null_rate_p97.5, null_rate_max}} plus a 'method' note."""
    n = len(items)
    if n < 2:
        return None
    S = _pad([i["stored"] for i in items])
    B = _pad([[b[0] for b in i["bounds"]] for i in items])
    rng = np.random.default_rng(seed)
    hits = {t: np.empty(draws) for t in tolerances}
    method = "matrix" if n <= max_matrix_pairs else "per-draw"
    if method == "matrix":
        E = _min_rel_matrix(S, B)
        idx = np.arange(n)
        masks = {t: E <= t for t in tolerances}
        obs = {t: int(masks[t][idx, idx].sum()) for t in tolerances}
        for d in range(draws):
            p = rng.permutation(n)
            for t in tolerances:
                hits[t][d] = masks[t][p, idx].sum()
    else:
        e0 = _min_rel_rows(S, B)
        obs = {t: int((e0 <= t).sum()) for t in tolerances}
        for d in range(draws):
            e = _min_rel_rows(S[rng.permutation(n)], B)
            for t in tolerances:
                hits[t][d] = (e <= t).sum()
    out = {}
    for t in tolerances:
        out[t] = {"tolerance_relative": t, "n": n, "matches": obs[t], "rate": obs[t] / n,
                  "null_rate_mean": float(hits[t].mean() / n),
                  "null_rate_p97.5": float(np.percentile(hits[t], 97.5) / n),
                  "null_rate_max": float(hits[t].max() / n), "draws": draws, "seed": seed}
    return out, method


def split_by_bound_unit(items, tolerances):
    """Observed matches split by the unit class DBAASP recorded for the bounds (molar, mass, or both)."""
    cls = [("+".join(sorted({b[1] for b in i["bounds"]}))) for i in items]
    S = _pad([i["stored"] for i in items])
    B = _pad([[b[0] for b in i["bounds"]] for i in items])
    e = _min_rel_rows(S, B)
    out = {}
    for t in tolerances:
        out[t] = {c: {"n": cls.count(c), "matches": int(sum(1 for k, x in zip(cls, e) if k == c and x <= t))}
                  for c in sorted(set(cls))}
    return out


def flag_unit_conversion(items, tol):
    """Pairs whose stored value matches a censored bound only through a unit conversion.

    A dataset number is in a unit class (molar or mass; from the layout). A snapshot bound is in a unit class too.
    When they differ, matching them required converting the bound between classes with a peptide mass, which is
    where a bound acquires a mass-dependent value. `converted` = every matching bound crossed classes;
    `partly` = some did and some did not; `not_converted` = every matching bound is in the dataset's own class.
    """
    rows = []
    for it in items:
        hits = [(s, sc, b) for s, sc in it["stored_with_class"] for b in it["bounds"] if abs(s / b[0] - 1) <= tol]
        if not hits:
            continue
        crossed = [sc != b[1] for s, sc, b in hits]
        status = "converted" if all(crossed) else "partly" if any(crossed) else "not_converted"
        s, sc, b = min(hits, key=lambda h: abs(h[0] / h[2][0] - 1))
        rows.append({"sequence": it["key"][0], "species": it["key"][1], "status": status,
                     "snapshot_bound": f">{b[2]:g} {b[3]}", "bound_uM": b[0], "dataset_uM": s,
                     "dataset_unit_class": sc, "bound_unit_class": b[1], "relative_error": abs(s / b[0] - 1)})
    return rows
