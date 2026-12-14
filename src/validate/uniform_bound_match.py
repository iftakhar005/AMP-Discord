"""One matching rule for every benchmark checked against DBAASP's bounds.

The six prevalence checks (ampbench_bound_scan, ecsa_bound_check, witten_bound_check, grampa_bound_check,
amp_corpus_bound_check, battleamp_bound_check) each fixed their own tolerance, key, stored-value statistic and
denominator, so their headline rates are not comparable with each other. This producer re-measures all six under
one rule and leaves the six artefacts and their producers untouched; the current figure is printed beside each new
one so the effect of the rule is visible, not replaced.

THE RULE
  unit         one (UPPER sequence, canonical species) pair. The species string of every source goes through one
               canonicaliser (the initial+epithet map used by witten_bound_check.v4_context, then organism.normalise,
               species rank only); the DBAASP side is dbaasp_pairs() from ampbench_bound_scan (our V4 snapshot).
  population   pairs whose DBAASP MIC rows are bounds only (`>X`, pair_class == "pure_bound"), that the source also
               holds, with at least one positive bound and one positive stored value after conversion to µM.
  stored side  EVERY stored value the source holds for that pair, in µM (duplicates collapsed).
  bound side   EVERY `>X` bound of the pair, in µM (µg/ml via our average-mass molecular weight, `qmap_label_audit.mw`).
  match        a pair matches when any stored value is within ±tol of any bound: |stored / bound - 1| <= tol.
               No geometric-mean candidate, no median, no minimum.
  windows      tol in {0.1%, 1%, 5%, 11%}, all reported; none is chosen.
  null         the stored-value LISTS are permuted among the same pairs (a pair's list moves as one unit, so a
               pair with three stored values keeps three), each pair's bounds are tested against the list it
               receives; 2,000 permutations, one set per source, the four windows read off the same permutations.
  scope        each source keeps its own species scope, stated per row (not forced to E. coli):
               AMPBench-MT every species the table holds; EC-SA E. coli only; Witten every species in DBAASP.data;
               GRAMPA the rows whose `database` is DBAASP; AMP corpus E. coli only; BATTLE-AMP the five species tables.
  mass         both sides are converted with the same function, so a µg/ml-native bound compared with a table that
               stores the same µg/ml number matches exactly, and a µM-native bound compared with a table that
               converted it with another mass model can differ by that model's mass difference (visible in the
               by_bound_native_unit block, which splits the observed matches by the unit DBAASP recorded).

    .venv\\Scripts\\python.exe -m src.validate.uniform_bound_match <ampbench.csv> <ecsa EC.csv> <Witten DBAASP.data> \\
        <grampa.csv> <corpus_export.json> <battleamp clone dir>
"""

from __future__ import annotations

import ast
import csv
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from ..utils.atomic import atomic_open
from ..utils.config import resolve_path
from ..utils.provenance import require_fixed_map, stamped

OUT = resolve_path("tables") / "ref3_orgmap"
TOLS = (0.001, 0.01, 0.05, 0.11)
SEED = 20261218
DRAWS = 2000
ECOLI = "escherichia coli"
WITTEN_UNIT = {"µM": "uM", "μM": "uM", "µg/ml": "ug", "μg/ml": "ug"}


def clean(vals):
    out = set()
    for v in vals:
        if v is not None:
            try:
                v = float(v)
            except (TypeError, ValueError):
                continue
            if math.isfinite(v) and v > 0:
                out.add(v)
    return sorted(out)


def pad(lists):
    k = max(len(x) for x in lists)
    a = np.full((len(lists), k), np.nan)
    for i, x in enumerate(lists):
        a[i, :len(x)] = x
    return a


def min_rel_error(stored_lists, bound_lists):
    """E[i, j] = min over stored values of pair i and bounds of pair j of |stored / bound - 1|."""
    S, B = pad(stored_lists), pad(bound_lists)
    n = len(stored_lists)
    E = np.full((n, n), np.inf, dtype=np.float32)
    with np.errstate(invalid="ignore", divide="ignore"):
        for a in range(S.shape[1]):
            for c in range(B.shape[1]):
                for lo in range(0, n, 1024):
                    rel = np.abs(S[lo:lo + 1024, a][:, None] / B[:, c][None, :] - 1)
                    rel = np.where(np.isnan(rel), np.inf, rel)
                    np.minimum(E[lo:lo + 1024], rel.astype(np.float32), out=E[lo:lo + 1024])
    return E


def native_class(rows):
    units = set()
    for k, _, u in rows:
        if k == "bound_gt":
            u = (u or "").replace("μ", "µ")
            units.add("molar" if u in ("µM", "nM", "mM") else "mass" if u == "µg/ml" else "other")
    return "+".join(sorted(units)) or "none"


def analyse(name, scope, stored, pairs, pair_class, to_um, current, extra=None):
    """stored: (sequence, species) -> [µM values]. Returns the result block for one source."""
    cls = Counter()
    items = []
    for key, vals in stored.items():
        rows = pairs.get(key)
        if not rows:
            cls["no_dbaasp_mic_pair"] += 1
            continue
        c = pair_class(rows)
        cls[c] += 1
        if c != "pure_bound":
            continue
        b = clean(to_um(x, u, key[0]) for k, x, u in rows if k == "bound_gt")
        s = clean(vals)
        if b and s:
            items.append((key, s, b, native_class(rows)))
    n = len(items)
    out = {"source": name, "scope": scope, "pairs_held_by_source_by_dbaasp_class": dict(cls),
           "n_pure_bound_pairs_in_test": n,
           "species_in_test": dict(Counter(k[1] for k, _, _, _ in items).most_common(8)),
           "n_species_in_test": len({k[1] for k, _, _, _ in items}),
           "pairs_with_more_than_one_stored_value": sum(len(s) > 1 for _, s, _, _ in items),
           "current_figure_beside": current}
    if extra:
        out.update(extra)
    if n < 2:
        out["windows"] = None
        return out
    E = min_rel_error([s for _, s, _, _ in items], [b for _, _, b, _ in items])
    idx = np.arange(n)
    masks = {t: (E <= t) for t in TOLS}
    diag = {t: masks[t][idx, idx] for t in TOLS}
    rng = np.random.default_rng(SEED)
    draws = {t: np.empty(DRAWS) for t in TOLS}
    for d in range(DRAWS):
        p = rng.permutation(n)
        for t in TOLS:
            draws[t][d] = masks[t][p, idx].sum()
    ncls = np.array([c for _, _, _, c in items])
    out["windows"] = {}
    for t in TOLS:
        hits = int(diag[t].sum())
        out["windows"][f"{t:g}"] = {
            "tolerance_relative": t, "n": n, "matches": hits, "rate": hits / n,
            "null_rate_mean": float(draws[t].mean() / n),
            "null_rate_p97.5": float(np.percentile(draws[t], 97.5) / n),
            "null_rate_max": float(draws[t].max() / n), "draws": DRAWS, "seed": SEED,
            "by_bound_native_unit": {c: {"n": int((ncls == c).sum()), "matches": int(diag[t][ncls == c].sum())}
                                     for c in sorted(set(ncls))}}
    return out


def main() -> None:
    from .recompute_orgmap import patch
    patch()
    require_fixed_map(__name__)
    from ..conflict.organism import normalise
    from .amp_corpus_bound_check import host
    from .ampbench_bound_scan import dbaasp_pairs, pair_class, to_um
    from .witten_bound_check import v4_context

    ab_path, ec_path, wi_path, gr_path, co_path, ba_root = (Path(a) for a in sys.argv[1:7])
    pairs = dbaasp_pairs()
    _, species_of = v4_context()

    def current(fname, fn):
        d = json.loads((OUT / fname).read_text(encoding="utf-8"))
        return fn(d)

    results = []

    # ---- AMPBench-MT
    ab = list(csv.DictReader(open(ab_path, encoding="utf-8")))
    strings = Counter(r["species"] for r in ab)
    canon_of = {s: species_of(s) for s in strings}
    plain = {s: (normalise(s).canonical if normalise(s).rank == "species" else None) for s in strings}
    by_canon = defaultdict(list)
    for s, c in canon_of.items():
        if c:
            by_canon[c].append(s)
    merged = {c: ss for c, ss in by_canon.items() if len(ss) > 1}
    stored = defaultdict(list)
    keyrows = Counter()
    for r in ab:
        c = canon_of[r["species"]]
        if c:
            stored[(r["sequence"].upper(), c)].append(10 ** (6 - float(r["pmic_median"])))
            keyrows[(r["sequence"].upper(), c)] += 1
    collapse = {
        "rows_in_table": len(ab), "distinct_species_strings": len(strings),
        "strings_resolving_to_a_canonical_species": sum(1 for c in canon_of.values() if c),
        "strings_not_resolving_at_species_rank": sum(1 for c in canon_of.values() if not c),
        "rows_on_unresolved_strings": sum(n for s, n in strings.items() if not canon_of[s]),
        "distinct_canonical_species": len(by_canon),
        "canonical_species_reached_by_more_than_one_string": len(merged),
        "strings_merged_into_another_string's_species": sum(len(v) - 1 for v in merged.values()),
        "strings_resolved_only_through_the_initial_epithet_map": sum(1 for s in strings if canon_of[s] and not plain[s]),
        "rows_on_merged_strings": sum(strings[s] for ss in merged.values() for s in ss),
        "keys_sequence_species": len(keyrows),
        "keys_holding_more_than_one_table_row": sum(1 for v in keyrows.values() if v > 1),
        "largest_merges": {c: sorted(ss)[:6] for c, ss in sorted(merged.items(), key=lambda kv: -len(kv[1]))[:8]}}
    results.append(analyse(
        "AMPBench-MT", "every species the table holds (species rank), all contributing sources", stored, pairs,
        pair_class, to_um,
        current("ampbench_bound_scan.json", lambda d: {
            "n": d["second_path_any_source_on_pure_bound_pairs"]["n_rows"],
            "matches": d["second_path_any_source_on_pure_bound_pairs"]["n_target_equals_bound"],
            "unit_of_n": "table rows", "window": "|dpMIC| <= 0.05 log10 (-10.9% / +12.2%)",
            "stored_statistic": "pmic_median vs the median of the bound pMICs",
            "null_mean_rate": d["second_path_any_source_on_pure_bound_pairs"]["null_rate_mean"]}),
        {"species_string_collapse": collapse}))

    # ---- EC-SA (E. coli only)
    stored = defaultdict(list)
    n_rows = 0
    for r in csv.DictReader(open(ec_path, encoding="utf-8")):
        n_rows += 1
        stored[(r["SEQUENCE"].strip().upper(), ECOLI)].append(float(r["EC_MIC"]))
    results.append(analyse(
        "EC-SA (BERT-AmPEP60 file)", "E. coli only", stored, pairs, pair_class, to_um,
        current("ecsa_bound_check.json", lambda d: {
            "n": d["pure_bound_rows"]["n"], "matches": d["pure_bound_rows"]["ec_mic_equals_the_bound"],
            "unit_of_n": "peptide rows (joined on DBAASP id)", "window": "+-5% relative, µM",
            "stored_statistic": "EC_MIC vs the median of the bounds", "null_mean_rate": d["pure_bound_rows"]["null_mean"]}),
        {"rows_in_file": n_rows}))

    # ---- Witten DBAASP.data
    data = ast.literal_eval(wi_path.read_text(encoding="utf-8"))
    stored = defaultdict(list)
    n_vals = n_nosp = n_badunit = n_nonnum = 0
    for seq, e in data.items():
        for (bact, strain), v in (e.get("bacteria") or {}).items():
            try:
                val = float(str(v["value"]).strip().rstrip("."))
            except (ValueError, KeyError):
                n_nonnum += 1
                continue
            sp = species_of(bact)
            if not sp:
                n_nosp += 1
                continue
            u = WITTEN_UNIT.get((v.get("unit") or "").strip())
            um = val if u == "uM" else to_um(val, "µg/ml", seq.upper()) if u == "ug" else None
            if um is None:
                n_badunit += 1
                continue
            n_vals += 1
            stored[(seq.upper(), sp)].append(um)
    results.append(analyse(
        "Witten DBAASP.data", "every species in the file (species rank)", stored, pairs, pair_class, to_um,
        current("witten_bound_check.json", lambda d: {
            "n": d["pure_bound_pairs"]["n"], "matches": d["pure_bound_pairs"]["stored_value_equals_a_bound"],
            "unit_of_n": "(DBAASP id, species) pairs", "window": "exact equality in the row's own unit",
            "stored_statistic": "any stored value vs any bound", "null_mean_rate": d["pure_bound_pairs"]["null_mean"]}),
        {"values_used": n_vals, "values_without_species": n_nosp, "values_without_convertible_unit": n_badunit,
         "values_non_numeric": n_nonnum}))

    # ---- GRAMPA (DBAASP-origin rows)
    stored = defaultdict(list)
    n_db = n_nosp = n_noval = 0
    from .grampa_bound_check import GIT_BLOB_SHA, git_blob_sha
    raw = gr_path.read_bytes()
    assert git_blob_sha(raw) == GIT_BLOB_SHA, "grampa.csv is not the blob the repository tree lists"
    for r in csv.DictReader(raw.decode("utf-8").splitlines()):
        if r["database"] != "DBAASP":
            continue
        n_db += 1
        sp = species_of(r["bacterium"])
        try:
            um = 10 ** float(r["value"])
        except (TypeError, ValueError):
            n_noval += 1
            continue
        if not sp:
            n_nosp += 1
            continue
        stored[(r["sequence"].strip().upper(), sp)].append(um)
    results.append(analyse(
        "GRAMPA grampa.csv", "rows whose database is DBAASP (species rank)", stored, pairs, pair_class, to_um,
        current("grampa_bound_check.json", lambda d: {
            "n": d["pure_bound_pairs"]["n"], "matches": d["pure_bound_pairs"]["stored_value_within_5pct_of_a_bound"],
            "unit_of_n": "(DBAASP id, species) pairs", "window": "+-5% relative, µM",
            "stored_statistic": "any stored value vs any bound", "null_mean_rate": d["pure_bound_pairs"]["null_mean"]}),
        {"dbaasp_origin_rows": n_db, "rows_without_value": n_noval, "rows_without_species": n_nosp}))

    # ---- AMP corpus (E. coli only): all rows, and the DBAASP-only subset
    ex = json.loads(co_path.read_text(encoding="utf-8"))
    hosts = defaultdict(set)
    for seq, _, url, _ in ex["records"]:
        hosts[seq].add(host(url))
    allrows, only = defaultdict(list), defaultdict(list)
    for seq, val in ex["corpus"]:
        allrows[(seq, ECOLI)].append(10 ** val)
        if hosts.get(seq) == {"DBAASP"}:
            only[(seq, ECOLI)].append(10 ** val)
    cur_c = json.loads((OUT / "amp_corpus_bound_check.json").read_text(encoding="utf-8"))
    results.append(analyse(
        "AMP corpus, all rows", "E. coli only", allrows, pairs, pair_class, to_um, {
            "n": cur_c["whole_corpus"]["all_pure_bound_with_candidates"]["n"],
            "matches": cur_c["whole_corpus"]["all_pure_bound_with_candidates"]["carry_bound"],
            "unit_of_n": "corpus rows", "window": "+-5% relative, µM",
            "stored_statistic": "the label vs each bound and their geometric mean",
            "null_mean_rate": cur_c["nulls"]["all_pure_bound"]["null_mean"]}))
    results.append(analyse(
        "AMP corpus, DBAASP-only rows", "E. coli only; rows whose every source host is DBAASP", only, pairs,
        pair_class, to_um, {
            "n": cur_c["whole_corpus"]["dbaasp_only_pure_bound"]["n"],
            "matches": cur_c["whole_corpus"]["dbaasp_only_pure_bound"]["carry_bound"],
            "unit_of_n": "corpus rows", "window": "+-5% relative, µM",
            "stored_statistic": "the label vs each bound and their geometric mean",
            "null_mean_rate": cur_c["nulls"]["dbaasp_only_pure_bound"]["null_mean"]}))

    # ---- BATTLE-AMP (five species tables); read as data, nothing in the clone is executed
    stored = defaultdict(list)
    n_rows = n_nosp = 0
    for p in sorted((ba_root / "data" / "activity" / "species").glob("*.csv")):
        if p.stem.endswith("_mic"):
            continue
        for r in csv.DictReader(open(p, encoding="utf-8", newline="")):
            n_rows += 1
            sp = species_of(r["species"])
            try:
                a = float(r["activity"])
            except (TypeError, ValueError):
                continue
            if not sp:
                n_nosp += 1
                continue
            stored[(r["sequence"].strip().upper(), sp)].append(to_um(a, "µg/ml", r["sequence"].strip().upper()))
    results.append(analyse(
        "BATTLE-AMP species tables", "the five species tables (species rank)", stored, pairs, pair_class, to_um,
        current("battleamp_bound_check.json", lambda d: {
            "n": d["D_prevalence_on_our_pure_bound_pairs"]["our_snapshot_pairs_of_the_five_species_present_in_the_table"]["pure_bound"],
            "matches": d["D_prevalence_on_our_pure_bound_pairs"]["value_within_5pct_of_a_bound"],
            "unit_of_n": "(sequence, species) pairs", "window": "+-5% relative, µg/ml",
            "stored_statistic": "minimum activity over the table's rows vs any bound",
            "null_mean_rate": d["D_prevalence_on_our_pure_bound_pairs"]["null_mean"]
            / d["D_prevalence_on_our_pure_bound_pairs"]["our_snapshot_pairs_of_the_five_species_present_in_the_table"]["pure_bound"]}),
        {"table_rows_read": n_rows, "rows_without_species": n_nosp}))

    out = {"rule": __doc__.split("THE RULE")[1].split("    .venv")[0].strip(), "tolerances": list(TOLS),
           "sources": results}
    with atomic_open(OUT / "uniform_bound_match.json") as fh:
        json.dump(stamped(out), fh, indent=2, ensure_ascii=False, default=str)

    print(f"{'source':34s}{'tol':>7s}{'n':>7s}{'match':>7s}{'rate':>8s}{'null':>8s}{'p97.5':>8s}   current figure")
    for r in results:
        cur = r["current_figure_beside"]
        c = f"{cur['matches']}/{cur['n']} ({cur['matches'] / cur['n']:.1%}), null {cur['null_mean_rate']:.1%}, {cur['window']}"
        if not r["windows"]:
            print(f"{r['source']:34s} n={r['n_pure_bound_pairs_in_test']} (too few)   {c}")
            continue
        for t, w in r["windows"].items():
            print(f"{r['source']:34s}{float(t):7.3f}{w['n']:7d}{w['matches']:7d}{w['rate']:8.1%}"
                  f"{w['null_rate_mean']:8.1%}{w['null_rate_p97.5']:8.1%}   {c if t == '0.001' else ''}")
    print("collapse:", json.dumps(collapse, ensure_ascii=False)[:1200])
    print("-> uniform_bound_match.json")


if __name__ == "__main__":
    main()
