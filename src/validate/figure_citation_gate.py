"""Every figure the notes cite must come from an artefact built with the fixed map.

`require_fixed_map()` stops an unpatched producer from running, and `stamp()`
records `fixed_organism_map` in every artefact. Neither prevents the remaining
case: a figure cited in the methods whose artefact was built *with* the escape
hatch (`AMP_STOCK_MAP=allow`), or before the flag existed. That escape is correct
for the driver's `run_plain`, which produces the ref-2 columns on purpose — so
something has to check that no cited figure comes from such a run. This is that
check.

For every entry of `recompute_orgmap.FIGURES` — the list mapping each figure in
notes/labelling_methods.md to a file and a path inside it — the artefact is read
and four things are required:

  * the file exists under outputs/tables/ref3_orgmap/;
  * the path inside it resolves (the figure is actually there);
  * its stamp carries `fixed_organism_map`;
  * that flag is true.

A missing flag is a failure, not a pass: artefacts stamped before the flag
existed cannot say which map produced them, and the regeneration at the freeze
is what clears them. The gate therefore fails until the release is regenerated,
which is the intended state.

    .venv\\Scripts\\python.exe -m src.validate.figure_citation_gate
"""

from __future__ import annotations

import json
import sys

from ..utils.atomic import atomic_open
from ..utils.config import resolve_path
from ..utils.provenance import stamped
from .recompute_orgmap import FIGURES, OUT

TABLES = resolve_path("tables")

# ---- Scope 1: the bound-substitution paper (the freeze this gate certifies) ----------------------
# Each cited figure must come from an artefact that (a) exists and resolves, (b) was produced from a clean
# tree under the live reference configuration, (c) is NOT older than any file its figure depends on
# (the last commit touching each dependency must be an ancestor of, or equal to, the artefact's commit),
# and (d) where the producer resolves organisms to an axis, was made with the fixed organism map.
# `needs_map` is False only for producers that never call target_axis (they key on species names,
# ids or sequences); that is a stated property of the producer, not a waiver.
_COMMON = ["config.yaml", "src/utils/provenance.py", "src/utils/atomic.py"]
_ORG = ["src/conflict/organism.py", "src/conflict/axes.py", "src/conflict/organism_map.py"]
_V = "src/validate/"
_SCAN = [_V + "ampbench_bound_scan.py", _V + "qmap_label_audit.py", _V + "silent_resolution.py"]
PAPER_FIGURES = [
    ("QMAP replay: labels reproduced exactly (of 13,528)", "qmap_bound_reconstruction.json",
     ["replay_vs_released", "all", "status", "exact"], [_V + "qmap_bound_reconstruction.py"] + _SCAN, False),
    ("AMPBench-MT: table rows naming DBAASP", "ampbench_bound_scan.json", ["rows_naming_dbaasp"], _SCAN, False),
    ("EC-SA: pure-bound E. coli rows carrying the bound", "ecsa_bound_check.json",
     ["pure_bound_rows", "ec_mic_equals_the_bound"], [_V + "ecsa_bound_check.py"] + _SCAN, False),
    ("Witten DBAASP.data: pure-bound pairs storing the bound", "witten_bound_check.json",
     ["pure_bound_pairs", "stored_value_equals_a_bound"], [_V + "witten_bound_check.py"] + _SCAN, False),
    ("GRAMPA: pure-bound pairs carrying the bound", "grampa_bound_check.json",
     ["pure_bound_pairs", "stored_value_within_5pct_of_a_bound"],
     [_V + "grampa_bound_check.py", _V + "witten_bound_check.py"] + _SCAN, False),
    ("Leaderboard corpus: DBAASP-only pure-bound rows carrying the bound", "amp_corpus_bound_check.json",
     ["whole_corpus", "dbaasp_only_pure_bound", "carry_bound"], [_V + "amp_corpus_bound_check.py"] + _SCAN + _ORG, True),
    ("BATTLE-AMP released tables: pure-bound pairs carrying the bound", "battleamp_bound_check.json",
     ["D_prevalence_on_our_pure_bound_pairs", "value_within_5pct_of_a_bound"],
     [_V + "battleamp_bound_check.py"] + _SCAN, False),
    ("Pure-bound pairs with no exact value anywhere", "inter_study_disagreement.json",
     ["A_pure_bound_pairs_with_no_exact_value_anywhere", "no_exact_value_anywhere_in_the_snapshot"],
     [_V + "inter_study_disagreement.py"] + _SCAN + _ORG, True),
    ("Ladder: share of µg/ml-native bounds on a two-fold family", "ladder_and_same_study.json",
     ["ladder_by_native_unit", "all_bound_rows", "native_ug_per_ml", "on_any_family"],
     [_V + "ladder_and_same_study.py", _V + "inter_study_disagreement.py"] + _SCAN + _ORG, True),
    ("Same-study pairs spanning two DBAASP entries that differ structurally", "same_study_raw_read.json",
     ["entry_relation_of_the_616", "different_entry_a_non_smiles_structure_field_differs"],
     [_V + "same_study_raw_read.py", _V + "ladder_and_same_study.py"], False),
    ("QMAP metric decomposition: between-group share of covariance", "qmap_metric_decomposition.json",
     ["mean_over_splits", "between_group_share_of_covariance"], [_V + "qmap_metric_decomposition.py"], False),
    ("QMAP metric effect: reproduction of the published metric", "qmap_metric_effect.json", ["reproduction"],
     [_V + "qmap_metric_effect.py"], False),
    ("Leaderboard method re-run: comparison with Linear", "qmap_convnet_rerun.json", ["comparison_with_linear"],
     [_V + "qmap_convnet_rerun.py"], False),
    ("Anchor: DBAASP pure-bound unit-keyed pairs", "silent_resolution.json",
     ["rule2_bounds_as_measurements", "by_class", "all_bounds"], [_V + "silent_resolution.py"] + _ORG, True),
]

# The uniform re-run of the six prevalence checks (notes 39h): one matching rule, so these figures stand beside
# the per-check ones above, not in place of them.
_U = "uniform_bound_match.json"
_UDEPS = ([_V + "uniform_bound_match.py", _V + "witten_bound_check.py", _V + "grampa_bound_check.py",
           _V + "amp_corpus_bound_check.py"] + _SCAN + _ORG)
_USRC = ["AMPBench-MT", "EC-SA collection, EC.csv", "GRAMPA raw DBAASP.data (Witten, QMAP's vendored copy)",
         "GRAMPA grampa.csv, the released table", "Antimicrobial-Peptides training corpus, all rows",
         "Antimicrobial-Peptides training corpus, DBAASP-only rows", "BATTLE-AMP species tables"]
PAPER_FIGURES += [
    (f"Uniform rule, +-5%: matches, {src}", _U, ["headline", "matches_and_n_at_5pct", src, "matches"], _UDEPS, True)
    for src in _USRC]
PAPER_FIGURES += [
    ("Uniform rule: AMPBench-MT canonical species reached by more than one species string", _U,
     ["sources", 0, "species_string_collapse", "canonical_species_reached_by_more_than_one_string"], _UDEPS, True)]
PAPER_FIGURES += [
    (f"Uniform rule: pairs that left the pure-bound class with a sibling id carrying an exact value, {src}", _U,
     ["sibling_id_query", src, "left_with_a_sibling_id_carrying_an_exact_value"], _UDEPS, True)
    for src in _USRC[1:4] if src in ("EC-SA collection, EC.csv", _USRC[2], _USRC[3])]

# The two vector figures (outputs/figures/paper/*.svg) and the numbers drawn in them. The artefact records each
# SVG's SHA-256; paper_scope() fails an entry whose SVG on disk no longer hashes to it.
_P = "paper_plots.json"
_PDEPS = ([_V + "paper_plots.py", _V + "qmap_label_values.py", _V + "uniform_bound_match.py",
           _V + "witten_bound_check.py", _V + "grampa_bound_check.py", _V + "amp_corpus_bound_check.py"]
          + _SCAN + _ORG)
PAPER_FIGURES += [
    (f"Figure, QMAP test labels histogram: {label}", _P, path, _PDEPS, True) for label, path in (
        ("labels drawn (n)", ["histogram", "n_labels_plotted"]),
        ("bound-derived labels (n)", ["histogram", "n_bound_derived"]),
        ("value-derived labels (n)", ["histogram", "n_value_derived"]),
        ("bound-derived labels on the fixed ceiling set", ["histogram", "bound_derived_on_ceiling_set"]),
        ("value-derived labels on the fixed ceiling set", ["histogram", "value_derived_on_ceiling_set"]),
        ("bound-derived labels below the drawn range", ["histogram", "labels_below_drawn_range", "bound_derived"]),
        ("value-derived labels below the drawn range", ["histogram", "labels_below_drawn_range", "value_derived"]),
        ("SVG sha256", ["files", "qmap_test_targets.svg", "sha256"]))]
PAPER_FIGURES += [
    (f"Figure, uniform window sweep: {label}", _P, path, _PDEPS, True) for label, path in (
        ("panels", ["sweep", "n_panels"]),
        ("points drawn", ["sweep", "n_points"]),
        ("lowest observed rate over all points", ["sweep", "min_observed_rate_over_all_points"]),
        ("highest null 97.5th percentile over all points", ["sweep", "max_null_p97_5_over_all_points"]),
        ("BATTLE-AMP rate at +-0.1%", ["sweep", "series", 6, "rate", "0.001"]),
        ("SVG sha256", ["files", "uniform_window_sweep.svg", "sha256"]))]


# PDF copies of the same two figures, printed from the SVGs (paper_plots_pdf.py). paper_scope() also fails an entry
# whose PDF no longer hashes to the recorded value, or whose SVG is no longer the one it was printed from.
_PP = "paper_plots_pdf.json"
_PPDEPS = [_V + "paper_plots_pdf.py", _V + "paper_plots.py"]
PAPER_FIGURES += [
    (f"Figure PDF, {pdf}: {label}", _PP, ["files", pdf, key], _PPDEPS, False)
    for pdf in ("qmap_test_targets.pdf", "uniform_window_sweep.pdf")
    for label, key in (("sha256", "sha256"), ("printed from SVG sha256", "svg_sha256"), ("pages", "pages"),
                       ("raster image objects", "raster_image_objects"))]


def _figure_files_changed(doc) -> list[str]:
    import hashlib
    h = lambda f: hashlib.sha256(f.read_bytes()).hexdigest()
    d = resolve_path("figures") / "paper"
    bad = []
    for name, rec in (doc.get("files") or {}).items():
        f = d / name
        if not f.exists() or h(f) != rec.get("sha256"):
            bad.append(name)
        elif rec.get("printed_from") and (not (d / rec["printed_from"]).exists()
                                          or h(d / rec["printed_from"]) != rec.get("svg_sha256")):
            bad.append(rec["printed_from"])
    return bad


def _git(*a):
    import subprocess
    from ..utils.config import REPO_ROOT
    r = subprocess.run(["git", *a], cwd=REPO_ROOT, capture_output=True, text=True)
    return r.returncode, r.stdout.strip()


def paper_scope() -> list[dict]:
    rows = []
    for label, fname, path, deps, needs_map in PAPER_FIGURES:
        f = OUT / fname
        row = {"figure": label, "file": fname, "needs_map": needs_map}
        if not f.exists():
            rows.append({**row, "status": "file_missing"})
            continue
        doc = json.loads(f.read_text(encoding="utf-8"))
        prov = doc.get("provenance") or {}
        value = dig(doc, path)
        commit = prov.get("git_commit") or ""
        stale = []
        for d in _COMMON + deps:
            rc, last = _git("log", "-1", "--format=%H", "--", d)
            if rc == 0 and last and _git("merge-base", "--is-ancestor", last, commit)[0] != 0:
                stale.append(d)
        problems = [name for name, bad in (
            ("path_missing", value is None), ("git_dirty", prov.get("git_dirty") is not False),
            ("config_dirty", prov.get("config_dirty") is not False),
            ("map_not_fixed", needs_map and prov.get("fixed_organism_map") is not True),
            ("figure_file_changed", fname in (_P, _PP) and bool(_figure_files_changed(doc))),
            ("older_than_dependency", bool(stale))) if bad]
        rows.append({**row, "path": path, "value": value, "status": "ok" if not problems else ",".join(problems),
                     "stale_dependencies": stale, "git_commit": commit[:8], "config_id": prov.get("config_id")})
    return rows


def dig(obj, path):
    for k in path:
        if isinstance(obj, list):
            if not isinstance(k, int) or k >= len(obj):
                return None
            obj = obj[k]
        elif isinstance(obj, dict):
            if k not in obj:
                return None
            obj = obj[k]
        else:
            return None
    return obj


def main() -> None:
    cache, rows = {}, []
    for label, fname, path in FIGURES:
        f = OUT / fname
        if fname not in cache:
            cache[fname] = json.loads(f.read_text(encoding="utf-8")) if f.exists() else None
        doc = cache[fname]
        if doc is None:
            rows.append({"figure": label, "file": fname, "status": "file_missing"})
            continue
        prov = doc.get("provenance") or {}
        value = dig(doc, path)
        flag = prov.get("fixed_organism_map")
        status = ("path_missing" if value is None else
                  "flag_absent" if flag is None else
                  "stock_map" if flag is False else "ok")
        rows.append({"figure": label, "file": fname, "path": path, "value": value,
                     "status": status, "generated_at": prov.get("generated_at"),
                     "git_commit": (prov.get("git_commit") or "")[:8]})

    paper = paper_scope()
    paper_fail = [r for r in paper if r["status"] != "ok"]
    by = {}
    for r in rows:
        by.setdefault(r["status"], []).append(r["figure"])
    failures = [r for r in rows if r["status"] != "ok"]
    summary = {
        "paper_scope": {
            "paper": "bound-substitution (this freeze)",
            "checks": "file exists; path resolves; clean tree; config matches the reference; no dependency "
                      "changed after the artefact's commit; fixed_organism_map true where the producer resolves axes",
            "figures_checked": len(paper), "failing": [r["figure"] for r in paper_fail], "rows": paper,
        },
        "conflict_scope": "OUT OF SCOPE for this freeze: the 40 cross-database conflict figures below belong to "
                          "the separate conflict paper and its own freeze; reported, not enforced here",
        "checks": "file exists; path resolves; stamp carries fixed_organism_map; flag is true",
        "why": "AMP_STOCK_MAP=allow is a correct escape for the driver's ref-2 columns "
               "(run_plain); this is what stops it becoming the next silent default",
        "figures_checked": len(rows),
        "by_status": {k: len(v) for k, v in sorted(by.items())},
        "failing_figures": [{k: r[k] for k in ("figure", "file", "status")} for r in failures],
        "rows": rows,
    }
    with atomic_open(TABLES / "figure_citation_gate.json") as fh:
        json.dump(stamped(summary), fh, indent=2, ensure_ascii=False)
    print(f"PAPER SCOPE: {len(paper)} cited figures, {len(paper) - len(paper_fail)} ok")
    for r in paper_fail:
        print(f"  FAIL {r['status']}: {r['figure']} ({r['file']}) {r.get('stale_dependencies') or ''}")
    print(f"conflict scope (out of scope for this freeze, reported only): {len(rows)} figures; "
          f"status counts: {summary['by_status']}")
    for status, figs in sorted(by.items()):
        if status != "ok":
            print(f"  {status}: {len(figs)}")
            for g in figs[:6]:
                print(f"    - {g}")
            if len(figs) > 6:
                print(f"    ... and {len(figs) - 6} more")
    print("-> figure_citation_gate.json")
    if paper_fail:
        print("\nGATE FAILS (paper scope). Regenerate the failing artefacts from a clean committed tree.")
        sys.exit(1)
    if failures:
        print("\nconflict-scope figures still fail; that belongs to the conflict paper's freeze and does not "
              "block this one.")


if __name__ == "__main__":
    main()
