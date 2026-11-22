"""Recompute every figure that passes through the organism / cell-type classifier,
under the ref-3 candidate map (src/conflict/organism_map.py).

The correction that "zero erythrocyte values in Targets" rested on the broken
pattern applies to everything else that pattern produced. This module:

  1. classifies every distinct target string with the candidate map and writes
     ref-2 verdict vs candidate verdict vs NCBI/Cellosaurus reference, with
     occurrence counts (outputs/tables/ref3_orgmap/strings.csv)
  2. patches the candidate map into every consumer - both binding styles:
     modules that imported target_axis by name (typed_conflicts,
     dbamp_self_contradiction, coverage_table) and the module attribute
     that dramp_evidence calls (axes.target_axis)
  3. re-runs each figure producer with its output directed to
     outputs/tables/ref3_orgmap/, so ref-2 tables are not touched
  4. prints and writes a figure-by-figure table: ref-2 value, candidate
     value, producer

ref-2 is unchanged and frozen. These are the ref-3 candidate figures for the
classifier; the token fixes (bounds.py) are NOT applied here, so each set of
changes is measured on its own.

    .venv\\Scripts\\python.exe -m src.validate.recompute_orgmap
"""

from __future__ import annotations

import csv
import importlib
import json
import os
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

from ..conflict import axes, dramp_evidence, organism_map
from ..utils.config import resolve_path
from ..utils.atomic import atomic_open
from ..utils.provenance import stamped

TABLES = resolve_path("tables")
OUT = TABLES / "ref3_orgmap"

PRODUCERS = [
    ("src.conflict.typed_conflicts", "typed_conflicts.json"),
    ("src.conflict.dbamp_self_contradiction", "dbamp_self_contradiction.json"),
    ("src.validate.bare_antimicrobial_sensitivity", "bare_antimicrobial_sensitivity.json"),
    ("src.validate.intra_record", "intra_record_contradiction.json"),
    ("src.validate.headline_split", "headline_by_kind.json"),
    ("src.validate.coverage_table", "coverage_table.json"),
    ("src.validate.dbamp_toxicity_provenance", "dbamp_toxicity_provenance.json"),
    ("src.validate.dbamp_bound_parsing", "dbamp_bound_parsing.json"),
    ("src.validate.activity_term_misspellings", "activity_term_misspellings.json"),
    ("src.validate.silent_resolution", "silent_resolution.json"),
    ("src.validate.type_a_sensitivity", "type_a_sensitivity.json"),
    ("src.validate.same_paper_partition", "same_paper_partition.json"),
    ("src.validate.benchmark_rules", "benchmark_rules.json"),
    ("src.validate.condition_coverage", "condition_coverage.json"),
    ("src.validate.ecoff_audit", "ecoff_audit.json"),
    ("src.validate.type_a_kinds", "type_a_kinds.json"),
    ("src.validate.type_a_partition", "type_a_partition.json"),
    ("src.validate.intra_record_lead", "intra_record_lead.json"),
    ("src.validate.qmap_label_audit", "qmap_label_audit.json"),
]

# ref-2 columns, written to outputs/tables/ with the candidate map and note rows OFF.
REF2_STEPS = [("src.validate.silent_resolution", "silent_resolution.json"),
              ("src.validate.type_a_sensitivity", "type_a_sensitivity.json"),
              ("src.validate.same_paper_partition", "same_paper_partition.json")]
POST_OUTPUTS = {"src.validate.ete_validation": "ete_validation.json",
                "src.validate.source_grouping_overrides": "source_grouping_overrides.json",
                "src.validate.cell_rule_validation": "cell_rule_validation.json"}

# Re-run with oomycetes counted as antifungal: the stated sensitivity.
OOMYCETE_SENSITIVITY = ["src.conflict.typed_conflicts", "src.validate.intra_record",
                        "src.validate.headline_split", "src.validate.silent_resolution",
                        "src.validate.type_a_sensitivity"]
OOMYCETE_DIR = "oomycete_in_antifungal"
# These read ref3_orgmap/strings.csv and write beside it.
POST = ["src.validate.ete_validation", "src.validate.source_grouping_overrides",
        "src.validate.cell_rule_validation"]

# (label, file, path into the JSON). Every figure in notes/labelling_methods.md
# whose derivation passes through the classifier.
FIGURES = [
    ("Type A contradictions", "typed_conflicts.json", ["by_kind", "A_same_organism"]),
    ("Type B contradictions", "typed_conflicts.json", ["by_kind", "B_different_organism"]),
    ("Type U contradictions", "typed_conflicts.json", ["by_kind", "U_undetermined"]),
    ("Type A sequences", "typed_conflicts.json", ["distinct_sequences_by_kind", "A_same_organism"]),
    ("Type B sequences", "typed_conflicts.json", ["distinct_sequences_by_kind", "B_different_organism"]),
    ("Type U sequences", "typed_conflicts.json", ["distinct_sequences_by_kind", "U_undetermined"]),
    ("sequences in >=2 sources", "typed_conflicts.json", ["sequences_in_2plus_sources"]),
    ("Type A rate %", "typed_conflicts.json", ["rates_pct_of_shared", "A_same_organism"]),
    ("Type A DRAMP(+) vs DBAASP(-) (the 654)", "typed_conflicts.json",
     ["by_kind_db_pair", "A_same_organism", "dramp(+) vs dbaasp(-)"]),
    ("Type A same-paper", "typed_conflicts.json", ["provenance_type_a", "same_paper"]),
    ("dbAMP self-contradiction sequences (1,720)", "dbamp_self_contradiction.json",
     ["strict_distinct_sequences"]),
    ("strict reading: Type A", "bare_antimicrobial_sensitivity.json",
     ["strict_reading_false", "type_a_total"]),
    ("strict reading: Type B sequences", "bare_antimicrobial_sensitivity.json",
     ["strict_reading_false", "distinct_sequences_by_kind", "B_different_organism"]),
    ("kind (a) evidence vs evidence", "headline_by_kind.json", ["by_kind_organism_level", "a"]),
    ("kind (b) label vs own evidence, organism level", "headline_by_kind.json",
     ["by_kind_organism_level", "b"]),
    ("kind (b1) axis level", "headline_by_kind.json", ["by_kind_axis_level", "b"]),
    ("kind (c)", "headline_by_kind.json", ["by_kind_organism_level", "c"]),
    ("kind (u)", "headline_by_kind.json", ["by_kind_organism_level", "u"]),
    ("hard-case: DRAMP(+) cells on hard-case records only", "headline_by_kind.json",
     ["hard_case_share", "rests_only_on_hard_case_records"]),
    ("intra-record: antifungal all-bound (49)", "intra_record_contradiction.json",
     ["results", "general|antifungal|explicit", "all_bound"]),
    ("intra-record: antifungal measured claims (937)", "intra_record_contradiction.json",
     ["results", "general|antifungal|explicit", "with_axis_measurement"]),
    ("intra-record: antibacterial explicit all-bound (73)", "intra_record_contradiction.json",
     ["results", "general|antibacterial|explicit", "all_bound"]),
    ("intra-record: bare-term all-bound (57)", "intra_record_contradiction.json",
     ["results", "general|antibacterial|bare_term", "all_bound"]),
    ("Type A overlap: antifungal own-evidence contradicted (41)", "intra_record_contradiction.json",
     ["type_a_overlap_ref2", "antifungal", "dramp_contradicted_by_own_evidence"]),
    ("Type A overlap: antibacterial own-evidence contradicted (53)", "intra_record_contradiction.json",
     ["type_a_overlap_ref2", "antibacterial", "dramp_contradicted_by_own_evidence"]),
    ("coverage: DRAMP antibacterial measured entries", "coverage_table.json",
     ["counts", "dramp", "axes", "antibacterial", "organism_level_measurement"]),
    ("coverage: DBAASP antibacterial measured entries", "coverage_table.json",
     ["counts", "dbaasp", "axes", "antibacterial", "organism_level_measurement"]),
    ("coverage: dbAMP antibacterial measured entries", "coverage_table.json",
     ["counts", "dbamp", "axes", "antibacterial", "organism_level_measurement"]),
    ("coverage: dbAMP antibacterial label-only", "coverage_table.json",
     ["counts", "dbamp", "axes", "antibacterial", "label_only"]),
    ("coverage: dbAMP non-cancer mammalian values (308)", "coverage_table.json",
     ["counts", "dbamp", "axes", "cytotoxic", "targets_noncancer_mammalian_measurement_not_ingested"]),
    ("coverage: dbAMP cancer-line values (1,530)", "coverage_table.json",
     ["counts", "dbamp", "axes", "cytotoxic", "targets_cancer_line_measurement_not_ingested"]),
    ("dbAMP hemolytic Type U cells (8)", "dbamp_toxicity_provenance.json", ["conflict_cells"]),
    ("dbAMP bound gap: Type A with bounds read (867)", "dbamp_bound_parsing.json",
     ["bounds_read", "by_kind", "A_same_organism"]),
    ("misspellings corrected: Type A (863)", "activity_term_misspellings.json",
     ["conflict_tables", "broad_corrected", "by_kind", "A_same_organism"]),
    ("Type A headline: note rows included, b2 removed", "type_a_sensitivity.json",
     ["headline_note_rows_included", "type_a_b2_removed"]),
    ("Type A headline: no stated ceiling of any kind", "type_a_sensitivity.json",
     ["headline_no_stated_ceiling", "type_a_b2_removed"]),
    ("Type A span: ref-2 note filter, b2 removed", "type_a_sensitivity.json",
     ["ref2_note_filter", "type_a_b2_removed"]),
    ("positive wins: false positive by all evidence", "silent_resolution.json",
     ["rule1_positive_wins", "all_classes", "all_measurements_negative"]),
    ("bounds as measurements: pure-bound DBAASP pairs", "silent_resolution.json",
     ["rule2_bounds_as_measurements", "by_class", "all_bounds"]),
    ("bounds as measurements: Type A negative side is a bound", "silent_resolution.json",
     ["rule2_bounds_as_measurements", "type_a_negative_side_is_bound"]),
]


def get(d, path):
    for p in path:
        if not isinstance(d, dict) or p not in d:
            return None
        d = d[p]
    if isinstance(d, dict) and all(isinstance(v, (int, float)) for v in d.values()):
        return sum(d.values())
    return d


def string_table() -> dict:
    rows = list(csv.DictReader(open(TABLES / "classifier_audit_reference.csv", encoding="utf-8")))
    moved = Counter()
    unknown = defaultdict(Counter)
    vs_ref = Counter()
    ref_axis = {"Bacteria": "antibacterial", "Fungi": "antifungal", "Viruses": "antiviral",
                "Metazoa/Mammalia": "mammalian", "cell_line:Metazoa/Mammalia": "mammalian"}
    out = []
    for r in rows:
        if r["source"] == "dbaasp_cell":
            continue                      # erythrocyte selection reviewed separately: correct
        header = r["context"] if r["source"] == "dramp_entry" else ""
        v3, rule = organism_map.classify(r["string"], header=header)
        v2 = r["verdict"] if r["source"] != "dramp_entry" else r["verdict"]
        n = int(r["occurrences"])
        moved[(r["source"], v2, v3)] += n
        if v3 == "unknown":
            unknown[r["source"]][r["key"] or r["core_name"][:30]] += n
        want = ref_axis.get(r["ncbi_kingdom"])
        if want:
            vs_ref[(r["source"], "agree" if want == v3 else "disagree")] += n
        out.append([r["source"], r["context"], r["string"], n, v2, v3, rule,
                    r["ncbi_kingdom"], r["ncbi_status"]])
    OUT.mkdir(parents=True, exist_ok=True)
    with atomic_open(OUT / "strings.csv", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["source", "context", "string", "occurrences", "ref2_verdict",
                    "candidate_verdict", "candidate_rule", "reference_kingdom", "reference_status"])
        w.writerows(out)
    return {"moved_occurrences": {f"{s}|{a}->{b}": n for (s, a, b), n in moved.items() if a != b},
            "unchanged_occurrences": sum(n for (s, a, b), n in moved.items() if a == b),
            "candidate_vs_reference_occurrences": {f"{s}|{k}": n for (s, k), n in vs_ref.items()},
            "unknown_top": {s: c.most_common(40) for s, c in unknown.items()},
            "unknown_occurrences": {s: sum(c.values()) for s, c in unknown.items()}}


def patch() -> None:
    axes.target_axis = organism_map.target_axis
    dramp_evidence._kingdom = organism_map.evidence_kingdom
    # ref-3: DBAASP's NA-concentration "Not active" rows count on antibacterial
    # as they already do on every other class (ref-2 dropped them there only).
    # An environment switch read inside assertions_dbaasp, so producers that
    # reload typed_conflicts keep it.
    os.environ.setdefault("AMP_NOTE_ROWS", "include")
    # The driver stays at C2 (methods §33): every section quoting a figure from
    # these outputs is a C2 figure. The ref-3 candidate configuration (token
    # fixes, dbAMP split, species match, floor) is stated explicitly by the
    # producers that use it (type_a_partition, floor_inertness, rule_gap_effect)
    # and is regenerated in full when ref-3 is frozen.
    for name in ("src.conflict.typed_conflicts", "src.conflict.dbamp_self_contradiction",
                 "src.validate.coverage_table"):
        importlib.import_module(name).target_axis = organism_map.target_axis


def run_one(modname: str, subdir: str = "", staging: str = "") -> None:
    """Run one producer under the candidate map, output redirected (to a
    staging directory when given)."""
    patch()
    mod = importlib.import_module(modname)
    mod.OUT = Path(staging) if staging else (OUT / subdir if subdir else OUT)
    mod.main()


def run_plain(modname: str, staging: str) -> None:
    """Run one producer as ref-2 (no map patch, note rows off) into staging.

    This is a deliberate stock-map run, so it declares itself: the producers
    refuse to emit figures without the fixed map unless told that the omission
    is intentional (`provenance.require_fixed_map`). Each step is its own
    subprocess, so the flag and the missing patch stay inside this run, and the
    artefact it writes records `fixed_organism_map: false`.
    """
    os.environ["AMP_STOCK_MAP"] = "allow"
    os.environ.pop("AMP_NOTE_ROWS", None)
    mod = importlib.import_module(modname)
    mod.OUT = Path(staging)
    mod.main()


# ---------------------------------------------------------------- resumable driver
def head() -> str:
    import subprocess
    return subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True,
                          cwd=TABLES.parent.parent).stdout.strip()


def stamp_clean(path: Path, commit: str) -> bool:
    """Output present, parseable, and stamped clean at this commit."""
    try:
        prov = json.loads(path.read_text(encoding="utf-8")).get("provenance") or {}
    except (OSError, ValueError):
        return False
    return (prov.get("git_commit") == commit and not prov.get("git_dirty")
            and not prov.get("config_dirty"))


def log(msg: str) -> None:
    line = f"{datetime.now(timezone.utc).isoformat(timespec='seconds')}  {msg}"
    print(line, flush=True)
    with open(OUT / "regenerate.log", "a", encoding="utf-8") as fh:
        fh.write(line + "\n")


def run_step(label: str, code: str, target_dir: Path, main_file: str, commit: str,
             env: dict | None = None) -> None:
    """Skip if the output is already stamp-clean at this commit; otherwise run
    in a fresh process into a staging directory, then move each file into
    place atomically."""
    import shutil
    import subprocess
    import sys
    if stamp_clean(target_dir / main_file, commit):
        log(f"skip  {label} (stamp-clean at {commit[:7]})")
        return
    staging = target_dir / ".staging" / label.replace(":", "_").replace("/", "_")
    shutil.rmtree(staging, ignore_errors=True)
    staging.mkdir(parents=True)
    # Some producers read what earlier producers wrote (typed_conflicts.json),
    # so staging starts as a copy of the current outputs; only files the step
    # creates or changes are moved back.
    seeded = {}
    for f in target_dir.iterdir():
        if f.is_file() and not f.name.startswith(("regenerate", ".")):
            shutil.copy2(f, staging / f.name)
            seeded[f.name] = (staging / f.name).stat().st_mtime_ns
    log(f"start {label}")
    subprocess.run([sys.executable, "-c", code.format(staging=str(staging))], check=True,
                   stdout=subprocess.DEVNULL, env=env)
    for f in staging.iterdir():
        if f.is_file() and seeded.get(f.name) != f.stat().st_mtime_ns:
            os.replace(f, target_dir / f.name)
    shutil.rmtree(staging, ignore_errors=True)
    if not stamp_clean(target_dir / main_file, commit):
        raise RuntimeError(f"{label}: output not stamp-clean after run")
    log(f"done  {label}")


def main() -> None:
    import subprocess
    import sys
    OUT.mkdir(parents=True, exist_ok=True)
    commit = head()
    log(f"regeneration at {commit[:7]}")
    strings = string_table()
    print(f"  unknown occurrences by source: {strings['unknown_occurrences']}")

    plain = {k: v for k, v in os.environ.items() if k != "AMP_NOTE_ROWS"}
    for modname, f in REF2_STEPS:
        run_step(f"ref2:{modname}", "from src.validate.recompute_orgmap import run_plain; "
                 f"run_plain({modname!r}, r'{{staging}}')", TABLES, f, commit, env=plain)
    # Each producer runs in a FRESH process. In one process they leak state:
    # bare_antimicrobial_sensitivity leaves the bare-term rule switched off.
    for modname, f in PRODUCERS:
        run_step(f"candidate:{modname}", "from src.validate.recompute_orgmap import run_one; "
                 f"run_one({modname!r}, staging=r'{{staging}}')", OUT, f, commit)
    (OUT / OOMYCETE_DIR).mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, AMP_OOMYCETE_AS="antifungal")
    for modname in OOMYCETE_SENSITIVITY:
        f = dict(PRODUCERS)[modname]
        run_step(f"oomycete:{modname}", "from src.validate.recompute_orgmap import run_one; "
                 f"run_one({modname!r}, staging=r'{{staging}}')", OUT / OOMYCETE_DIR, f, commit,
                 env=env)
    for modname in POST:
        f = POST_OUTPUTS[modname]
        if stamp_clean(OUT / f, commit):
            log(f"skip  post:{modname} (stamp-clean at {commit[:7]})")
            continue
        log(f"start post:{modname}")
        subprocess.run([sys.executable, "-m", modname], check=True, stdout=subprocess.DEVNULL)
        log(f"done  post:{modname}")

    # Hard-case stratum populations (S3, S4 depend on the evidence kingdom).
    from .hard_case_sheet import load_primary, strata_for
    pop = Counter()
    for rec in load_primary():
        for stratum, _axis, _why in strata_for(rec):
            pop[stratum] += 1
    manifest = json.loads((resolve_path("logs") / "hard_case_manifest.json").read_text(encoding="utf-8"))
    hard_case = {s: {"ref2": v["population"], "candidate": pop.get(s, 0)}
                 for s, v in manifest["population_sizes_before_draw"].items()}

    print("\n" + "=" * 78)
    print("FIGURES THROUGH THE CLASSIFIER: ref-2 vs ref-3 candidate map")
    print("=" * 78)
    table = []
    for label, f, path in FIGURES:
        a = get(json.loads((TABLES / f).read_text(encoding="utf-8")), path) if (TABLES / f).exists() else None
        b = get(json.loads((OUT / f).read_text(encoding="utf-8")), path)
        table.append({"figure": label, "file": f, "ref2": a, "candidate": b})
        print(f"  {label:<62} {str(a):>9} -> {str(b):>9}")
    for s, v in hard_case.items():
        label = f"hard-case population {s}"
        table.append({"figure": label, "file": "hard_case_manifest.json",
                      "ref2": v["ref2"], "candidate": v["candidate"]})
        print(f"  {label:<62} {v['ref2']:>9} -> {v['candidate']:>9}")
    with atomic_open(OUT / "figures.json") as fh:
        json.dump(stamped({"strings": strings, "figures": table,
                           "note": "classifier map only; token fixes not applied"}),
                  fh, indent=2, ensure_ascii=False)
    log("regeneration complete")
    with atomic_open(OUT / "regenerate_status.json") as fh:
        json.dump({"commit": commit, "status": "complete",
                   "finished": datetime.now(timezone.utc).isoformat(timespec="seconds")}, fh)


if __name__ == "__main__":
    main()
