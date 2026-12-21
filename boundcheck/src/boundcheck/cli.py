"""boundcheck DATASET SNAPSHOT --layout NAME_OR_FILE

Reads a released dataset and a source-database snapshot, and reports for every (sequence, species) pair that the
snapshot holds only as `>X` bounds: does the dataset store the bound as a number, at ±0.1%, ±1%, ±5%, ±11% (or the
tolerances given), against a permutation null; and which of the matches reached the bound through a unit conversion.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

from . import __version__
from .adapters import read_dataset
from .config import LayoutError, check_dataset_layout, check_snapshot_layout, list_layouts, load_layout
from .match import build_items, evaluate, flag_unit_conversion, split_by_bound_unit
from .report import pct, window_table
from .snapshot import load_snapshot

DEFAULT_TOLERANCES = (0.001, 0.01, 0.05, 0.11)
_SNAPSHOTS: dict = {}


def _sha(path: Path, enabled=True):
    if not enabled or path.is_dir():
        return None
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run(dataset, snapshot, layout, snapshot_layout="dbaasp_jsonl", tolerances=DEFAULT_TOLERANCES, draws=2000,
        seed=20261218, flag_tolerance=0.01, max_matrix_pairs=12000, hash_inputs=True):
    dcfg = check_dataset_layout(load_layout(layout))
    scfg = check_snapshot_layout(load_layout(snapshot_layout))
    sp = Path(snapshot)
    ck = (str(sp.resolve()), sp.stat().st_size, sp.stat().st_mtime_ns, json.dumps(scfg, sort_keys=True))
    snap = _SNAPSHOTS.get(ck)
    if snap is None:                       # a long-lived process (the test suite) reads a large snapshot once
        snap = _SNAPSHOTS[ck] = load_snapshot(snapshot, scfg, aliases=scfg.get("species_aliases"))
    canon = snap.canonicaliser(aliases={**scfg.get("species_aliases", {}), **dcfg.get("species_aliases", {})})
    stored, adapter_stats = read_dataset(dataset, dcfg, canon, snap.id_to_seq)
    items, counts = build_items(stored, snap.pairs)
    res = evaluate(items, list(tolerances), draws, seed, max_matrix_pairs)
    out = {"boundcheck_version": __version__, "layout": dcfg.get("name", str(layout)),
           "scope": dcfg.get("scope", ""), "snapshot_layout": scfg.get("name", str(snapshot_layout)),
           "inputs": {"dataset": {"path": str(dataset), "sha256": _sha(Path(dataset), hash_inputs)},
                      "snapshot": {"path": str(snapshot), "sha256": _sha(Path(snapshot), hash_inputs)}},
           "snapshot_stats": snap.stats, "adapter_stats": adapter_stats, "population": counts,
           "n_pure_bound_pairs_tested": len(items),
           "species_in_test": len({i["key"][1] for i in items}),
           "pairs_with_more_than_one_stored_value": sum(len(i["stored"]) > 1 for i in items),
           "tolerances": list(tolerances), "windows": None, "unit_conversion_flag": None}
    if res:
        windows, method = res
        by_unit = split_by_bound_unit(items, tolerances)
        out["null_method"] = method
        out["windows"] = {f"{t:g}": {**w, "by_bound_native_unit": by_unit[t]} for t, w in windows.items()}
    if items:
        flagged = flag_unit_conversion(items, flag_tolerance)
        out["unit_conversion_flag"] = {
            "tolerance": flag_tolerance,
            "matched_pairs": len(flagged),
            "converted": sum(r["status"] == "converted" for r in flagged),
            "partly": sum(r["status"] == "partly" for r in flagged),
            "not_converted": sum(r["status"] == "not_converted" for r in flagged),
            "meaning": "converted: every matching snapshot bound is in a different unit class (molar vs mass) from the "
                       "dataset's own number, so the match needed a mass conversion of a censored record"}
        out["_flagged_rows"] = flagged
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="boundcheck", description=__doc__.split("\n\n")[1])
    ap.add_argument("dataset", nargs="?", help="dataset file, or a directory when the layout gives a glob")
    ap.add_argument("snapshot", nargs="?", help="source database snapshot (JSONL or JSONL.gz)")
    ap.add_argument("--layout", help="packaged layout name or a .toml file describing the dataset")
    ap.add_argument("--snapshot-layout", default="dbaasp_jsonl")
    ap.add_argument("--tolerances", default=",".join(str(t) for t in DEFAULT_TOLERANCES),
                    help="comma-separated relative tolerances (default 0.001,0.01,0.05,0.11)")
    ap.add_argument("--draws", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=20261218)
    ap.add_argument("--flag-tolerance", type=float, default=0.01)
    ap.add_argument("--max-matrix-pairs", type=int, default=12000,
                    help="above this many pairs the null is computed per draw instead of from one n x n matrix")
    ap.add_argument("--json-out")
    ap.add_argument("--flagged-out", help="CSV of every pair whose match is a unit-converted censored record")
    ap.add_argument("--no-hash", action="store_true")
    ap.add_argument("--list-layouts", action="store_true")
    a = ap.parse_args(argv)
    if a.list_layouts:
        print("\n".join(list_layouts()))
        return 0
    if not (a.dataset and a.snapshot and a.layout):
        ap.error("dataset, snapshot and --layout are required")
    try:
        r = run(a.dataset, a.snapshot, a.layout, a.snapshot_layout,
                tuple(float(t) for t in a.tolerances.split(",")), a.draws, a.seed, a.flag_tolerance,
                a.max_matrix_pairs, not a.no_hash)
    except LayoutError as e:
        print(f"layout error: {e}", file=sys.stderr)
        return 2
    flagged = r.pop("_flagged_rows", [])
    print(f"{r['layout']}: {r['n_pure_bound_pairs_tested']:,} pure-bound pairs tested "
          f"({r['species_in_test']} species); scope: {r['scope']}")
    if r["windows"]:
        print(window_table(r["layout"], "", {k: v for k, v in r["windows"].items()}))
    else:
        print("too few pure-bound pairs for a permutation null (need at least 2)")
    f = r["unit_conversion_flag"]
    if f:
        print(f"\nunit-conversion flag at ±{pct(f['tolerance'])}: {f['matched_pairs']:,} matched pairs; "
              f"{f['converted']:,} reached the bound only through a unit conversion, "
              f"{f['partly']:,} partly, {f['not_converted']:,} not converted")
    if a.json_out:
        Path(a.json_out).write_text(json.dumps(r, indent=2, ensure_ascii=False), encoding="utf-8")
    converted = [x for x in flagged if x["status"] != "not_converted"]
    if a.flagged_out:
        with open(a.flagged_out, "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=["sequence", "species", "status", "snapshot_bound", "bound_uM", "dataset_uM",
                                               "dataset_unit_class", "bound_unit_class", "relative_error"])
            w.writeheader()
            w.writerows(converted)
    return 0
