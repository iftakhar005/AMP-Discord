"""Phase 1 entry point: acquire every enabled source and check the gate.

    python -m src.acquire.run_all
    python -m src.acquire.run_all --skip-details   # fast pass, no DBAASP cards

The Phase 1 gate (spec §5): all minimum databases cached, manifest written,
record counts logged and sanity-checked against published figures to within an
order of magnitude. This script reports the gate; it does not silently pass it.
"""

from __future__ import annotations

import argparse
import logging
import sys

from ..utils.config import load_config
from ..utils.manifest import Manifest
from .base import enabled_sources, raw_dir_for, rel
from . import dbaasp, dbamp, dramp

log = logging.getLogger(__name__)

ACQUIRERS = {"dramp": dramp, "dbamp": dbamp, "dbaasp": dbaasp}

# Spec §3 minimum viable set. Membership here is what the gate is checked against.
MINIMUM_SET = {"dramp", "dbamp", "dbaasp", "campr4"}


def gate_report() -> int:
    """Print the Phase 1 gate status. Returns count of unmet requirements."""
    cfg = load_config()
    enabled = set(enabled_sources())
    unmet = 0

    print("\n" + "=" * 72)
    print("PHASE 1 GATE")
    print("=" * 72)

    for db in sorted(MINIMUM_SET):
        src = cfg["sources"][db]
        if db not in enabled:
            print(f"  [ ] {src['name']:<10} NOT ACQUIRED — {src.get('status', 'disabled')}")
            unmet += 1
            continue

        manifest = Manifest(raw_dir_for(db))
        problems = manifest.verify()
        counts = {k: v.get("record_count") for k, v in manifest.entries.items()
                  if v.get("record_count") is not None}
        total = sum(counts.values()) if counts else 0

        if not manifest.entries:
            print(f"  [ ] {src['name']:<10} NOT ACQUIRED — manifest is empty")
            unmet += 1
        elif problems:
            print(f"  [!] {src['name']:<10} {len(manifest.entries)} files, "
                  f"{len(problems)} PROBLEM(S):")
            for p in problems:
                print(f"        {p}")
            unmet += 1
        else:
            print(f"  [x] {src['name']:<10} {len(manifest.entries)} files verified, "
                  f"{total:,} records across counted files")
            for name, n in sorted(counts.items()):
                print(f"        {n:>8,}  {name}")

    print("-" * 72)
    if unmet:
        print(f"  GATE NOT MET — {unmet} of {len(MINIMUM_SET)} minimum sources unresolved.")
        print("  Spec §3: do not substitute a source silently. Escalate to the human.")
    else:
        print("  GATE MET — all minimum sources cached and verified.")
    print("=" * 72 + "\n")
    return unmet


def main() -> int:
    ap = argparse.ArgumentParser(description="Phase 1 acquisition")
    ap.add_argument("--only", nargs="*", choices=sorted(ACQUIRERS),
                    help="restrict to these sources")
    ap.add_argument("--force", action="store_true", help="ignore cache and refetch")
    ap.add_argument("--skip-details", action="store_true",
                    help="skip the DBAASP per-peptide detail pull")
    ap.add_argument("--gate-only", action="store_true",
                    help="report the gate without downloading anything")
    args = ap.parse_args()

    logging.basicConfig(level=logging.INFO, format="%(levelname)-7s %(message)s")

    if args.gate_only:
        return 1 if gate_report() else 0

    targets = args.only or [d for d in enabled_sources() if d in ACQUIRERS]
    for db in targets:
        log.info("--- acquiring %s ---", db)
        if db == "dbaasp":
            ACQUIRERS[db].acquire(force=args.force, skip_details=args.skip_details)
        else:
            ACQUIRERS[db].acquire(force=args.force)

    return 1 if gate_report() else 0


if __name__ == "__main__":
    sys.exit(main())
