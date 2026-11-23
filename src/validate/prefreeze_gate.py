"""Every gate that must pass before ref-3 is frozen, run in one place.

"Nothing freezes until that list is empty" is only enforceable if the list is
computed. Each gate below is a separate producer with its own exit code; this
runs each in a fresh subprocess, as the driver runs producers, and reports which
fail and why, so the freeze procedure is: run this, read the failures.

Two of them are EXPECTED to fail today, and the reason is part of the output:

  config_path_check     the floor key is still under `dramp_activity_terms`, where
                        `axes.py` does not read it (decision taken: move it under
                        `thresholds:`; held until the four mismatches resolved)
  figure_citation_gate  the cited artefacts predate the `fixed_organism_map` stamp
                        flag, so they cannot say which map made them; the
                        regeneration at the freeze clears this

A gate that fails for a reason not listed here is a new blocker.

    .venv\\Scripts\\python.exe -m src.validate.prefreeze_gate
"""

from __future__ import annotations

import json
import subprocess
import sys

from ..utils.atomic import atomic_open
from ..utils.config import REPO_ROOT, resolve_path
from ..utils.provenance import stamped

OUT = resolve_path("tables")

GATES = [
    ("config_path_check", "every config key path in src/ exists in config.yaml; every unread key is triaged "
                          "and marked", "the floor key is nested under dramp_activity_terms, not thresholds"),
    ("harness_check", "no harness runs producers in-process, stages outside the repo, orders a guard "
                      "before its patch, or reloads outside a driver step", None),
    ("licensing_evidence", "the redistribution decisions rest on tracked, hash-verified, "
                           "line-ending-pinned texts", None),
    ("figure_citation_gate", "every figure the notes cite comes from an artefact stamped "
                             "fixed_organism_map: true", "the cited artefacts predate the stamp flag; "
                                                         "cleared by the freeze regeneration"),
]


def main() -> None:
    results = []
    for name, what, expected in GATES:
        r = subprocess.run([sys.executable, "-m", f"src.validate.{name}"], cwd=REPO_ROOT,
                           capture_output=True, text=True)
        tail = (r.stdout + r.stderr).strip().splitlines()
        results.append({"gate": name, "checks": what, "passes": r.returncode == 0,
                        "expected_to_fail_for": expected,
                        "last_lines": tail[-3:] if r.returncode else []})
        mark = "PASS" if r.returncode == 0 else ("fail (expected)" if expected else "FAIL (NEW)")
        print(f"  {mark:16s} {name}")
        if r.returncode:
            for line in tail[-2:]:
                print(f"      {line[:150]}")
    failing = [g for g in results if not g["passes"]]
    unexpected = [g for g in failing if not g["expected_to_fail_for"]]
    summary = {
        "purpose": "the freeze procedure: run this and read the failures",
        "gates": results, "failing": [g["gate"] for g in failing],
        "failing_for_a_reason_not_listed": [g["gate"] for g in unexpected],
        "ready_to_freeze": not failing,
    }
    with atomic_open(OUT / "prefreeze_gate.json") as fh:
        json.dump(stamped(summary), fh, indent=2, ensure_ascii=False)
    print(f"\n{len(results) - len(failing)}/{len(results)} gates pass; "
          f"{len(unexpected)} failing for a reason not already listed; "
          f"ready to freeze: {not failing}")
    print("-> prefreeze_gate.json")
    sys.exit(1 if failing else 0)


if __name__ == "__main__":
    main()
