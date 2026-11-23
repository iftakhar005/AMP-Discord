"""Stamp every output with the exact configuration that produced it.

The Type A count moved from 846 to 861 purely because the parsing rules
improved, and nothing in the output files recorded which rules were in force.
That is how a paper ends up quoting two numbers from two different pipelines.

Every report written from here on carries this block, so any figure can be
traced to one config file and one commit. `config_dirty` and `git_dirty` are
the important fields: if either is true, the number did not come from the
frozen reference configuration and must not be quoted as if it did.
"""

from __future__ import annotations

import hashlib
import subprocess
from datetime import datetime, timezone
from functools import lru_cache
from typing import Any

from .config import CONFIG_PATH, REPO_ROOT, load_config


def _git(*args: str) -> str | None:
    try:
        out = subprocess.run(["git", *args], cwd=REPO_ROOT, capture_output=True,
                             text=True, timeout=20)
    except (OSError, subprocess.SubprocessError):
        return None
    return out.stdout.strip() if out.returncode == 0 else None


def config_sha256() -> str:
    """Hash config.yaml with the `sha256:` field itself blanked.

    Without this the hash would have to include its own value, which is not
    solvable. Blanking the one line makes the digest stable under its own
    insertion.
    """
    import re
    text = CONFIG_PATH.read_text(encoding="utf-8")
    blanked = re.sub(r'(?m)^(  sha256: ).*$', r'\1""', text)
    return hashlib.sha256(blanked.encode("utf-8")).hexdigest()


def fixed_organism_map_installed() -> bool:
    """Is the fixed organism map (methods §17) installed in this process?

    `recompute_orgmap.patch()` rebinds `axes.target_axis` (and the `target_axis`
    attribute of three other modules) to `organism_map.target_axis`. A producer
    run outside the driver does NOT get that, and its figures then differ from
    the published ones — about 6 Type A cells per configuration (§33b). Every
    stamp records which of the two a file came from, so no artefact is
    ambiguous about it.
    """
    import sys
    from ..conflict import axes, dramp_evidence, organism_map   # local: avoids an import cycle
    fixed = organism_map.target_axis
    if getattr(axes, "target_axis", None) is not fixed:
        return False
    if getattr(dramp_evidence, "_kingdom", None) is not organism_map.evidence_kingdom:
        return False
    # Rebinding axes.target_axis is not enough. A module that did
    # `from ..conflict.axes import target_axis` BEFORE patch() ran holds the stock
    # classifier for good (silent_resolution does), so every loaded module that
    # carries the name must carry the fixed one. Checked at stamp time, when every
    # producer module is loaded, as well as at the entry guard. This is the failure
    # that put 250 fungal and oomycete pairs into an "antibacterial" count (methods 32c).
    for name, mod in list(sys.modules.items()):
        if name.startswith("src.") and mod is not None and name != "src.conflict.organism_map":
            held = getattr(mod, "target_axis", None)
            if held is not None and held is not fixed:
                return False
    return True


def stale_target_axis_holders() -> list[str]:
    """Names of loaded modules still holding a stock target_axis (for the error message)."""
    import sys
    from ..conflict import organism_map
    return sorted(n for n, m in list(sys.modules.items())
                  if n.startswith("src.") and m is not None
                  and getattr(m, "target_axis", None) not in (None, organism_map.target_axis)
                  and n != "src.conflict.axes")


def require_fixed_map(producer: str) -> None:
    """Refuse to emit figures without the fixed organism map.

    For a producer whose output is published (the driver's PRODUCERS list) this
    is called first thing in main(). A deliberate stock-map run — the driver's
    own `run_plain`, or a diagnostic — sets AMP_STOCK_MAP=allow and says so.
    """
    import os
    if fixed_organism_map_installed() or os.environ.get("AMP_STOCK_MAP") == "allow":
        return
    stale = stale_target_axis_holders()
    detail = (f"Modules already holding the STOCK classifier (imported before patch()): "
              f"{', '.join(stale)}.\n" if stale else "")
    raise SystemExit(
        f"{producer}: the fixed organism map is not installed, so this run would emit\n"
        f"stock-map figures that differ from the published ones (methods §33b).\n"
        f"{detail}"
        f"Run it through src.validate.recompute_orgmap, or call\n"
        f"  from src.validate.recompute_orgmap import patch; patch()\n"
        f"first, or set AMP_STOCK_MAP=allow to record a deliberate stock-map run.")


def stamp() -> dict[str, Any]:
    """Provenance block to embed in every generated report.

    The map flag is read live, not cached: the driver patches and unpatches
    within one process, so a cached value would describe the wrong run.
    """
    return {**_static_stamp(), "fixed_organism_map": fixed_organism_map_installed()}


@lru_cache(maxsize=1)
def _static_stamp() -> dict[str, Any]:
    """The parts that cannot change within a process: git and config state."""
    cfg = load_config()
    ref = cfg.get("reference_configuration") or {}
    sha = config_sha256()

    # Generated reports are excluded: a run that writes several would otherwise
    # mark every report after the first as dirty. That covers outputs/ and the
    # draw manifests in logs/. Inputs (code, config, logs/ label sheets) count.
    status = _git("status", "--porcelain", "--", ".", ":(exclude)outputs",
                  ":(exclude,glob)logs/*_manifest.json")
    describe = _git("describe", "--tags", "--always")
    tracked_config = _git("diff", "--name-only", "--", "config.yaml")

    return {
        "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "config_id": ref.get("id"),
        "config_frozen_on": ref.get("frozen_on"),
        "config_sha256": sha,
        "config_sha256_expected": ref.get("sha256"),
        # True when config.yaml differs from the frozen reference hash, so the
        # figures in this file are NOT the reference configuration's figures.
        "config_dirty": bool(ref.get("sha256")) and sha != ref.get("sha256"),
        "config_uncommitted": bool(tracked_config),
        "git_commit": _git("rev-parse", "HEAD"),
        "git_describe": (describe + "-dirty") if describe and status else describe,
        "git_branch": _git("rev-parse", "--abbrev-ref", "HEAD"),
        "git_dirty": bool(status),
    }


def stamped(report: dict) -> dict:
    """Return `report` with a provenance block attached."""
    return {"provenance": stamp(), **report}
