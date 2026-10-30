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


@lru_cache(maxsize=1)
def stamp() -> dict[str, Any]:
    """Provenance block to embed in every generated report."""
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
