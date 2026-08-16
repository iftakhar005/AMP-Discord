"""Shared acquisition helpers.

Contract every acquirer honours:
  * writes only into data/raw/<db>/
  * never edits a downloaded file
  * re-running with a valid cache is a no-op
  * records a manifest entry for every file it fetches
"""

from __future__ import annotations

import logging

from ..utils.config import REPO_ROOT, resolve_path, source_config
from ..utils.http import PoliteSession
from ..utils.manifest import Manifest

log = logging.getLogger(__name__)


def raw_dir_for(db: str):
    """data/raw/<db>/, created if absent."""
    d = resolve_path("raw") / db
    d.mkdir(parents=True, exist_ok=True)
    return d


def download_to_raw(
    session: PoliteSession,
    manifest: Manifest,
    *,
    url: str,
    filename: str,
    force: bool = False,
) -> bool:
    """Fetch `url` into the manifest's raw dir as `filename`.

    Returns True if a download happened, False if the cache was already valid.
    Writes to a .part file first so an interrupted download never looks cached.
    """
    if not force and manifest.is_cached(filename):
        log.info("cached  %s", filename)
        return False

    target = manifest.raw_dir / filename
    target.parent.mkdir(parents=True, exist_ok=True)
    part = target.with_suffix(target.suffix + ".part")

    log.info("fetching %s -> %s", url, filename)
    resp = session.get(url, stream=True)
    with open(part, "wb") as fh:
        for chunk in resp.iter_content(chunk_size=1 << 16):
            if chunk:
                fh.write(chunk)
    part.replace(target)
    return True


def rel(path) -> str:
    """Repo-relative path for readable logging."""
    try:
        return str(path.relative_to(REPO_ROOT))
    except ValueError:
        return str(path)


def enabled_sources() -> list[str]:
    """Source keys with `enabled: true`, in config order."""
    from ..utils.config import load_config
    return [k for k, v in load_config()["sources"].items() if v.get("enabled")]


def require_enabled(db: str) -> dict:
    cfg = source_config(db)
    if not cfg.get("enabled"):
        raise RuntimeError(
            f"source {db!r} is disabled in config.yaml: {cfg.get('status', 'no reason given')}"
        )
    return cfg
