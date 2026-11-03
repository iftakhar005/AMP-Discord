"""Dated DRAMP re-pull, kept alongside the Phase 1 cache (which is not touched).

DRAMP updates every few months; the Phase 1 cache (data/raw/dramp/,
2026-08-16) may be behind the current release. This fetches the same files
from the same URLs into data/raw/dramp_snapshots/<UTC date>/ with its own
manifest (retrieval time, sha256, record counts), so both snapshots can be
diffed and every downstream figure can name the snapshot it used.

The frozen config is not edited: URLs and the file list are read from it.

    .venv\\Scripts\\python.exe -m src.acquire.dramp_snapshot
"""

from __future__ import annotations

import logging
from datetime import datetime, timezone

from ..utils.config import load_config, resolve_path
from ..utils.http import PoliteSession
from ..utils.manifest import Manifest
from .base import download_to_raw, rel
from .dramp import _count_records

log = logging.getLogger(__name__)


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(levelname)-7s %(message)s")
    cfg = load_config()["sources"]["dramp"]
    stamp = datetime.now(timezone.utc)
    snap = resolve_path("raw") / "dramp_snapshots" / stamp.strftime("%Y-%m-%d")
    snap.mkdir(parents=True, exist_ok=True)
    manifest = Manifest(snap)
    manifest.set_meta(source=cfg["name"], homepage=cfg["homepage"], licence=cfg["licence"],
                      version_declared=cfg["version_declared"], base_url=cfg["base_url"],
                      snapshot_started_utc=stamp.isoformat(timespec="seconds"),
                      purpose="re-pull for diff against Phase 1 cache (data/raw/dramp/)")
    with PoliteSession(cfg["rate_limit_seconds"]) as session:
        for spec in cfg["files"]:
            url = f"{cfg['base_url']}/{spec['path']}"
            download_to_raw(session, manifest, url=url, filename=spec["path"], force=True)
            manifest.record(spec["path"], url=url,
                            record_count=_count_records(snap / spec["path"], spec["kind"]),
                            version=cfg["version_declared"],
                            extra={"role": spec["role"], "kind": spec["kind"],
                                   "dataset": spec["name"]})
    manifest.save()
    print(f"snapshot -> {rel(snap)}")


if __name__ == "__main__":
    main()
