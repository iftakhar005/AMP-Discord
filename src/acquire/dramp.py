"""DRAMP acquisition.

Bulk XLSX/FASTA files over plain HTTP. No API, no pagination.

Note on versioning: the homepage advertises V5.0 while the files are still
served from a legacy `DRAMP3.0_new/` URL path. We record the URL we actually
used and the record count we actually got — we do not assume the path label is
the version. Whatever the count turns out to be goes in the manifest and gets
sanity-checked against the homepage figure in the Phase 1 gate.
"""

from __future__ import annotations

import logging

from ..utils.http import PoliteSession
from ..utils.manifest import Manifest
from .base import download_to_raw, raw_dir_for, rel, require_enabled

log = logging.getLogger(__name__)

DB = "dramp"


def _count_records(path, kind: str) -> int | None:
    """Count records without modifying the file. None if not countable here."""
    if kind == "fasta":
        with open(path, "r", encoding="utf-8", errors="replace") as fh:
            return sum(1 for line in fh if line.startswith(">"))
    if kind == "xlsx":
        try:
            import openpyxl
        except ImportError:
            log.warning("openpyxl not installed; skipping row count for %s", path.name)
            return None
        wb = openpyxl.load_workbook(path, read_only=True)
        try:
            # header row excluded
            return max(wb[wb.sheetnames[0]].max_row - 1, 0)
        finally:
            wb.close()
    return None


def acquire(force: bool = False) -> dict:
    cfg = require_enabled(DB)
    raw_dir = raw_dir_for(DB)
    manifest = Manifest(raw_dir)
    manifest.set_meta(
        source=cfg["name"],
        homepage=cfg["homepage"],
        licence=cfg["licence"],
        version_declared=cfg["version_declared"],
        base_url=cfg["base_url"],
    )

    downloaded, cached = 0, 0
    with PoliteSession(cfg["rate_limit_seconds"]) as session:
        for spec in cfg["files"]:
            filename = spec["path"]
            url = f"{cfg['base_url']}/{spec['path']}"
            fetched = download_to_raw(
                session, manifest, url=url, filename=filename, force=force
            )
            if fetched:
                downloaded += 1
                manifest.record(
                    filename,
                    url=url,
                    record_count=_count_records(raw_dir / filename, spec["kind"]),
                    version=cfg["version_declared"],
                    extra={"role": spec["role"], "kind": spec["kind"],
                           "dataset": spec["name"]},
                )
            else:
                cached += 1

    manifest.save()
    log.info("DRAMP: %d downloaded, %d cached -> %s",
             downloaded, cached, rel(manifest.path))
    return {"db": DB, "downloaded": downloaded, "cached": cached,
            "manifest": str(manifest.path)}


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    acquire()
