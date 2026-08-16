"""dbAMP acquisition.

Two kinds of artefact:
  1. `dbAMP2024.zip` — the full record table.
  2. Per-activity FASTA files — one file per activity label.

The activity files are the label source. Membership in `dbAMP_Antifungal.fasta`
means dbAMP asserts antifungal activity. **Absence from that file does not mean
dbAMP asserts no antifungal activity** — it means unannotated. That distinction
is Phase 2's job (§6.2) but it is the reason we cache every activity file
separately rather than flattening them here.

The zip is cached as-is and never unpacked into data/raw/ — extraction is a
Phase 2 transformation, and data/raw/ stays byte-identical to what we fetched.
"""

from __future__ import annotations

import logging
import zipfile

from ..utils.http import PoliteSession
from ..utils.manifest import Manifest
from .base import download_to_raw, raw_dir_for, rel, require_enabled

log = logging.getLogger(__name__)

DB = "dbamp"


def _count_fasta(path) -> int:
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        return sum(1 for line in fh if line.startswith(">"))


def _describe_zip(path) -> dict:
    """Inspect the archive without extracting it."""
    with zipfile.ZipFile(path) as zf:
        names = zf.namelist()
        return {
            "zip_members": names,
            "zip_member_count": len(names),
            "zip_uncompressed_bytes": sum(i.file_size for i in zf.infolist()),
        }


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
    with PoliteSession(cfg["rate_limit_seconds"],
                       tls_security_level=cfg.get("tls_security_level")) as session:
        for spec in cfg["bulk"]:
            filename = f"{spec['name']}.zip"
            url = f"{cfg['base_url']}/{spec['path']}"
            if download_to_raw(session, manifest, url=url, filename=filename, force=force):
                downloaded += 1
                extra = {"role": spec["role"], "kind": spec["kind"]}
                try:
                    extra.update(_describe_zip(raw_dir / filename))
                except zipfile.BadZipFile:
                    log.error("%s is not a valid zip — leaving it for inspection", filename)
                    extra["zip_error"] = "BadZipFile"
                manifest.record(filename, url=url, version=cfg["version_declared"],
                                extra=extra)
            else:
                cached += 1

        for fasta in cfg["activity_files"]:
            filename = f"activity/{fasta}"
            url = f"{cfg['base_url']}/{cfg['activity_dir']}/{fasta}"
            if download_to_raw(session, manifest, url=url, filename=filename, force=force):
                downloaded += 1
                activity = fasta.removeprefix("dbAMP_").removesuffix(".fasta")
                manifest.record(
                    filename,
                    url=url,
                    record_count=_count_fasta(raw_dir / filename),
                    version=cfg["version_declared"],
                    extra={"role": "activity_label", "kind": "fasta",
                           "source_activity_term": activity},
                )
            else:
                cached += 1

    manifest.save()
    log.info("dbAMP: %d downloaded, %d cached -> %s",
             downloaded, cached, rel(manifest.path))
    return {"db": DB, "downloaded": downloaded, "cached": cached,
            "manifest": str(manifest.path)}


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    acquire()
