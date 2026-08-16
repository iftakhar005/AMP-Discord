"""Download manifests and cache validation.

Every file in data/raw/ is described by an entry here: where it came from, when,
its SHA256, how many records it holds, and the version string the source
advertised at download time. `data/raw/` is append-only; if a hash mismatches,
that is a finding to report, not a file to silently overwrite.
"""

from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

MANIFEST_NAME = "manifest.json"


def sha256_file(path: Path, chunk_size: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(chunk_size), b""):
            h.update(chunk)
    return h.hexdigest()


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


class Manifest:
    """Read/write the manifest for one source database's raw directory."""

    def __init__(self, raw_dir: Path) -> None:
        self.raw_dir = raw_dir
        self.raw_dir.mkdir(parents=True, exist_ok=True)
        self.path = raw_dir / MANIFEST_NAME
        self.entries: dict[str, dict[str, Any]] = {}
        self.meta: dict[str, Any] = {}
        if self.path.exists():
            with open(self.path, "r", encoding="utf-8") as fh:
                blob = json.load(fh)
            self.entries = blob.get("files", {})
            self.meta = blob.get("meta", {})

    def is_cached(self, filename: str) -> bool:
        """True only if the file exists AND its hash still matches the manifest.

        A present-but-changed file returns False and is reported by `verify`;
        it is never treated as a valid cache hit.
        """
        entry = self.entries.get(filename)
        if entry is None:
            return False
        target = self.raw_dir / filename
        if not target.exists():
            return False
        return sha256_file(target) == entry["sha256"]

    def record(
        self,
        filename: str,
        *,
        url: str,
        record_count: int | None = None,
        version: str | None = None,
        extra: dict[str, Any] | None = None,
    ) -> dict[str, Any]:
        """Hash the downloaded file and add its manifest entry."""
        target = self.raw_dir / filename
        entry = {
            "url": url,
            "downloaded_at": utc_now(),
            "sha256": sha256_file(target),
            "bytes": target.stat().st_size,
            "record_count": record_count,
            "source_version": version,
        }
        if extra:
            entry.update(extra)
        self.entries[filename] = entry
        return entry

    def set_meta(self, **kwargs: Any) -> None:
        self.meta.update(kwargs)

    def verify(self) -> list[str]:
        """Return a list of problems: missing files or hash mismatches."""
        problems = []
        for filename, entry in self.entries.items():
            target = self.raw_dir / filename
            if not target.exists():
                problems.append(f"MISSING {filename}")
            elif sha256_file(target) != entry["sha256"]:
                problems.append(f"HASH MISMATCH {filename}")
        return problems

    def save(self) -> None:
        blob = {
            "meta": {**self.meta, "written_at": utc_now()},
            "files": self.entries,
        }
        with open(self.path, "w", encoding="utf-8") as fh:
            json.dump(blob, fh, indent=2, sort_keys=True)
            fh.write("\n")
