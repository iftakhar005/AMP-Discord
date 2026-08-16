"""DBAASP acquisition — paginated API client.

The `https://dbaasp.org/api/v1` base named in the spec is retired: every path
under it answers HTTP 200 with an empty body. The endpoints below are the ones
the live v4 site itself calls, confirmed by observing its network traffic.

Two stages:
  1. **List** — `GET /peptides?offset=N&limit=M` returns `{totalCount, data[]}`.
     Gives ids, names, sequences, terminal modifications. No activity data.
  2. **Detail** — `GET /peptides/{id}` returns the full card: `targetActivities`
     (MIC values, target species, growth medium, salt), `targetGroups`,
     `sourceGenes`, `unusualAminoAcids`, `intrachainBonds`.

Stage 2 is where the labels live, so it is not optional. ~25k requests at the
configured rate; the run is resumable and checkpointed, so a crash costs at most
`checkpoint_every` records.

Two things in this data matter for Phase 2 and are preserved verbatim here:
  * **Lowercase letters encode D-amino acids** (e.g. `KVvvKWVvKvVK`). Nothing in
    this module uppercases anything.
  * Multimers carry an empty top-level `sequence` with the real sequences in
    `monomers[]`. Do not read `sequence` and assume it is populated.
"""

from __future__ import annotations

import json
import logging
from pathlib import Path

from ..utils.http import PoliteSession
from ..utils.manifest import Manifest
from .base import raw_dir_for, rel, require_enabled

log = logging.getLogger(__name__)

DB = "dbaasp"
LIST_FILE = "peptides_list.jsonl"
DETAIL_FILE = "peptides_detail.jsonl"


def _read_jsonl(path: Path) -> list[dict]:
    """Read a JSONL file, tolerating a truncated final line from a crash."""
    if not path.exists():
        return []
    records, bad_tail = [], 0
    with open(path, "r", encoding="utf-8") as fh:
        lines = fh.readlines()
    for i, line in enumerate(lines):
        line = line.strip()
        if not line:
            continue
        try:
            records.append(json.loads(line))
        except json.JSONDecodeError:
            if i == len(lines) - 1:
                bad_tail = 1          # interrupted mid-write; drop it and resume
            else:
                raise
    if bad_tail:
        log.warning("dropped truncated final line of %s (resuming)", path.name)
    return records


def _rewrite_jsonl(path: Path, records: list[dict]) -> None:
    tmp = path.with_suffix(path.suffix + ".tmp")
    with open(tmp, "w", encoding="utf-8") as fh:
        for rec in records:
            fh.write(json.dumps(rec, ensure_ascii=False) + "\n")
    tmp.replace(path)


def fetch_list(session: PoliteSession, api: dict, raw_dir: Path,
               force: bool = False) -> list[dict]:
    """Stage 1: page through /peptides, caching to JSONL. Resumable."""
    path = raw_dir / LIST_FILE
    if force and path.exists():
        path.unlink()

    records = _read_jsonl(path)
    seen = {r["id"] for r in records}
    if records:
        log.info("resuming list pull with %d records already cached", len(records))
        _rewrite_jsonl(path, records)     # normalise away any dropped tail

    page_size = api["page_size"]
    offset = len(records)
    total = None

    with open(path, "a", encoding="utf-8") as fh:
        while total is None or offset < total:
            url = f"{api['list_url']}?offset={offset}&limit={page_size}"
            payload = session.get_json(url)
            if total is None:
                total = payload["totalCount"]
                log.info("DBAASP reports totalCount=%d", total)
            batch = payload.get("data", [])
            if not batch:
                # On a resumed run the first request exists only to learn `total`;
                # an empty page at exactly `total` means we were already complete.
                if offset >= total:
                    log.info("list already complete at %d records", offset)
                else:
                    log.warning("empty page at offset=%d; stopping short of total=%d",
                                offset, total)
                break
            new = 0
            for rec in batch:
                if rec["id"] in seen:
                    continue
                seen.add(rec["id"])
                fh.write(json.dumps(rec, ensure_ascii=False) + "\n")
                records.append(rec)
                new += 1
            fh.flush()
            offset += len(batch)
            log.info("list: offset=%d/%s (+%d new)", offset, total, new)

    return records


def fetch_details(session: PoliteSession, api: dict, raw_dir: Path,
                  peptide_ids: list[int], checkpoint_every: int,
                  force: bool = False) -> list[dict]:
    """Stage 2: fetch each peptide card. Resumable — skips ids already on disk."""
    path = raw_dir / DETAIL_FILE
    if force and path.exists():
        path.unlink()

    done = _read_jsonl(path)
    have = {r["id"] for r in done if isinstance(r, dict) and "id" in r}
    if done:
        log.info("resuming detail pull with %d records already cached", len(done))
        _rewrite_jsonl(path, done)

    todo = [pid for pid in peptide_ids if pid not in have]
    log.info("detail: %d to fetch, %d already cached", len(todo), len(have))

    failures: list[int] = []
    with open(path, "a", encoding="utf-8") as fh:
        for n, pid in enumerate(todo, start=1):
            url = api["detail_url"].format(id=pid)
            try:
                rec = session.get_json(url)
            except Exception as exc:            # noqa: BLE001 - logged, not swallowed
                log.error("detail fetch failed for id=%s: %s", pid, exc)
                failures.append(pid)
                continue
            fh.write(json.dumps(rec, ensure_ascii=False) + "\n")
            done.append(rec)
            if n % checkpoint_every == 0:
                fh.flush()
                log.info("detail: %d/%d fetched", n, len(todo))
        fh.flush()

    if failures:
        fail_path = raw_dir / "detail_failures.json"
        fail_path.write_text(json.dumps(sorted(failures), indent=2), encoding="utf-8")
        log.warning("%d detail fetches failed; ids written to %s",
                    len(failures), rel(fail_path))

    return done


def acquire(force: bool = False, skip_details: bool = False) -> dict:
    cfg = require_enabled(DB)
    api = cfg["api"]
    raw_dir = raw_dir_for(DB)
    manifest = Manifest(raw_dir)
    manifest.set_meta(
        source=cfg["name"],
        homepage=cfg["homepage"],
        licence=cfg["licence"],
        version_declared=cfg["version_declared"],
        list_url=api["list_url"],
        detail_url=api["detail_url"],
        api_note="spec's /api/v1 base is retired (200 with empty body); "
                 "these are the endpoints the live v4 site calls",
    )

    with PoliteSession(cfg["rate_limit_seconds"]) as session:
        listing = fetch_list(session, api, raw_dir, force=force)
        manifest.record(LIST_FILE, url=f"{api['list_url']}?offset=&limit=",
                        record_count=len(listing), version=cfg["version_declared"],
                        extra={"role": "primary", "kind": "jsonl", "stage": "list"})

        expected = api.get("expected_total")
        if expected and abs(len(listing) - expected) > 0.1 * expected:
            log.warning("list count %d differs from expected %d by >10%% — "
                        "check whether the database grew or the pull is short",
                        len(listing), expected)

        if not skip_details:
            details = fetch_details(
                session, api, raw_dir,
                peptide_ids=[r["id"] for r in listing],
                checkpoint_every=cfg["checkpoint_every"],
                force=force,
            )
            manifest.record(DETAIL_FILE, url=api["detail_url"],
                            record_count=len(details), version=cfg["version_declared"],
                            extra={"role": "primary", "kind": "jsonl", "stage": "detail"})

    manifest.save()
    log.info("DBAASP -> %s", rel(manifest.path))
    return {"db": DB, "list_records": len(listing), "manifest": str(manifest.path)}


if __name__ == "__main__":
    import argparse

    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true", help="ignore cache and refetch")
    ap.add_argument("--skip-details", action="store_true",
                    help="stage 1 only (fast; no activity data)")
    args = ap.parse_args()
    acquire(force=args.force, skip_details=args.skip_details)
