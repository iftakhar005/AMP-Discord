"""The release's licensing decisions must rest on evidence that is in the repository.

Methods §35 decides what may be redistributed, and each decision rests on a
dated text: DBAASP's Terms and Conditions, DRAMP's home-page licence statement,
dbAMP's licence file. Those decisions are only as good as the evidence, so this
checks four things and fails on any:

  * the text exists at the path the methods cite;
  * its SHA-256 equals the value recorded in notes/provenance.md — recomputed
    here, not copied;
  * it is **tracked by git**. `data/raw/**` is ignored wholesale, so the evidence
    was untracked until 2026-11-23: a hash in a note is not evidence if the text
    it hashes is not in the repository.
  * `.gitattributes` marks it `-text`, because line-ending conversion on
    checkout would change the bytes and so the hash, which would leave the
    recorded value unverifiable for anyone who clones.

    .venv\\Scripts\\python.exe -m src.validate.licensing_evidence
"""

from __future__ import annotations

import hashlib
import json
import re
import subprocess

from ..utils.atomic import atomic_open
from ..utils.config import REPO_ROOT, resolve_path
from ..utils.provenance import stamped

OUT = resolve_path("tables")
RAW = resolve_path("raw")
EVIDENCE = {
    "dbaasp": {"path": RAW / "dbaasp" / "terms_2026-11-17.txt",
               "retrieved": "2026-11-17",
               "decision": "HOLD (2026-12-13): raw snapshot NOT redistributed until the author has read DBAASP's "
                          "Terms PDF and signed off in notes/dbaasp_redistribution_hold.md; code plus accession manifest only"},
    "dramp": {"path": RAW / "dramp" / "LICENSE_2026-11-18.txt",
              "retrieved": "2026-11-18",
              "decision": "general and clinical strata redistributed under CC BY 4.0; "
                          "patent stratum not redistributed and dropped from the study"},
    "dbamp": {"path": RAW / "dbamp" / "LICENSE_2026-11-18.txt",
              "retrieved": "2026-11-18",
              "decision": "not redistributed; regeneration code plus accession manifest"},
}


def tracked(path) -> bool:
    rel = str(path.relative_to(REPO_ROOT)).replace("\\", "/")
    r = subprocess.run(["git", "ls-files", "--error-unmatch", rel],
                       cwd=REPO_ROOT, capture_output=True, text=True)
    return r.returncode == 0


HOLD_FILE = REPO_ROOT / "notes" / "dbaasp_redistribution_hold.md"
SNAPSHOT = re.compile(r"^data/raw/dbaasp/peptides_(detail|list)")


def snapshot_hold() -> dict:
    """While the hold file carries no sign-off, the DBAASP snapshot must be neither tracked nor on origin."""
    text = HOLD_FILE.read_text(encoding="utf-8") if HOLD_FILE.exists() else ""
    signed = bool(re.search(r"^SIGN-OFF:\s*\S+", text, re.M))
    tracked_now = [p for p in subprocess.run(["git", "ls-files", "data/raw/dbaasp"], cwd=REPO_ROOT,
                                             capture_output=True, text=True).stdout.split() if SNAPSHOT.match(p)]
    on_origin = [p for p in subprocess.run(["git", "ls-tree", "-r", "--name-only", "origin/main"], cwd=REPO_ROOT,
                                           capture_output=True, text=True).stdout.split() if SNAPSHOT.match(p)]
    return {"hold_file_exists": HOLD_FILE.exists(), "signed_off": signed,
            "snapshot_tracked_by_git": tracked_now, "snapshot_on_origin_main": on_origin,
            "ok": HOLD_FILE.exists() and (signed or not (tracked_now or on_origin))}


def main() -> None:
    recorded = set(re.findall(r"SHA-256 ([0-9a-f]{64})",
                              (REPO_ROOT / "notes" / "provenance.md").read_text(encoding="utf-8")))
    attrs = (REPO_ROOT / ".gitattributes").read_text(encoding="utf-8") \
        if (REPO_ROOT / ".gitattributes").exists() else ""
    rows, failures = {}, []
    for name, e in EVIDENCE.items():
        p = e["path"]
        row = {"path": str(p.relative_to(REPO_ROOT)).replace("\\", "/"),
               "retrieved": e["retrieved"], "decision": e["decision"],
               "exists": p.exists()}
        if p.exists():
            row["sha256"] = hashlib.sha256(p.read_bytes()).hexdigest()
            row["sha256_recorded_in_provenance"] = row["sha256"] in recorded
            row["bytes"] = p.stat().st_size
        row["git_tracked"] = tracked(p) if p.exists() else False
        row["line_endings_pinned"] = bool(
            re.search(r"^data/raw/\*\*/(terms|LICENSE)_\*\.txt\s+-text\s*$", attrs, re.M))
        for k in ("exists", "sha256_recorded_in_provenance", "git_tracked", "line_endings_pinned"):
            if not row.get(k):
                failures.append(f"{name}: {k} is false")
        rows[name] = row

    hold = snapshot_hold()
    if not hold["ok"]:
        failures.append("dbaasp: snapshot is tracked or on origin while notes/dbaasp_redistribution_hold.md has no sign-off")
    summary = {
        "dbaasp_redistribution_hold": hold,
        "checks": "the text exists; its recomputed SHA-256 is the one recorded in "
                  "notes/provenance.md; it is tracked by git; its line endings are pinned",
        "why_tracking": "data/raw/** is ignored wholesale, so this evidence was untracked until "
                        "2026-11-23; a hash in a note is not evidence if the text is absent",
        "sources": rows, "failures": failures, "passes": not failures,
    }
    with atomic_open(OUT / "licensing_evidence.json") as fh:
        json.dump(stamped(summary), fh, indent=2, ensure_ascii=False)
    for name, r in rows.items():
        print(f"  {name:8s} {r['path']:40s} {r.get('bytes', 0):5d} B  "
              f"sha {r.get('sha256', '-')[:12]}  tracked={r['git_tracked']}  "
              f"hash_recorded={r.get('sha256_recorded_in_provenance')}")
    print(f"line endings pinned: {rows['dbaasp']['line_endings_pinned']}")
    print("-> licensing_evidence.json")
    assert not failures, failures


if __name__ == "__main__":
    main()
