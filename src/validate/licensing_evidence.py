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
    "dbaasp": {"path": RAW / "dbaasp" / "terms_2026-12-13.txt",
               "retrieved": "2026-12-13",
               "decision": "raw records redistributed (list as pulled; detail as a deterministic gzip) with the "
                          "required acknowledgement, which is kept verbatim in ACKNOWLEDGEMENT.txt"},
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


ACK_FILE = RAW / "dbaasp" / "ACKNOWLEDGEMENT.txt"
SNAPSHOT_GZ = RAW / "dbaasp" / "peptides_detail.jsonl.gz"
REQUIRED_ACK = ("Data were obtained from the DBAASP (https://dbaasp.org) which is an open-access AMP data "
                "resource supported by I. Beritashvili Center of Experimental Biomedicine (IBCEB), Tbilisi, "
                "Georgia and the National Institute of Allergy and Infectious Diseases (NIAID) Office of Cyber "
                "Infrastructure and Computational Biology (OCICB) in Bethesda, MD. These data were collected "
                "and submitted by members of the DBAASP team.")
REQUIRED_DOI = "https://doi.org/10.1093/nar/gkaa991"


def snapshot_and_acknowledgement() -> dict:
    """The redistributed DBAASP snapshot is tracked, hashes to the manifest, and the acknowledgement
    the Data Access Policy requires is in the repository verbatim."""
    import gzip
    manifest = json.loads((RAW / "dbaasp" / "manifest.json").read_text(encoding="utf-8"))["files"]
    h = hashlib.sha256()
    if SNAPSHOT_GZ.exists():
        with gzip.open(SNAPSHOT_GZ, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
    ack_text = ACK_FILE.read_text(encoding="utf-8") if ACK_FILE.exists() else ""
    row = {"detail_gz_tracked": tracked(SNAPSHOT_GZ) if SNAPSHOT_GZ.exists() else False,
           "list_tracked": tracked(RAW / "dbaasp" / "peptides_list.jsonl"),
           "detail_gz_uncompressed_sha256_equals_manifest":
               SNAPSHOT_GZ.exists() and h.hexdigest() == manifest["peptides_detail.jsonl"]["sha256"],
           "acknowledgement_file_tracked": tracked(ACK_FILE) if ACK_FILE.exists() else False,
           "acknowledgement_verbatim_present": REQUIRED_ACK in ack_text,
           "citation_doi_present": REQUIRED_DOI in ack_text}
    row["ok"] = all(row.values())
    return row


DRAMP_REDISTRIBUTED = ("general_amps.xlsx", "clinical_amps.xlsx")
DRAMP_WITHHELD = ("patent_amps.xlsx",)


def dramp_redistribution() -> dict:
    """The repository does what the DRAMP decision says: the general and clinical workbooks are tracked and hash
    to the manifest; the patent workbook is not tracked."""
    manifest = json.loads((RAW / "dramp" / "manifest.json").read_text(encoding="utf-8"))["files"]
    row = {}
    for name in DRAMP_REDISTRIBUTED:
        p = RAW / "dramp" / name
        row[f"{name}_tracked"] = tracked(p) if p.exists() else False
        row[f"{name}_sha256_equals_manifest"] = (
            p.exists() and hashlib.sha256(p.read_bytes()).hexdigest() == manifest[name]["sha256"])
    for name in DRAMP_WITHHELD:
        p = RAW / "dramp" / name
        row[f"{name}_not_tracked"] = not (tracked(p) if p.exists() else False)
    row["ok"] = all(row.values())
    return row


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

    snap = snapshot_and_acknowledgement()
    for k, v in snap.items():
        if k != "ok" and not v:
            failures.append(f"dbaasp snapshot/acknowledgement: {k} is false")
    dramp = dramp_redistribution()
    for k, v in dramp.items():
        if k != "ok" and not v:
            failures.append(f"dramp redistribution: {k} is false")
    summary = {
        "dbaasp_snapshot_and_acknowledgement": snap,
        "dramp_redistribution": dramp,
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
