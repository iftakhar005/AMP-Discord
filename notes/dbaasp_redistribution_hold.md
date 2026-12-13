# HOLD: the raw DBAASP snapshot is not to be published (2026-12-13)

State: **HOLD.** Nothing in this repository, its releases, a data archive or a supplement may contain
`data/raw/dbaasp/peptides_detail.jsonl`, `peptides_list.jsonl` or any record-level extract of DBAASP
until the line `SIGN-OFF:` below is filled in by the author.

Why. Notes §35 decided on 2026-11-17 that the raw snapshot could be redistributed, resting on the text
of DBAASP's rendered Terms and Conditions page (`data/raw/dbaasp/terms_2026-11-17.txt`). A verification
pass reports that DBAASP also publishes a bespoke terms-and-conditions PDF, not an open licence, and
reads "freely accessible at dbaasp.org" as an access statement, not a redistribution grant. That PDF has
not been read in this repository, and the page text and the PDF may differ. The decision in §35 is
therefore suspended, not reversed.

What is allowed meanwhile: regeneration code, the accession manifest and hashes
(`data/raw/dbaasp/manifest.json`), the saved terms text, and aggregate figures derived from the snapshot.
`licensing_evidence.py` fails while the snapshot is tracked by git or present on `origin/main` and this
file carries no sign-off. A local `pre-push` hook refuses a push whose tree tracks the snapshot.

SIGN-OFF:
