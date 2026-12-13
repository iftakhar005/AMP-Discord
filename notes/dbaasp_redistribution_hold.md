# LIFTED 2026-12-13: the raw DBAASP snapshot may be published (record of the hold)

State: **LIFTED.** This file records why the snapshot was held and why it was released.

Why it was held. Notes §35 decided on 2026-11-17 that the raw snapshot could be redistributed, resting on the
rendered Terms and Conditions page (`data/raw/dbaasp/terms_2026-11-17.txt`). A verification pass then reported
that DBAASP publishes a bespoke terms PDF, not an open licence, and read "freely accessible" as an access
statement. The decision was suspended on 2026-12-13 until the author had read the primary document. While the
hold stood, `licensing_evidence.py` failed if the snapshot was tracked or on `origin/main`, and a local
`pre-push` hook refused such a push. Both are removed; the check is replaced by one that verifies the opposite:
the snapshot is tracked, hashes to the manifest, and the acknowledgement is present verbatim.

Why it was released. The current Terms and Conditions page (`https://dbaasp.org/terms-and-conditions`, saved as
`data/raw/dbaasp/terms_2026-12-13.txt`, SHA-256 4153aac8283d1bc1c6fd583fcbc641f5ea8de4e92df5776b91f045c2db4b0bc7)
states that DBAASP data "may be accessed, downloaded, copied, used, adapted, and redistributed without
restriction", conditional on acknowledgement, and extends the acknowledgement to data used "after modification,
combination with other data, or redistribution". It has no non-distribution clause. The required acknowledgement
and citation are kept verbatim in `data/raw/dbaasp/ACKNOWLEDGEMENT.txt`.

What was not done. `https://dbaasp.org/docs/DBAASP_Terms_And_Conditions.pdf` returned HTTP 200 with an empty
body (0 bytes) to urllib, curl and the in-app browser on 2026-12-13, so no PDF was read or hashed here; the page
links to none. The saved 2026-11-17 text already contained the same policy wording as the 2026-12-13 page, so it
was not an older or partial version of that policy; where the earlier contrary reading came from is the author's
account (a stale search-index copy) and was not verified here.

SIGN-OFF: 2026-12-13, authorised by Ifty in chat, on the basis above.
