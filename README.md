# AMP-Discord

Cross-database label-conflict audit for antimicrobial peptides.

Every AMP machine-learning paper builds its dataset by pooling public databases
that were curated by different groups under different inclusion criteria. The
same peptide sequence can therefore carry contradictory labels across them.
Nobody has measured how often this happens, or what it does to reported model
performance. This project measures it and releases a reconciled,
conflict-flagged dataset plus a decision rule for handling conflicted entries.

The deliverable is **the resource and the rule**, not a model leaderboard.

## Status

| Phase | Work | Status |
|---|---|---|
| 1 | Acquisition + manifest | In progress — 3 of 4 sources cached |
| 2 | Normalisation | Not started |
| 3 | Matching + conflict detection | Not started |
| 4 | Impact experiment | Not started |
| 5 | Release + write-up | Not started |

## Licensing

The code in this repository is released under the MIT licence (`LICENSE`). `boundcheck/` carries its own copy of the
same licence.

The DBAASP snapshot under `data/raw/dbaasp/` is not covered by that licence. It is redistributed under DBAASP's own
terms, whose Data Access Policy reads:

> DBAASP data is openly available and may be accessed, downloaded, copied, used, adapted, and redistributed without restriction. In return, users must acknowledge DBAASP as the source in publications, presentations, datasets, software, and other public materials that use DBAASP data or tools.

The terms text as retrieved is kept as `data/raw/dbaasp/terms_2026-12-13.txt` (4,007 bytes, SHA-256
`4153aac8283d1bc1c6fd583fcbc641f5ea8de4e92df5776b91f045c2db4b0bc7`); the acknowledgement to use is in
`data/raw/dbaasp/ACKNOWLEDGEMENT.txt`. The DRAMP general and clinical workbooks (`data/raw/dramp/general_amps.xlsx`, 11,687 rows, and
`data/raw/dramp/clinical_amps.xlsx`, 96 rows) are committed and redistributed, as pulled, under the licence DRAMP
states on its home page, Creative Commons Attribution 4.0 (text kept as `data/raw/dramp/LICENSE_2026-11-18.txt`,
SHA-256 `455e536dc348a57c735985e14346745b4294c4be9d6f44907c94705be64b98eb`). DRAMP asks users to cite DRAMP 5.0 and the
original articles for general and clinical AMPs; each row carries its `Pubmed_ID` and `Reference` columns for that. The
DRAMP patent workbook (`patent_amps.xlsx`, 18,715 rows) is **not** redistributed, because DRAMP asks for authorisation
for patent AMPs; it is git-ignored, and `src/validate/licensing_evidence.py` fails if it is ever tracked, or if either
redistributed workbook stops matching the SHA-256 in `data/raw/dramp/manifest.json`. The sequence-check FASTA
(`general_amps.fasta`) is a second download of the general stratum and also stays local.

dbAMP's licence file (`data/raw/dbamp/LICENSE_2026-12-23.txt`, SHA-256
`b2f9535a7d53a2ed20223fc7d91f253010c01e11bb1885e413617b3290a35cea`) grants academic use free of charge and no
redistribution right, so the dbAMP download, cards and activity files are not committed (accession manifest and
acquisition code only). Audit outputs under `outputs/tables/` do quote individual dbAMP accessions with the
measurement strings an audit used; the extent of that is stated in `notes/provenance.md`.

## Setup

```bash
python -m venv .venv
```

```bash
.venv\Scripts\python.exe -m pip install -r requirements.txt
```

The project uses its own venv deliberately: Phase 4 pulls in torch and LightGBM,
and those must not disturb other environments on the dev machine.

## Running Phase 1

```bash
.venv\Scripts\python.exe -m src.acquire.run_all
```

Re-running is a no-op when the cache is valid — every file is hash-checked
against its manifest. To see the gate status without downloading:

```bash
.venv\Scripts\python.exe -m src.acquire.run_all --gate-only
```

The DBAASP detail pull is ~25,000 rate-limited requests and takes a few hours.
It is resumable: interrupt it and re-run, and it picks up where it stopped.

```bash
.venv\Scripts\python.exe -m src.acquire.dbaasp --skip-details
```

## Data sources

Verified live 2026-08-16. Record counts are what we actually downloaded, not
what the papers claim.

| Source | Version | Route | Records cached | Status |
|---|---|---|---|---|
| DRAMP | V5.0 (files under legacy `DRAMP3.0_new/` path) | Bulk XLSX + FASTA | 11,687 general / 18,715 patent / 96 clinical | Cached |
| dbAMP | 3.0 (release 06/2024) | Bulk ZIP + 49 per-activity FASTA | zip + 10 activity files | Cached |
| DBAASP | 4.1.2 | Paginated JSON API | 25,069 | List cached; detail pull running |
| CAMPR4 | — | Web download | — | **DOWN (HTTP 503)** |
| APD | — | Web interface | — | No bulk download; skipped per spec §3 |
| LAMP2 | — | Web download | — | Host unreachable; optional, not pursued |

### Deviations from the original spec

The spec was written against an earlier snapshot of these resources. Three of
its assumptions no longer hold, and the corrections are recorded in
`config.yaml` rather than silently patched:

- **DBAASP's `https://dbaasp.org/api/v1` base is retired.** Every path under it
  answers HTTP 200 with an empty body. The live endpoints are
  `GET /peptides?offset=&limit=` and `GET /peptides/{id}`.
- **dbAMP moved** from `awi.cuhk.edu.cn` to `ycclab.cuhk.edu.cn`, and its server
  offers only `AES128-GCM-SHA256`, which OpenSSL 3.0 rejects at its default
  security level. We lower the cipher SECLEVEL for that host only; certificate
  and hostname verification stay on.
- **DRAMP is on V5.0**, not 4.0, though downloads are still served from a
  `DRAMP3.0_new/` URL path. The path label is stale, not the files.

## Layout

```
data/raw/        untouched downloads, cached, never edited (git-ignored; manifests committed)
data/interim/    per-database normalised tables
data/processed/  unified table, conflict table, final release
src/acquire/     one module per database
src/normalise/   sequence + label normalisation
src/match/       exact and near-match joining
src/conflict/    conflict detection and classification
src/experiment/  Phase 4 classifier impact study
src/report/      figure and table generation
logs/rejects/    every dropped record + reason code
config.yaml      all thresholds, URLs and vocabulary mappings
```

Rules: no magic numbers in code. `data/raw/` is append-only. Every dropped,
merged or renamed record is logged with a reason code — the reject log is a
deliverable, not debris.

## Open decisions

Four gates need a human ruling before their dependent phase can run. They are
tracked under `decisions:` in `config.yaml`.

| Decision | Blocks | Question |
|---|---|---|
| Fourth database | Phase 1 | CAMPR4 is down. Wait, substitute, or proceed with three? |
| Stereochemistry | Phase 2 | Treat a D-form peptide as identical to its L-form? |
| Low conflict rate | Phase 3 | If the strict rate is <1%, pivot to the resource framing? |
| Licensing | Phase 5 | Redistribute raw records, or ship regeneration code only? |

## Licence

Code: to be decided before release. Data: each source carries its own terms —
DRAMP is CC BY 4.0; dbAMP is not redistributed (academic use, no redistribution grant). DBAASP's Data Access Policy permits
redistribution without restriction on condition of acknowledgement; the snapshot is in `data/raw/dbaasp/`, and the
required acknowledgement and citation are in `data/raw/dbaasp/ACKNOWLEDGEMENT.txt` (copy them, do not paraphrase).
