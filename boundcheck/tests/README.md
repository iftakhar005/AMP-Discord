# Tests

    python -m unittest discover -s boundcheck/tests          # synthetic tests; the six-input tests are skipped

The six-input tests compare the checker with `outputs/tables/ref3_orgmap/uniform_bound_match.json` of the AMP-Discord
repository. They need the real inputs, which are third-party data and are not committed. Set:

| variable | file |
|---|---|
| `BOUNDCHECK_SNAPSHOT` | DBAASP `peptides_detail.jsonl` (or `.jsonl.gz`) |
| `BOUNDCHECK_AMPBENCH` | AMPBench-MT `mic_regression_all.csv` |
| `BOUNDCHECK_ECSA` | `AMP_regression_EC_SA/data/EC.csv` |
| `BOUNDCHECK_RAW_DATA` | `Antimicrobial-Peptides/data/DBAASP.data` |
| `BOUNDCHECK_GRAMPA` | `grampa.csv` |
| `BOUNDCHECK_CORPUS` | the corpus export JSON (`{"corpus": [[sequence, log10 µM], ...]}`) |
| `BOUNDCHECK_BATTLEAMP` | the `battleamp-snakemake` clone (a directory) |
| `BOUNDCHECK_REFERENCE` | `uniform_bound_match.json` |

Bands asserted at ±5%: n within 6% of the reference, rate within 2 points, null mean within 2 points. Measured differences
are in the README.
