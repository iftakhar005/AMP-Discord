# boundcheck

Does a released antimicrobial-peptide dataset store a source database's **censored** MIC (`>X`) as a point value?

Given a dataset file and a snapshot of the source database (DBAASP-style JSONL), `boundcheck` finds every
(sequence, species) pair that the snapshot holds **only as `>X` bounds**, looks up what the dataset stores for that
pair, and reports how often a stored value lies within ±tol of a bound, against a permutation null, at four
tolerances at once. It also flags every match that was reached **only through a unit conversion** of a censored record
(a `>64 µg/ml` bound that the dataset holds as a µM number, or the reverse), which is where a bound acquires a
mass-dependent value.

It is the standalone form of `src/validate/uniform_bound_match.py` in the AMP-Discord audit (notes §39h) and agrees
with it to within a few pairs on the six benchmarks (table below).

## Install and run

```powershell
pip install -e boundcheck            # needs Python >= 3.11 and numpy
boundcheck data.csv peptides_detail.jsonl --layout ampbench_mt
boundcheck data.csv peptides_detail.jsonl.gz --layout my_layout.toml --json-out out.json --flagged-out converted.csv
boundcheck --list-layouts
python -m boundcheck ...             # without installing: PYTHONPATH=boundcheck/src
```

Options: `--tolerances 0.001,0.01,0.05,0.11` (relative), `--draws 2000`, `--seed`, `--flag-tolerance 0.01`,
`--snapshot-layout`, `--max-matrix-pairs 12000`, `--no-hash`. Output: a table of window × (n, matches, rate, null mean,
null p97.5), the unit-conversion flag counts, optional JSON (inputs are hashed with SHA-256 unless `--no-hash`) and an
optional CSV of the converted pairs.

## The rule (fixed, so numbers are comparable between datasets)

- unit: one (UPPER sequence, canonical species) pair; species at species rank only
- population: pairs whose snapshot MIC rows are bounds only and that the dataset also holds
- stored side: every value the dataset holds for the pair, in µM (duplicates collapsed); bound side: every `>X` bound, in µM
- match: any stored value within ±tol of any bound, `|stored / bound − 1| ≤ tol`; no median, minimum or geometric mean
- null: the stored-value **lists** are permuted among the same pairs (a list moves as a unit), each pair's bounds are tested
  against the list it receives, 2,000 permutations, one set of permutations for all tolerances
- mass: average residue masses + 18.015 Da, the same on both sides of every comparison
- conversion flag: a pair is `converted` when every matching bound is in a different unit class (molar vs mass) from the
  dataset's own number, `partly` when some are, `not_converted` otherwise. The dataset's unit class comes from its layout

## Layouts: a new file layout is a config, not code

A dataset layout is a TOML file. Three input formats exist:

| `[input] format` | reads | fields are |
|---|---|---|
| `table` | CSV/TSV (`delimiter`), optional `glob`/`exclude` when the dataset is a directory | column names |
| `records` | JSON, JSONL or a Python literal (`parse = "json"`, `"jsonl"` or `"pyliteral"`; literals only, nothing is executed); `records_path` = dotted path to the list | dotted paths or list positions (`"0"`, `"1"`) |
| `mapping` | a dict keyed by sequence with a nested per-organism dict (`fields.items`, `fields.item_species_key_index`) | `@key`, `@item_key`, `entry.<path>`, or a path inside the item |

```toml
name = "my dataset"
scope = "E. coli only"            # printed with the result; state the species scope

[input]
format = "table"

[fields]
sequence = "SEQUENCE"             # or: sequence_from_id = "ID"  (resolved through the snapshot's ids)
species  = "organism"             # or: fixed_species = "escherichia coli"
species_scope = ["escherichia coli"]      # optional: keep only these canonical species

[value]
field = "MIC"
scale = "linear"                  # linear | log10 (value is log10 of the number) | pmic (6 - log10 µM)
unit  = "uM"                      # fixed: uM, nM, mM, ug/ml     -- or --
# unit_field = "unit"             # per row, with an optional [value.unit_map] raw -> canonical

[[filters]]                       # optional, any number
field = "database"
equals = "DBAASP"                 # or: in = ["DBAASP", "APD"]

[species_aliases]                 # optional, for names the built-in rule cannot resolve
"coli k12" = "escherichia coli"
```

Seven layouts ship in `src/boundcheck/layouts/`: the DBAASP snapshot (`dbaasp_jsonl`) and the six benchmark layouts
(`ampbench_mt`, `ecsa`, `grampa_raw_dbaasp_data`, `grampa_csv`, `amp_corpus`, `battleamp`). A snapshot layout names the
fields of the JSONL (id, sequence, activities list, measure, species, concentration, unit).

## Tests

`python -m unittest discover -s boundcheck/tests` runs 14 synthetic tests (parser, mass, species, layouts, the three
formats, both null code paths agreeing exactly, the conversion flag, the CLI) and, when the environment names the six
real inputs (`boundcheck/tests/README.md`), six comparisons against the AMP-Discord artefact.

Agreement with `uniform_bound_match.json` at ±5% (this checker | the audit, which used a curated organism map):

| Dataset | n | matches | rate | species in test | converted of matched at ±1% |
|---|---|---|---|---|---|
| AMPBench-MT | 5,850 \| 5,846 | 5,656 \| 5,655 | 96.68% \| 96.73% | 207 \| 205 | 2,857 of 5,654 |
| EC-SA `EC.csv` | 725 \| 725 | 714 \| 714 | 98.48% \| 98.48% | 1 \| 1 | 377 of 714 |
| GRAMPA raw `DBAASP.data` | 4,549 \| 4,543 | 4,535 \| 4,529 | 99.69% \| 99.69% | 206 \| 203 | 0 of 4,534 |
| GRAMPA `grampa.csv` | 4,329 \| 4,324 | 4,318 \| 4,313 | 99.75% \| 99.75% | 204 \| 201 | 2,199 of 4,317 |
| Antimicrobial-Peptides corpus (all rows) | 571 \| 571 | 532 \| 532 | 93.17% \| 93.17% | 1 \| 1 | 276 of 530 |
| BATTLE-AMP species tables | 3,340 \| 3,340 | 3,339 \| 3,339 | 99.97% \| 99.97% | 5 \| 5 | 1,737 of 3,339 |

The differences (a few pairs, two or three species) come from the species rule: this package's rule-based
canonicaliser is not the audit's curated organism map. Null means agree to the third decimal. A pair counts as
`converted` when matching needed a mass conversion; the raw scrape stores each number in DBAASP's own unit, so it has none.

## What the adapter cannot handle (limitations)

- **Layouts.** Only delimited tables, JSON/JSONL/Python-literal records and sequence-keyed mappings. Not: wide tables with
  one column per organism, Excel/SQL/XML/FASTA, several files joined on a key, and cells that hold several values
  (`16-128` is not a number and the row is dropped, counted as `rows_without_a_positive_number`).
- **Scopes defined by another part of the file.** The corpus layout reads every row; the audit's second corpus row
  ("DBAASP-only", rows whose records all come from DBAASP) needs a join to a second list in the same file and cannot be
  written as a layout.
- **Aggregated values.** A dataset number that is a mean, geometric mean or minimum over several records is compared as
  given; the checker does not take it apart, so a pair that mixes a bound with other records' values is under-matched.
- **Keys.** Pairs are keyed on sequence and species. Peptide modifications, D-residues, cyclisation and the molecule
  behind a sequence are not distinguished (two DBAASP ids with one sequence pool). A sequence with a non-standard
  letter has no mass, so its µg/ml rows (both sides) are dropped and counted. Datasets keyed only on another database's
  id (APD, DRAMP) are unsupported; `sequence_from_id` resolves DBAASP ids only. Strain level is not tested.
- **Species.** The canonicaliser is rule-based (genus + epithet, initial+epithet abbreviations resolved against the
  snapshot, `sp.` and genus-only names dropped); it knows no synonyms or reclassifications. Supply `[species_aliases]`.
- **The snapshot.** The relation is read from the concentration string (`>`, `>=` are lower bounds); a snapshot that
  keeps the relation in a separate field is unsupported. Only `>X` is censored here: `<X` and ranges count as values.
  A nested JSONL snapshot is assumed (one record per peptide with a list of activities).
- **Units and scales.** µM, nM, mM and µg/ml (with ASCII/Unicode aliases). Others (mg/L, %, µg/g) are dropped and counted.
  Scales: linear, log10 and pMIC = 6 − log10(µM); other bases need a code change.
- **Mass model.** Average masses. Against the mass DBAASP itself implies on 1,251 peptides our mass differs by a median
  0.097% (max 0.52%), so the ±0.1% window reads partly as a mass-model gap for molar-native bounds.
- **The null.** It permutes stored lists among the tested pairs and does not condition on species, length or mass. Above
  `--max-matrix-pairs` the null is computed per draw instead of from one n×n matrix (same numbers, slower; not benchmarked
  beyond the six inputs, all under 6,000 pairs).
- **Provenance.** The package does not record a git state; the JSON records input hashes, layout names and the version.

## Licence and data

MIT (`LICENSE`). **The licence is a default chosen when the package was written; the repository has no root licence
file, so confirm it before release.** The package contains no third-party data; run it against your own copies of the
benchmarks and of the DBAASP snapshot (the snapshot terms are in `data/raw/dbaasp/terms_*.txt` of the AMP-Discord repository).
