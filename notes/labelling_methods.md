# Labelling and parser validation — methods record

**Reference configuration:** `amp-discord-ref-2` (tag `config/ref-2`), supersedes `ref-1`.
**Ground truth status:** the only human-validated figures in this study are the hemolytic and cytotoxic audit bounds, 0.886 each (§6). Every other labelled figure is **model consensus**: three runs for the DRAMP parser comparison (§4) and three runs for the flip validation (§7c), with human adjudication of disagreements where any arise. It is reported as model consensus, never as human validation. One-axis sheets were halted as circular (§10). Out for labelling: the floor-validation sheet (§31, three model runs) and the hard-case sheet (§13, model runs with human adjudication of disagreements).

---

## 0. Lead: released benchmark labels that encode bounds as potencies (final structure; draft for the introduction)

**Abstract-level statement (draft).** In QMAP's released benchmark, **at least 23.8% of joined test-split labels (8,405 of 35,361) and at least 22.0% of all joined labels (13,528 of 61,416) encode DBAASP evidence that is only `>X` bounds as point potencies**; 99.3% equal the source bound after unit conversion. These are **conservative lower bounds**:
- The 1,313 labels that could not be joined on sequence are a non-neutral exclusion, and their bound-only rate is higher: 28.9% against 22.0%.
- Bracketing them, the true share lies between 21.6% and 23.7% for the full set and between 23.1% and 26.0% for the test splits.
- Joining them by DBAASP id where the only difference is QMAP's O/B encoding of DBAASP's X gives **22.2% and 23.9%**.
- Only **56 of the 62,729 released labels** remain unjoinable.

**The practice, and the measured instance.** AMP benchmarks routinely collapse the censored, condition-resolved records their sources keep into one label per peptide and target, each by its own documented rule:
- QMAP treats definite bounds as measurements and averages;
- ~~GRAMPA drops `>X` values and takes a geometric mean;~~ **corrected 2026-12-12:** GRAMPA's scraper stores `>X` as X and its table carries the bounds as values; it takes a geometric mean (§1d);
- AMPBench-MT keeps exact values only;
- PathoMIC takes medians across conditions;
- BATTLE-AMP binarises at fixed thresholds (§30).

QMAP states its rule plainly: "all definite bounds were treated as measurements". What follows measures the consequence of a stated, documented choice on a released artefact. It is not the exposure of a concealed error, and not a critique of one group. QMAP is the instance we can measure, because it releases its labels. **Corrected 2026-12-12:** it is not the only one: GRAMPA's table, the EC-SA collection and AMPBench-MT's released table are measurable too, and each carries bounds as values (§1d).

**Why this leads.** The measurement needs no organism resolver, no attachment of a label to an organism, no Type A definition, no conflict engine and no human validation. Anyone can reproduce it from two published datasets: QMAP's released labels and DBAASP.

**Not claimed as new.** Ventura (2026, *Biomolecules* 16:1445) states in print that pooling condition-specific values can create "labels that appear uniform while describing biologically different experiments", that censored results "should not be converted to an arbitrary point value without sensitivity analysis", and that "There is no universal inactive peptide". It is "a critical narrative, not a systematic review", with no audit, rates or counts. Those concepts are Ventura's. **This study's contribution is the measurement**, and every novelty claim here is a count.

**Standing rule.** Every figure states its population, denominator and join key. Every absence is qualified: *in these three databases, at these snapshot dates, as our parser extracts them*.

### 1. A released benchmark's test labels encode bound-only evidence as point potencies

> *Population:* QMAP's complete released MIC label set (`huggingface.co/datasets/anthol42/qmap_benchmark_2025`, the link in its data-availability statement), **62,729** peptide × species labels, built from DBAASP v3 with every MIC converted to µM (`qmap_label_audit.py`). *Join key:* DBAASP numeric id, sequence checked, species on canonical name, against our DBAASP snapshot (V4, August 2026). *Joined:* **61,416, 97.9% of the released set**. *Test splits:* the five overlapping splits hold 36,443 labels, 35,361 joined.

**In QMAP's test splits, 8,405 of 35,361 joined labels (23.8%) rest on DBAASP evidence that is only `>X` bounds.** 8,327 of the 8,405 equal one of those source bounds within 5% after molecular-weight conversion to µM. Each split carries between 21.2% and 24.0% (bound-only labels over all labels in the split: 2,608 / 12,282; 2,994 / 13,498; 2,788 / 12,479; 3,147 / 13,485; 2,914 / 12,163). Test labels come first because test-split contamination invalidates a reported metric, while training contamination only degrades a model.

Across the whole set, **13,528 of 61,416 joined labels (22.0%) are bound-only.** A further 1,928 average a value with a bound at or above it.

**How the labels encode the bound:**

| Bound-only labels | All (13,528) | Test splits (8,405) |
|---|---|---|
| label equals one of our bounds within 5% | **13,432 (99.3%)** | **8,327 (99.1%)** |
| label within 2-fold of a bound | 19 | 17 |
| label more than 2-fold from every bound | 0 | 0 |
| not convertible (non-standard residue or unit) | 77 | 61 |

The released label *is* the bound. DBAASP peptide 14 against *S. mutans* reads `>100 µM` and is labelled 100. Peptide 15 against *S. aureus* reads `>400 µg/ml` and is labelled 132 µM, the same bound converted. "No inhibition up to X" is released as "inhibits at X". This rests on 99.3% of the distribution, not on one example.

**Where the bound becomes a point, and whose code does it.** QMAP's label
pipeline was read in full (`github.com/anthol42/QMAP`, `data/dbaasp/`, commit
`76f251a`, still the head of `main` on 2026-12-12) and then *replayed*: QMAP's own
`Peptide` and `Target` classes and its consensus code, run on the raw DBAASP rows
of our hashed snapshot, for the 13,528 labels above. The vendored `dbaasp`
package is kept unchanged at `../AMP-Discord-ext/qmap_dbaasp` with SHA-256s.

*What a raw activity row carries.* `concentration` (a string, with the relation
inside it: `>256`, `4.5±1.5`, `16-128`; **there is no separate relation field**),
`unit`, `activityMeasureValue`, `note`, `reference`, `targetSpecies`, and **a
separate numeric `activity`**. That field is in µg/ml and carries no relation.
Over the pooled rows of the bound-only labels, every one a `>` row, it equals the
row's own concentration to 10⁻⁶ on 99.97% of the
6,887 µg/ml rows, and equals concentration × MW / 1000 within 5% on
99.92% of the 8,841 µM rows. DBAASP's own normalised value is therefore
already a plain number for a `>X` row. QMAP does not read it.

*Where the conversion happens.* In QMAP's `TargetBase.convert_to_micromolar`,
applied only when the unit string is exactly `µg/ml`, as `1e3 × value / MW`
rounded to 3 significant figures. The molecular weight is QMAP's own: integer
residue masses minus 18 each, plus 18 for water, acetyl +42, amide −1
(`compute_peptide_weight`) for sequences without an `X`, and RDKit's `MolWt` of
the record's SMILES for sequences with one. It is neither DBAASP's weight nor the
raw `activity` field. A µM row is not touched. The 15,808 pooled rows behind
the bound-only labels carry two units only: µM (8,921, unchanged) and µg/ml
(6,887, converted).

*Where the relation is lost.* `parse_activity` keeps it, returning `[X, inf)` for
`>X`. `build_dataset.py` then pools, per peptide and species key (the first two
words of the target name), each row's finite *minimum* into one list and its
finite *maximum* into another. A `>X` row has a finite minimum X and an infinite
maximum, so it contributes X and nothing else, and the consensus (an IQR-filtered
mean) of a lone bound is X. A comment there says the code keeps "all defined
bounds (not <, >, or nan)"; the code keeps the finite side of a `>`. That is
recorded as an observation about the code and not as a claim about intent.
`activity_parser`, which would map `[X, inf)` to 8X, is defined in
`dbaasp/utils.py` and called nowhere.

**So the unit conversion and the bound-to-point step are both QMAP's own code.**
DBAASP's normalised field also lacks the relation, but QMAP does not use it.

*The replay reproduces the released label exactly* (relative difference < 10⁻⁹) for
**13,522 of 13,528** bound-only labels (99.96%) and
8,399 of 8,405 in the test splits (99.93%): µM-native
7,468 of 7,468, µg/ml-native 6,036 of 6,042. **All six that differ
are one peptide**, `DBAASPN_21686`: an X-containing sequence, `>128 µg/ml` against six
species, released 222 and replayed 216 (2.7% apart). Its weight
comes from SMILES; a different SMILES-derived weight between QMAP's pull and our
V4 snapshot would explain it, and cannot be checked without v3. Two limits. The
snapshot is DBAASP V4 and QMAP's pull is earlier, so exactness is also a measure
of drift, which comes out nil here. And the replay skips QMAP's `classify_genus`
filter, which needs an NCBI taxonomy download, because a released label exists
only for a species that already passed it and every row sharing a species key
shares a genus.

**Twenty records, side by side.** A seeded draw (seed 20261212) of
10 µg/ml-native and 10 µM-native bound-only test labels. *MW ours* is our
average-mass weight, blank where our function cannot compute one (sequences with
`X`); *MW QMAP* is QMAP's own; the arithmetic is QMAP's.

| # | DBAASP id | species key | raw `concentration` | raw `unit` | raw `activity` | rows | seq (len) | MW ours | MW QMAP | QMAP arithmetic | replayed | released |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | DBAASPS_4044 | Escherichia coli | >256 | µg/ml | 256 | 1 | VVAKKFFVLVKG.. (20) | 2099.63 | 2097 | 1e3×256/2097 -> 122 | 122 | 122 |
| 2 | DBAASPR_4224 | Bacillus cereus | >100 | µg/ml | 100 | 1 | GLFKVLGSVAKH.. (25) | 2637.25 | 2615 | 1e3×100/2615 -> 38.2 | 38.2 | 38.2 |
| 3 | DBAASPR_4123 | Proteus mirabilis | >200 | µg/ml | 200 | 1 | GLLDSIKGMAIS.. (33) | 3348.04 | 3344 | 1e3×200/3344 -> 59.8 | 59.8 | 59.8 |
| 4 | DBAASPR_1261 | Escherichia coli | >100 | µg/ml | 100 | 1 | GLFDIVKKIAGH.. (17) | 1769.12 | 1748 | 1e3×100/1748 -> 57.2 | 57.2 | 57.2 |
| 5 | DBAASPS_21969 | Enterococcus faecalis | >256 | µg/ml | 256 | 1 | FSLAPYAPAPVN.. (27) | 2779.45 | 2776 | 1e3×256/2776 -> 92.2 | 92.2 | 92.2 |
| 6 | DBAASPR_21724 | Staphylococcus epidermidis | >128 | µg/ml | 128 | 1 | GWWKRVFKPVER.. (46) | 5024.77 | 5019 | 1e3×128/5019 -> 25.5 | 25.5 | 25.5 |
| 7 | DBAASPS_2446 | Micrococcus luteus | >200 | µg/ml | 200 | 1 | DAACAAHCLWR (11) | 1216.4 | 1196 | 1e3×200/1196 -> 167 | 167 | 167 |
| 8 | DBAASPS_15608 | Staphylococcus epidermidis | >1024 | µg/ml | 1024 | 1 | GWLRDFGKRIER.. (40) | 4340.91 | 4336 | 1e3×1024/4336 -> 236 | 236 | 236 |
| 9 | DBAASPS_13767 | Klebsiella pneumoniae | >32 | µg/ml | 32 | 1 | GLXDVIKKVASV.. (16) | nan | 1692.08 | 1e3×32/1692.08 -> 18.9 | 18.9 | 18.9 |
| 10 | DBAASPS_22724 | Escherichia coli | >128 | µg/ml | 128 | 1 | FLPKIAGKIAKKL (13) | 1426.85 | 1425 | 1e3×128/1425 -> 89.8 | 89.8 | 89.8 |
| 11 | DBAASPS_23558 | Streptococcus pneumoniae | >64 | µM | 32.681 | 1 | XX (2) | nan | 492.628 | no conversion -> 64 | 64 | 64 |
| 12 | DBAASPS_1030 | Pseudomonas aeruginosa | >122 | µM | 229.547 | 1 | KLALKLALKALK.. (18) | 1877.47 | 1856 | no conversion -> 122 | 122 | 122 |
| 13 | DBAASPS_5018 | Proteus mirabilis | >128 | µM | 204.296 | 1 | HFLGKLVNLAKKIL (14) | 1594.02 | 1573 | no conversion -> 128 | 128 | 128 |
| 14 | DBAASPS_7276 | Pseudomonas aeruginosa | >100 | µM | 249.402 | 1 | GVVDILAGAAKD.. (25) | 2491.97 | 2470 | no conversion -> 100 | 100 | 100 |
| 15 | DBAASPS_17652 | Klebsiella pneumoniae | >=512 | µM | 483.912 | 1 | GAAKRAKTAA (10) | 944.102 | 924 | no conversion -> 512 | 512 | 512 |
| 16 | DBAASPS_23203 | Enterococcus faecium | >512 | µM | 1204.66 | 1 | GFMDTAKNVAKN.. (22) | 2348.79 | 2346 | no conversion -> 512 | 512 | 512 |
| 17 | DBAASPS_12249 | Xanthomonas arboricola | >50 | µM | 36.2905 | 1 | YGIHTH (6) | 726.79 | 707 | no conversion -> 50 | 50 | 50 |
| 18 | DBAASPS_24016 | Prevotella copri | >50 | µM | 232.733 | 1 | HRVNNAFLFSIR.. (40) | 4650.59 | 4645 | no conversion -> 50 | 50 | 50 |
| 19 | DBAASPR_18603 | Citrobacter freundii | >113 | µM | 510.577 | 1 | QPECCQEGGICH.. (41) | 4516.26 | 4511 | no conversion -> 113 | 113 | 113 |
| 20 | DBAASPS_15121 | Staphylococcus aureus | >128 | µM | 310.778 | 1 | FLGEWLFVTRKA.. (20) | 2423.9 | 2421 | no conversion -> 128 | 128 | 128 |

All twenty are single-row labels and all twenty replay to the released value.
Our molecular weight differs from QMAP's by up to 2.8% among the 18 rows where
both exist (row 17, 6 residues: 726.79 against 707), which is why the
tolerance below has to be stated. Two rows (9 and 11) contain an `X`, so our
function returns nothing and QMAP's SMILES-derived weight is used.

**What the 99% match is worth.** The match is a tolerance test and needs a null.
*Statistic and tolerance:* a label matches when |label / x − 1| ≤ **0.05** for some
candidate x, the candidates being each of the peptide's bounds converted to µM
with our average-mass weight, and their mean (`qmap_label_audit.py`, recomputed
here and reproduced to its committed counts, 13,432 / 13,528 and
8,327 / 8,405). *Null:* the released labels are permuted among peptides of the
same native unit, so each label is tested against a different peptide's bounds
and weight; 2,000 draws, seed 20261212.

| | observed | null mean [2.5, 97.5 percentile] | null max | draws ≥ observed |
|---|---|---|---|---|
| all bound-only (13,528) | 99.29% | 7.69% [7.27%, 8.12%] | 8.43% | 0 of 2,000 |
| test splits (8,405) | **99.07%** | 7.00% [6.47%, 7.52%] | 8.08% | 0 of 2,000 |
| test, µM-native (4,424) | 100.0% | 10.22% | 11.75% | |
| test, µg/ml-native (3,968) | 98.03% | 3.36% | 4.31% | |

*A second null, for the molecular weight* (the free parameter in the doubling-series argument): the
weights are permuted among the µg/ml-native peptides instead of the labels (3,907
test labels with a computable weight). The chance rate is 6.40% (max
7.81%) against an observed 99.56%.

*The doubling-series figure.* If ceilings form a doubling series and the weight is
free, a chance match at ±5% falls on 2·log₂(1.05) = 14.08% of the log axis.
That is the right baseline for a test that asks only whether a label sits on a
doubling ceiling for some weight. This test asks the peptide's own bounds and
weight, so its permutation null is lower, 7% overall and 10% for
µM-native, whose labels crowd onto a few shared ceilings (100, 50, 128, 64).

*The exact replay is the stronger statement, and the 5% test understates it.* The
tolerance exists because our molecular weight (average masses) is not QMAP's
(integer masses) and our function cannot weigh the 77 sequences containing an `X`.
QMAP's own formula reproduces the label to three significant figures. Its null,
permuting labels within unit, gives exact agreement in 10.3% of µM-native
(max 11.3%; they share ceilings) and 0.22% of µg/ml-native (max
0.45%), against observed 100% and 99.9%.

**The bound-derived labels are sharply concentrated, and the concentration follows the unit** (`qmap_label_values.py`).

> *Population:* the joined labels of this section, split into **bound-derived** (the 13,528 / 8,405 `pure_bound` labels) and **value-derived** (47,380 / 26,670 labels with at least one measured value row: `values_only`, `coexisting`, `bound_and_higher_values`). *Excluded:* `no_mic_row` and unjoined labels. *Value:* QMAP's released consensus label in µM to 4 significant figures. *Unit:* the original DBAASP unit of the rows behind the label.

| Test-split labels | n | top 5 values | top 10 values | distinct | effective values |
|---|---|---|---|---|---|
| bound-derived, µM-native | 4,424 | **60.2%** | 73.6% | 179 | 24 |
| value-derived, µM-native | 14,514 | 21.2% | 33.7% | 1,772 | 210 |
| bound-derived, µg/ml-native | 3,968 | 4.3% | 7.6% | 821 | 535 |
| value-derived, µg/ml-native | 11,652 | 1.2% | 2.2% | 3,614 | 2,285 |

*(Effective values = exp of the Shannon entropy: the number of equally frequent values that would be as spread out. The same table for the whole joined set is in the artefact, and no share there differs from the one above it by more than 4 points.)*

**µM-native bounds pile onto round ceilings; converted µg/ml bounds scatter**, exactly as a molecular-weight conversion predicts. The top five µM-native bound-derived test labels are 100 (825), 50 (688), 128 (526), 64 (425) and 512 (199) — assay ceilings. The top five µg/ml-native ones are 119, 114, 122, 105 and 123 µM, with 39 to 30 labels each: the same handful of ceilings smeared across peptide masses. Reading the bounds in their **native** unit before conversion confirms the single convention behind both: of 9,653 test-split source bounds, 61.6% are one of five numbers (128, 100, 64, 50, 200) and 77.5% one of ten, with 22 effective values, and this holds separately for µM-native (61.0%) and µg/ml-native (72.7%) bounds.

Because top-k is chosen per group, the comparison is repeated against a **fixed set of round ceilings** (the two-fold series 16–1024 and the decimal series 10–1000), fixed in advance rather than read off either distribution:

| Test splits, share of labels on the fixed ceiling set | bound-derived | value-derived | difference (95% CI) |
|---|---|---|---|
| µM-native | **75.7%** | 22.1% | **+53.5 pp [+52.1, +54.9]** |
| µg/ml-native | 2.2% | 0.9% | +1.3 pp [+0.8, +1.8] |
| either unit | 40.9% | 12.5% | +28.4 pp [+27.3, +29.5] |

**Pooling control.** QMAP's label is the mean of the rows it pooled, so a value-derived label backed by several rows is scattered by averaging alone. Restricting both sides to labels backed by exactly one DBAASP MIC row leaves the gap: µM-native, 75.6% against 25.7%, **+49.9 pp [+48.3, +51.4]**.

**What this licenses, and what it does not.** On the µM-native portion of the test splits — 4,424 of the 35,361 joined test labels — three quarters of the bound-derived labels sit on sixteen round numbers, against a fifth of the value-derived ones. On that portion, a model is partly rewarded for predicting the ceiling convention of the assay rather than the potency of the peptide. It does **not** license the claim for the test set as a whole: the µg/ml-native bounds, 3,968 test labels, are no more concentrated than value-derived labels in the same unit (2.2% against 0.9%), because the conversion by molecular weight spreads one ceiling over many values. Those labels are still bound-derived, and still wrong in the same way; they are simply not *predictable* as a convention. The harm has two distinct forms, and only one of them is a concentration.

**The drift bound is a result, not a caveat.** QMAP built its labels from DBAASP v3; we compare against V4. The argument has four steps:
1. A label derived from a value that existed in v3 and later changed or disappeared would not equal our V4 bound, except by coincidence.
2. 13,432 of the 13,528 bound-only labels (99.3%) equal one of our bounds within 5%. Those labels were derived from the bound, not from a value lost to drift.
3. Drift can therefore account for at most the remainder, **96 labels: 0.71%** of the 13,528 (19 within 2-fold, 77 not convertible). Record-level drift indicators, a changed sequence (1,313) or a vanished MIC row (508), touch 2.9% of the whole label set, and neither can turn a value into an equal bound.
4. DBAASP V4's stated policy points the same way: values "are not inferred, averaged … or converted", and inactive observations are retained.

The snapshot objection is therefore answered, not merely acknowledged: **at least 99.3% of these labels are bounds released as potencies, whatever the difference between v3 and V4.**

**What the drift test cannot see, and its bound.** The 0.71% applies inside the join only. A label outside the join can appear in neither number. Because the audit starts from QMAP's released label set, nothing is invisible: every released label is either joined or counted as not joined. No QMAP peptide is missing from V4 entirely (0). The residual is **1,821 labels (2.9%)**: 1,313 whose sequence differs in V4, and 508 joined labels whose species has no MIC row in V4. That 2.9% is the bound on what the join cannot speak to, and it is measured rather than assumed:
- *Bracketed.* If every one of the 1,313 unjoined labels were bound-only, or none were, the complete-set share would lie between 21.6% and 23.7%, and the test-split share between 23.1% and 26.0%.
- *Measured.* 1,257 of the 1,313 differ from our sequence only where QMAP writes ornithine (O) or diaminobutyric acid (B) and DBAASP writes X. They are the same peptide, encoded differently, so they can be joined safely by DBAASP id. **Among them, 363 of 1,257 (28.9%) are bound-only, 310 of 1,036 (29.9%) in the test splits**: higher than in the joined set. Including them gives 13,891 of 62,673 (22.2%) overall and **8,715 of 36,397 (23.9%)** in the test splits. Only 56 labels stay unjoinable (52 because the sequence length changed).

**Are the unjoined labels a neutral exclusion?** No. They differ systematically from the joined labels (`qmap_unjoined.py`):

| Feature | Unjoined (1,313) | Joined (61,416) |
|---|---|---|
| contain a non-standard residue | 1,273 (97.0%) | 824 (1.3%) |
| contain lowercase residues | 840 (64.0%) | — |
| carry intrachain bonds | 774 (58.9%) | 10,032 (16.3%) |
| carry a terminal modification | 389 (29.6%) | 30,833 (50.2%) |
| sit in a test split | 1,082 (82.4%) | 35,361 (57.6%) |
| median length | 11 | 17 |

They are short, non-canonical, often cyclic peptides, concentrated in the test splits. The selection runs *against* the finding: their bound-only share is higher. So excluding them makes **22.0% and 23.8% conservative lower bounds**, not inflated figures.

No model is trained; the released-artefact route made the ablation unnecessary. What the other documented rules do to these records is in §30.

> **SUPERSEDED 2026-12-12; held, not deleted.** The "opposite treatment" below rested on "GRAMPA drops them", which was read from a notebook and not from GRAMPA's table. GRAMPA's scraper, raw data and released table show the reverse: 4,643 of 4,653 pure-bound pairs in `grampa.csv` carry the bound (99.8%; null 5.4%), so the two benchmarks converge on turning `>X` into X (§1d). The 16,053 below is our snapshot's count of pure-bound pairs, **not** a count of pairs leaving GRAMPA. The text is kept for the record pending a decision on rewriting this paragraph as convergence.

**Divergence: two released benchmarks treat the same data class in opposite ways.** QMAP and GRAMPA both draw on DBAASP. GRAMPA's MIC data spans APD, DBAASP, DRAMP, YADAMP and DADP, as AMPBench-MT describes its "Witten-derived exports". Faced with the same class of record, a `>X` bound with no value beside it, they do opposite things, each consistent with its own documented rule:
- **QMAP encodes them as point potencies.** 13,528 bound-only labels in its release, 99.3% equal to a source bound (above).
- **GRAMPA drops them.** Its published notebook parses each concentration with `float()`, which fails on `>X`, so the row is discarded. Applied to our DBAASP snapshot, that rule removes all **16,053** pure-bound peptide–species pairs (§30).

*What is and is not compared.* The populations differ: QMAP's figure counts labels in its released artefact, while GRAMPA's counts peptide–species pairs in our snapshot under its documented rule. GRAMPA's own data table (`grampa.csv`, read by the notebook) is not in its repository, so its release cannot be audited the same way. The counts are therefore not directly comparable, and no comparison of magnitudes is made. **The finding is the divergence in treatment.** One benchmark turns measured inactivity into potency; the other deletes it. Both are documented and both are consistent with their own rules. AMPBench-MT (exact values only), PathoMIC (median across conditions) and BATTLE-AMP (thresholds) add three further, different conventions (§30).

This is the strongest available evidence that no convention exists for this data class. That is what makes measuring the consequence worthwhile rather than pedantic: a downstream user cannot know how a benchmark treated inactivity without reading its code.

### 1b. The measured effect of those labels on a published metric

> *Method:* QMAP's own leaderboard baseline, re-run locally. `Linear`
> (`eval_prev_works/Linear/main.py` at QMAP commit 76f251a, MIT) fits ordinary
> least squares on mean-pooled ESM2-650M embeddings for *E. coli*, once per
> test split, on the training labels its own `get_train_mask` allows.
> `qmap_linear_rerun.py` runs that code path on our hashed copies of QMAP's
> released data and keeps the per-label predictions QMAP's run discards;
> `qmap_metric_effect.py` scores each split with and without the bound-derived
> labels. *Population:* the five test splits' *E. coli* labels, QMAP's filters,
> n = 971, 1158, 1082, 1100, 1127. *Bound-derived:* 174, 244, 212, 228, 241
> labels per split, classified by the same rule as §1.
>
> *Why this baseline:* it is the only leaderboard method with **no random state**
> — frozen embeddings and a closed-form fit — so a change in the metric cannot
> be training noise. No method in `eval_prev_works/` ships trained weights; the
> only pretrained weights any of them use are public (ESM2-650M, ProtBert).

**Two E. coli populations, and which one each figure uses.** QMAP's five split
files hold **11,442** E. coli labels, 11,170 of them joined to our snapshot, of
which **2,043 (18.3%)** are bound-derived (per split 16.9–20.6%). The `Linear`
baseline does not score all of them: QMAP's own filter chain (canonical
residues, L-amino acids only, no terminal modification, length ≤ 100) leaves
**5,438**, of which **1,099 (20.2%)** are bound-derived (per split 17.9–21.4%).
Every figure in this section uses the second population, because it is the one
the published metric is computed on; the earlier per-split counts of 353–473
were the first. Nothing is lost to the metadata join: all 5,438 scored labels
carry a class, 4 lack unit or mass metadata, and the 1,099 bound-derived ones
divide into 486 µM-native, 607 µg/ml-native and 6 mixed. The decomposition below
therefore runs on the complete scored population, not a subset.

**E. coli is less contaminated than the benchmark as a whole, so this section is
conservative.** Across all species the test-split rate is 23.8% (per split
21.5–24.2%); E. coli is 20.2% of the scored labels and 18.3% unfiltered — about
3.6 and 5.5 points below. Whatever the bound-derived labels contribute here, the
contribution on the full benchmark is unlikely to be smaller for that reason.

**The re-run reproduces the published row exactly**, before anything is removed:
all five test-set sizes match, and Pearson agrees with
`Linear/results/full.csv` to within 1.6 × 10⁻⁵ on every split. So the numbers
below are differences within QMAP's published setting, not a near-miss
reimplementation.

**What the reported correlation is made of.** Three raw correlations would not
carry a claim: both subsets have compressed label variance, so both are
attenuated by construction, and a pooled value above both is what any
mean-difference split produces. The quantities below are computed on the pooled
test labels (`qmap_metric_decomposition.py`); per-split values and intervals are
in the artefact.

*The two groups, with their spreads* (log₁₀ MIC in µM, QMAP's target — its
`compute_metrics` defaults to `log=True`):

| | n | label mean | label SD | prediction mean | Pearson |
|---|---|---|---|---|---|
| bound-derived | 1,099 | 1.985 | **0.482** | 1.572 | 0.3003 |
| value-derived | 4,339 | 0.949 | **0.810** | 1.124 | 0.2988 |

The bound-derived mean sits **1.28 SD above the value-derived mean**, measured in
that group's own SD, and the bound-derived group's spread is only 60% of it.
**The two subsets' own correlations are 0.3003 and 0.2988 — indistinguishable.** The
earlier reading, which contrasted 0.2947 with 0.3087 as per-split means, was
inside noise and is withdrawn.

*Covariance decomposition.* cov(prediction, label) splits exactly into a
within-group and a between-group term (residual 6e-17):

| | value | share |
|---|---|---|
| total | 0.2634 | |
| within groups | 0.1886 | 71.6% |
| **between groups** | **0.0748** | **28.4%** (bootstrap 95% CI 24.9–32.2%) |

**About 28% of the reported association comes from separating the two
populations rather than from ranking within either** (per split 23.6–33.0%).

*Partial correlation.* Controlling for the binary bound-derived indicator,
Pearson falls from the published **0.3607** to **0.295** (95% CI 0.271–0.319;
mean over splits 0.303). **That drop, 0.3607 → 0.295, is the one
interpretable figure for this result.** The model also partly predicts censoring
status itself: corr(prediction, bound-derived indicator) = **+0.208**.

**The log transform makes a censored µg/ml label learnable, and it is learned —
but not only there.** On a log₁₀ target a label from a fixed bound of X µg/ml is
3 + log₁₀X − log₁₀MW, additively separable, with a term that is a function of
sequence mass alone. Testing it:

| Subset | corr(prediction, −log₁₀ MW) | n |
|---|---|---|
| µg/ml-native, bound-derived | +0.453 [0.387, 0.514] | 607 |
| µg/ml-native, value-derived (control) | +0.387 [0.349, 0.425] | 1,938 |
| µM-native, bound-derived (control: no MW term) | +0.433 [0.358, 0.503] | 486 |
| µM-native, value-derived (control) | +0.381 [0.345, 0.416] | 2,271 |

**The mechanism is real but it is not specific**, and the claim is stated at that
strength. The model tracks −log₁₀MW at 0.38–0.45 in *every* group, including
µM-native labels where no MW term enters the label at all, so the µg/ml
bound-derived group is not distinguishable from its controls on this measure.
What the model has learned is that smaller peptides are reported as more potent;
that is not an artefact of censoring.

**Where it does bite, and it is a class of labels rather than one cell.**
Condition on a single native ceiling, keeping only labels whose every pooled
bound is that ceiling. The label is then 3 + log₁₀X − log₁₀MW exactly: a
deterministic function of sequence mass, carrying **no information about potency
whatsoever**. The four most common µg/ml ceilings, which between them cover
442 of the 607 µg/ml-native bound-derived test labels:

| Ceiling | n | r(prediction, log₁₀ label) | 95% CI | r(prediction, −log₁₀MW) |
|---|---|---|---|---|
| >128 µg/ml | 183 | **+0.473** | [0.352, 0.578] | +0.473 |
| >256 µg/ml | 143 | +0.299 | [0.142, 0.441] | +0.295 |
| >200 µg/ml | 71 | +0.551 | [0.365, 0.695] | +0.551 |
| >100 µg/ml | 45 | +0.306 | [0.013, 0.550] | +0.305 |

Every interval excludes zero, and in each row the correlation against the label
and the correlation against −log₁₀MW agree (identically in three of four; 0.299
against 0.295 in the other), as the identity requires. **On the >128 µg/ml
labels the baseline's correlation is at least as high as its headline figure on
the whole test split** — 0.473 with interval [0.352, 0.578] against 0.3607, which that
interval contains. No claim of being *higher* is made and no test is run for
separation at n = 183.

**One number for the four ceilings, and the right way to form it.** The
correlations above are each computed *within* a single ceiling, so they can be
combined without reintroducing the between-group inflation this section is
about — but a correlation pooled *across* ceilings cannot, because the ceilings
have different means, so no such pooled figure is reported. Combining the four
by Fisher z, weighted by n − 3 (the reciprocal of the variance of z):

**r = 0.4173, 95% CI [0.3363, 0.4922]**, over 442 labels.

The raw n-weighted mean of the four correlations is 0.4122; the Fisher-z form is
preferred because z, not r, is the quantity with constant variance. Both are
reported so the difference is visible.

**The identity is verified, not merely derived.** In each of the four rows the
correlation against the label and the correlation against −log₁₀MW are computed
on the same labels (n identical in every row) and agree to within **0.0034**:
0.4730/0.4731, 0.2988/0.2955, 0.5514/0.5510, 0.3056/0.3053. The residual is not
a failure of the identity but of our reconstruction of the mass: we recompute
molecular weight from the sequence with average residue masses
(`qmap_label_audit.mw`), whereas the label carries whatever conversion QMAP
applied, which it does not publish. So the agreement is as exact as our mass
estimate allows, and that limit is 0.0034 in correlation units.

**The µM control makes the point by vanishing.** Condition the same way on the
modal µM ceiling (>100 µM, 90 labels) and the correlation against the label is
**undefined: the label has zero variance.** With no molecular-weight term there
is literally nothing for a model to score against — while the same conditioning
in µg/ml leaves variance that is entirely mass. The correlation against
−log₁₀MW on that µM subset is still +0.305, which is the pervasive
mass-tracking of the previous paragraph, not an artefact of censoring.

**Scope of the mass mechanism, with each figure's population and counting
unit.** The mass identity is a property of *every* µg/ml-native bound-only label:
at a fixed ceiling X the label is 3 + log₁₀X − log₁₀MW. What was *measured* is
narrower, and the two are kept apart.

| | population, counting unit | n | share |
|---|---|---|---|
| bound-only test labels, all species | distinct labels, 35,361 joined | 8,405 | 23.8% |
| of which µM-native constants (no MW term) | | 4,424 | 12.5% of test labels; 52.6% of bound-only |
| of which µg/ml-native (affine in −log₁₀MW at a ceiling) | | 3,968 | 11.2%; 47.2% |
| *E. coli* labels the baseline is scored on | 5,438 label-split pairs = 3,288 distinct labels | | |
| bound-only | pairs (distinct 676) | 1,099 | 20.2% |
| µg/ml-native bound-only | pairs | 607 | 11.2% of scored; 55.2% of bound-only |
| **the four-ceiling set where the effect was measured** | pairs (distinct 262) | **442** | **8.1% of scored**; 72.8% of µg/ml-native |

**The mechanism was demonstrated on 442 *E. coli* label-split pairs (8.1% of the labels
that metric is scored on) and is available in principle for 3,968 test labels across
all species (11.2%); it was not measured outside *E. coli*.** It is not what makes
the labels contaminated (the bound-to-point step does that for every label,
above), and it is not the whole story: the bound-only test labels split almost
evenly between µM-native constants (52.6%), where no mass term exists and the
mechanism is the ceiling concentration measured in §1, and µg/ml-native (47.2%),
where the identity holds but its effect on a model's score was measured only on
the 442 pairs above.

*A ratio not to quote.* 607 or 442 over 35,361 (1.72% or 1.25%) divides an
*E. coli* count of label-split pairs by an all-species count of distinct labels.
The populations differ, and so does the counting unit: the five splits overlap,
so the same label is counted once per split in the *E. coli* figures (here
5,438 pairs are 3,288 labels) and once in the 35,361. The matched ratios are the ones
in the table, and they put the mechanism's reach nearer half of the censored
labels than a few percent.

**So the benchmark credits mass prediction as potency prediction on the labels in that set.** This also corrects §1: the µg/ml-native bound labels were described there as "equally wrong but not predictable", which holds on the raw scale, where molecular weight scatters a fixed ceiling across many values. On the log scale QMAP actually scores, a fixed ceiling is an affine function of mass, and is learnable.

**The removal view, for completeness.** Dropping the bound-derived labels from
the test set takes mean Pearson from 0.3607 to 0.3094, −0.0513 (−14.2%),
negative in every split, and below a null that removes the same number of labels
at random (2,000 draws, seed 20261122) in all five splits. RMSE barely moves
(0.982 → 0.996). This view is reported after the decomposition because the
removal changes the range as well as the label set.

**Why, and the part of it that is range restriction.** Bound-derived labels are
the inactive end of the benchmark: mean log₁₀ MIC 1.93–2.05 (about 100 µM)
against 0.89–1.06 for the rest. They are 20.2% of the *E. coli* test labels but
**60.5% of every label at or above 100 µM**. Removing them therefore shortens the
label range, and a shorter range lowers a correlation whatever the labels mean.
The removal was repeated against a comparison group of the same size and the
same log₁₀-magnitude profile drawn from value-derived labels, so the two sets
differ only in whether the label came from a bound or from a measurement:

| Mean over splits, matched removal | Pearson |
|---|---|
| remove the magnitude-matched bound-derived labels | 0.3402 |
| remove magnitude-matched value-derived labels | 0.3571 |

**About one third of the raw effect survives magnitude matching** (−0.017 of
−0.051). Bound removal costs more than matched value removal in all five splits,
decisively in two (every one of 2,000 draws; −0.037 and −0.027) and weakly in
three (74–78% of draws; −0.005 to −0.008); on Spearman it is 88–100%. The
conservative reading is therefore: **most of the drop is range restriction, and a
smaller bound-specific component is real but clear in only two of five splits.**

**What cannot be matched is the more serious finding.** In each split 37–62 of
the bound-derived labels, about a quarter, have **no value-derived label anywhere
at their magnitude**, so no matched comparison exists for them. The ceiling
region of this benchmark is largely constituted by bound-derived labels: one
cannot ask what the benchmark would look like without them at the top of the
range, because there is almost nothing else there. A model's apparent ability to
rank weak peptides is being scored, in the main, against recorded non-results.

**They also carry the apparent skill.** Refitting with the bound-derived labels
removed from the *training* set as well drops mean Pearson from 0.3607 to
**0.2617**. So the baseline's published performance depends on bound-derived
labels on both sides of the split, and a benchmark that excluded them would
report a markedly weaker state of the art.

**One observation on the release, not pursued.** For `AMP_regression_EC_SA` the published `full_es.csv` (the early-stopping variant) is numerically identical to `full.csv` across all five splits; whether the two runs were in fact the same cannot be determined from the release, and nothing here rests on it.

**Scope.** One species and one metric family; a second method is decomposed in §1c. `Linear` was chosen for
determinism, and it is the weakest of the three leaderboard entries
(Pearson 0.36 against 0.53 and 0.54), so the size of the effect on the stronger
neural methods is not measured here; those have no fixed seed, so the same
experiment on them needs repeated fits to separate the effect from training
variance. The direction, the exact reproduction and the nulls are the result;
the magnitude is specific to this baseline.

### 1c. The top leaderboard entry, and what the ranking rests on

> **Wording corrected 2026-12-13 (§36a).** "Top" is not well defined between the two neural methods: from the released results CSVs `Antimicrobial-Peptides` (Witten) is 0.5228 and `AMP_regression_EC_SA` (BERT-AmPEP60, Cai *et al.*) 0.5184, a gap smaller than the seed sd (0.0169) measured below; the repository README ranks the other way (Cai 0.52, Witten 0.51) because its Witten row does not match its own CSV.

> *Method:* `Antimicrobial-Peptides`, QMAP's top E. coli entry (published mean
> Pearson 0.5228 against `Linear`'s 0.3607): a one-hot sequence CNN trained for
> 5 epochs on the method's own APD/DADP/DBAASP/DRAMP/PEP_LIFE/YADAMP corpus
> (3,401 E. coli sequences after its own `'E. coli'` filter), excluded against
> each split by the same `get_train_mask`, evaluated with QMAP's
> `compute_metrics`. *It fixes no seed*, so each split was fitted **10** times
> under distinct seeds — 50 fits — and every quantity below carries its
> across-seed spread. *Environment:* Python 3.10.22, TensorFlow
> 2.11.1, numpy 1.22.0, Biopython 1.79, isolated from the pipeline venv
> (§34a records two substitutions the pins forced).

**Reproduction: the headline mean reproduces, one split does not.**

| | published | re-run mean | sd | range over seeds | published in range |
|---|---|---|---|---|---|
| mean over splits | **0.5228** | **0.5099** | 0.0169 | [0.4807, 0.5298] | **yes** |
| split 0 | 0.5214 | 0.5138 | 0.0233 | [0.4659, 0.5430] | yes |
| split 1 | 0.5514 | 0.5513 | 0.0192 | [0.5197, 0.5812] | yes |
| split 2 | 0.5737 | 0.5625 | 0.0266 | [0.4987, 0.5946] | yes |
| split 3 | 0.4859 | 0.4986 | 0.0213 | [0.4692, 0.5287] | yes |
| split 4 | 0.4813 | 0.4234 | 0.0301 | [0.3818, 0.4670] | **no** |

The published mean sits inside the spread of our seeds, and four of the five
splits reproduce within theirs. **Split 4 does not**: its published 0.4813 is
above our highest of 10 seeds (0.4670), by 0.014. We cannot say why from the
release — the published run reports no seed, and our environment differs in two
pins it forced (§34a) — so it is recorded as a partial reproduction rather than
explained. The conclusions below do not rest on split 4: the decomposition is
stable across seeds (sd 0.0099 on the between-group share) and is computed
on our own fits throughout.

**The top-two ordering, from QMAP's own published numbers.** Both neural entries
are scored on the same five splits, so the quantity that bears on "does the
benchmark order them" is the *paired* per-split gap, not either entry's marginal
spread. From `eval_prev_works/*/results/full.csv` (*E. coli*, Pearson),
`Antimicrobial-Peptides` minus `AMP_regression_EC_SA`:

| split | 0 | 1 | 2 | 3 | 4 | mean | sd |
|---|---|---|---|---|---|---|---|
| paired gap | -0.0427 | +0.0427 | +0.0139 | +0.0152 | -0.0073 | +0.0044 | 0.0318 |

The gap is negative in 2 of the 5 splits and positive in 3, so the order changes
twice between adjacent splits. **The paired sd across splits, 0.0318, is 7.3 times
the mean gap (0.00438).** Because that mean is taken over five splits, the
comparison that fits it is its standard error, 0.0142: the standard error is
3.2 times the gap, and the mean gap lies 0.31 standard errors from zero.
Both statements are descriptive; five overlapping splits do not support a
significance test and none is run. What the same table shows to be stable is the
other ordering: `Linear` is below both neural entries in all five splits.

*What QMAP reports.* The main text (Sci Rep 16:25387, read from the Europe PMC
full text on 2026-11-23; **the supplement was not read**) gives no training-seed
variance, interval or seed for any leaderboard figure. Its tool for performance
variability is the five test splits: Fig. 4 aggregates them as box plots. It
acknowledges seed sensitivity only for the *dataset-splitting* seed, and it
describes the gap between the two neural models as "modest" without quantifying
it. In the repository, `AMP_regression_EC_SA` is run once per split with
`train(0, …)`, so its published figure is a single seed-0 fit (`max_num_seed =
1`); `Antimicrobial-Peptides` seeds nothing in TensorFlow and its published
figure is likewise a single draw.

*A separate quantity, kept separate.* Re-running `Antimicrobial-Peptides` ten
times per split gives a seed-to-seed sd of 0.0169 in its mean Pearson over the
five splits. That is the training noise of **one** entry. It is not the evidence
for the ordering claim (the paired gap above is), and it is not a paired
quantity: `AMP_regression_EC_SA`'s seed variance is unmeasured (§1c limitation
below), so nothing here compares the two entries' training noise.

**So the claim is the weaker one, and is to be written as one.** The paper
already says the gap is modest, and its own five splits already show the order
changing. What this study adds is the *training-seed* component, which the paper
does not report, for one of the two entries. That confirms and quantifies a
caveat the paper makes qualitatively. It does not disclose something concealed,
and it is not independent of the paper's own data.

**The bound-derived contribution is similar in both methods, so it does not
reorder them.** Applying the §1b decomposition to each fit:

| | `Linear` (deterministic) | `Antimicrobial-Peptides` (mean ± sd over 10 seeds) |
|---|---|---|
| Pearson | 0.3607 | 0.5099 ± 0.0169 |
| between-group share of covariance | 28.4% | **25.6% ± 1.0** |
| partial r, controlling for the indicator | 0.2950 | 0.4516 ± 0.0174 |
| drop from r to partial r | 0.0657 | **0.0584 ± 0.0043** |
| corr(prediction, bound-derived indicator) | 0.2079 | 0.2648 ± 0.0117 |

**This is the result and it is the unexciting one: the contribution is of the
same size in the weakest and the strongest entry** — between-group share 26%
against 28%, a drop of 0.058 against 0.066. Because it is similar, it
does **not** differentially favour either method, and the published gap between
the top entries would plausibly survive removing the bound-derived labels from
the test set. What leaves the top ordering unestablished is the paired per-split
gap in QMAP's own numbers, not contamination. Both facts are reported; neither
was the one we expected.

**What this does and does not extend.** Two of the three E. coli MIC entries have
now been decomposed, at opposite ends of the leaderboard, and they agree. The
third, `AMP_regression_EC_SA` (0.5184), is not measured, and **cannot be on the
machine used here**: it fine-tunes ProtBert (about 420M parameters) with AdamW
at batch size 12 for 20 epochs, which holds weights, gradients and two moment
tensors, about 4 × 1.7 GB = 6.7 GB before activations, against 7.3 GB of RAM in
total. The same protocol and seed count (10 per split, 50 fits of roughly 6,000
optimizer steps each) needs a GPU, and was not attempted in a reduced form,
because a different protocol would not measure the same thing. So the ranking
argument rests on the paired per-split gap in the paper's own published numbers
and not on any measurement of ours; the one seed spread we did measure is for a
single entry and is not paired with the other's. The drop of 0.058 is 13 times the top-two gap, so
a *differential* effect would not have to be large to matter; it simply is not
present between the two methods measured.

### 1d. The same step in the benchmarks' own tables: GRAMPA, EC-SA, AMPBench-MT

*Written 2026-12-12. It supersedes the GRAMPA claim in the divergence paragraph above and in §30.*

Everything below applies the same test: for pairs where our DBAASP snapshot holds **only
bounds** (`pure_bound`), does the benchmark's own table carry the bound as a value? Matches
are within 5% (the audit's tolerance), each against a null that shuffles the stored values
among those pairs, and each with a control on pairs that have real values.

**GRAMPA does carry them, and the mechanism is in its scraper.** The earlier claim, that
`float()` fails on `>X` and drops the row, was read from a notebook and not from the table.
Witten & Witten's DBAASP scraper (`data/DBAASP.ipynb`, cell 3) reads the Activity cell with

```
value_string = re.search('[0-9]+\.?[0-9]*', tds[activity_index].string or '')
```

which returns the first number and discards the rest: `>128` becomes `128`, `<2` becomes
`2`, `16-128` becomes `16`. The relation never reaches the loader. Three levels confirm it.

| Level | Population | Pure-bound pairs holding the bound | Null (max) | Control, real values |
|---|---|---|---|---|
| Raw `DBAASP.data` (Witten, QMAP's vendored copy) | 5,263 pairs | **5,250 (99.75%)** | 5.8% (6.8%) | 99.1% |
| **`grampa.csv`**, the released table (51,345 rows) | 4,653 pairs | **4,643 (99.79%)** | 5.4% (6.4%) | 99.1% |
| EC-SA collection, `EC.csv` (4,042 rows) | 741 rows | **737 (99.5%)** | 6.0% (9.2%) | 77.5% |

`grampa.csv` is a regular 7,830,941-byte file in the repository (not an LFS pointer), its git
blob hash checked against the repository tree before use. In it, 4,958 rows sit on
DBAASP pure-bound pairs: **9.7% of the whole table and 12.9% of its
38,310 DBAASP-origin rows.** That is a lower bound: 8,910 DBAASP-origin rows
carry a species or id that did not map, and the test sees bounds only where DBAASP holds the
pair. The EC-SA row is the BERT-AmPEP60 training file (18.3% of it sits on a pure-bound pair).

**QMAP and GRAMPA therefore do not diverge; they converge.** Both turn `>X` into X, by
different mechanisms: QMAP's `build_dataset.py` pools each row's finite minimum, so a `>X`
row contributes X (§1, replayed exactly on 99.96% of its bound-only labels);
GRAMPA's scraper takes the first number of the cell. Neither states it as a rule about
bounds.

**AMPBench-MT carries them too, but not through its own documented rule.** Its release is
data tables only, with no construction code. *DBAASP as the only source is clean:* across
718 pairs where DBAASP holds values and bounds together, `n_exact_records` equals the number
of DBAASP *value* rows in 707 and the count that would include bounds in 1;
pairs where DBAASP holds only bounds contribute 5 rows, none of which holds the bound; the control on
real values agrees on 98.3%. *But* 5,319 of the 5,529 rows that sit on a DBAASP
pure-bound pair (**96.2%; 7.2% of all 73,656 rows**; null 8.4%, max 9.5%)
have the bound as their `pmic_median`. By DBAASP native unit: 2,695 µg/ml, 2,617 µM, 7 mixed.

The full source-tag breakdown, every combination on a DBAASP pure-bound pair, with a null
that shuffles the targets within the combination:

| Source tags | n | Target = bound | Rate | Null mean (max) |
|---|---|---|---|---|
| GRAMPA;DBAASP | 3,574 | 3,532 | 98.8% | 8.5% (max 9.8%) |
| EC-SA 2025 AMP regression collection | 743 | 734 | 98.8% | 9.2% (max 13.1%) |
| EC-SA 2025 AMP regression collection;GRAMPA;DBAASP | 698 | 682 | 97.7% | 9.8% (max 13.8%) |
| GRAMPA;DBAASP;DRAMP 3.0 | 157 | 153 | 97.5% | 14.9% (max 22.9%) |
| GRAMPA;DBAASP;YADAMP | 76 | 22 | 28.9% | 6.6% (max 17.1%) |
| EC-SA 2025 AMP regression collection;GRAMPA;DBAASP;DRAMP 3.0 | 45 | 45 | 100.0% | 20.4% (max 37.8%) |
| (blank) | 44 | 23 | 52.3% | 8.6% (max 25.0%) |
| GRAMPA;YADAMP | 23 | 4 | 17.4% | 1.9% (max 13.0%) |
| GRAMPA;DBAASP;DRAMP 3.0;YADAMP | 21 | 21 | 100.0% | 17.8% (max 47.6%) |
| GRAMPA;DRAMP 3.0 | 20 | 17 | 85.0% | 20.3% (max 45.0%) |
| *36 other combinations, each n < 20* | 128 | 86 | 67.2% | not computed |

Two readings of this table, both limited to what it shows. **A GRAMPA-only row cannot be
isolated:** the table holds 555 GRAMPA-only rows and **all 555 have no DBAASP pair at all**, so a
GRAMPA record whose origin is DBAASP is always tagged `GRAMPA;DBAASP`, and that tag reads
as GRAMPA's recorded origin and not as an independent DBAASP ingestion (which carries
5 such rows, 0 matching). The rate on the dual tag, 98.8% on n = 3,574, is therefore the
table's evidence about GRAMPA, and `grampa.csv` itself, above, is the direct one. And the
rate falls where other sources add exact values to the median (`GRAMPA;DBAASP;YADAMP`,
28.9%), as a median over several records would.

*Conditional test, as on QMAP.* Taking rows whose target is the bound, on one exact record
and one DBAASP bound row (622 rows): at >128 µg/ml (n = 92), `pmic_median` is an exact
affine function of log₁₀MW (slope 0.99977, r = 0.9999995); at >256, >250
and >32 (n = 30, 30, 19) the residual against the identity is about 10⁻⁶. At µM ceilings
(>128, >100, >64, >40; n = 68, 53, 40, 32) the target is a constant, SD 0.
Their "estimated molecular weight" reproduces our average-mass formula to about 10⁻⁶ in
pMIC. That is an inference from agreement, since there is no code to read.

**Not determinable from the release.** Whether AMPBench-MT's own pipeline retains the
bounds or inherits them from the GRAMPA and EC-SA tables it ingests (the second is the
parsimonious reading, given that its direct DBAASP path drops them). *PathoMIC:* its code
is a model-training repository (62 of 63 files read) with no construction step, no unit
conversion and no bound handling, consuming pre-built CSVs from a private path; the paper
says units "were converted to micromolar" and nothing about bounds. Its labels cannot be
scanned and its bound handling is undeterminable from the release. *Caveats:* the AMPBench-MT
table is the `Anoynoumous0501/AMPBench-MT-Review` copy (the official URL returns 401; the
copy's file list matches the paper's release table and the CSV matches its own checksum
list); our snapshot is DBAASP V4 against earlier vintages; every figure here is a lower
bound, because the test can see bounds only where DBAASP holds the pair.


### 1e. The leaderboard's own training corpus, and whether anything can check a bound

*(`amp_corpus_bound_check.py`, `inter_study_disagreement.py`; both stamped clean at their
commits. Two measurements, kept apart; the mass-mechanism claim of §4.4 depends on neither.)*

**Measurement 1 — `Antimicrobial-Peptides` trains on the artifact.** The corpus is built by the
method's own `load_df_from_dbs` + `get_bacterium_df('E. coli')` (a mean of log10 µM over every
record of a sequence, all databases): 3,401 rows from 6,956 records (DBAASP 4,046, DADP 1,249,
DRAMP 661, YADAMP 616, APD 384). Joined on (sequence, *E. coli*) to our V4 snapshot, 571 rows
(16.8%) sit on a DBAASP pure-bound pair (16.0–17.0% of each split's training set under QMAP's own
`get_train_mask`). Of the 498 of those whose records all come from DBAASP, **495 (99.4%) carry the
bound as the label** (within 5%; permutation null 7.1%, max 11.0%, 2,000 draws; per split
440/442, 388/389, 400/403, 377/379, 393/395). All 571 incl. mixed-source rows: 535 (93.7%); the
mixed-source subset alone 40/73 (54.8%), as expected from a mean over several databases. Record
level: 622 of 626 DBAASP records on those pairs store the bound. Both neural methods on QMAP's
leaderboard (this one and BERT-AmPEP60 through EC-SA, §1d) are therefore trained on data
carrying the artifact the labels they are scored on also carry. Scope: about one training row
in six; *E. coli* only.

**Measurement 2a — nothing can check most bounds (the headline).** Peptide–organism pairs where
DBAASP holds only `>X` rows: **15,845** (pair level, (sequence, species); the §30 anchor of
16,053 is unit-keyed and is reproduced by the same run). Of these, **15,794 (99.7%) have no
exact value anywhere in the three-database snapshot**; 51 have one in dbAMP (8) or DRAMP (43).
For nearly every affected record no true value exists to compare with. *Caveat:* dbAMP and DRAMP
are matched on the sequence as written and the canonical species, so a sequence written
differently there is missed; the 15,794 and the 99.7% are **upper bounds**. *Correction:* a first
run reported 14,381 of 14,433 (99.6%). That classified pairs on rows our weight could convert,
dropping 18,134 rows and reclassifying some pairs; the classification now uses all rows and the
denominator is 15,845. *Correction 2026-12-13 (§39a):* five of those 15,845 pairs were keyed on an empty sequence (multimer records) and join to nothing; the denominator is **15,840** and the count with no exact value anywhere **15,789 (99.68%)**. Every Measurement 2b count below moved the same way (950 -> 920, 765 -> 745, 185 -> 175, 2,446 -> 2,441, 616 -> 611, 545 -> 540); the corrected values are in the §39a table and in the artefacts.

**Measurement 2b — inter-study disagreement, NOT bound error.** Pairs with a bound and an exact
value from different studies (study = PMID, else title; both must resolve and differ): 950
qualify, 765 have a computable ratio. Exact value / bound: median 0.19, quartiles 0.06–0.52; 6.1%
exceed 2x, 3.7% exceed 4x, 1.3% exceed 10x; 84% lie below 1x. **This describes contradiction
between laboratories on pairs that qualify, and must not be read as the conservatism or error
of a bound.** The set is selected: a pair enters only if someone also measured it, so pairs where
every study found nothing, or where studies agree on a bound, are structurally excluded. The
producer and file were renamed from `bound_error_distribution` for that reason.

*Caveats closed:*
- **Unconvertible rows.** 18,134 of 124,107 rows (18,113 µg/ml, 21 no unit) have no molecular
  weight under our average-mass rule: every such sequence (3,046) contains a non-canonical or
  lower-case (D-form) residue. 185 of the 950 qualifying pairs (19.5%) are lost to this, all
  involving a µg/ml row. The exclusion therefore removes modified peptides; whether their ratios
  differ is **unresolved**.
- **Same-study pairs.** Characterised in the paragraph "Same-study pairs" below; the first-run summary
  here (median 0.25, 80% below 1x, n = 2,105 convertible) is unchanged.
- **Two-fold series. Corrected 2026-12-13: the first reading below was wrong.** The first run
  counted only exact powers of two (0.0625-8192) and found 49.6% of bounds on a rung against 50.4% of
  exact values, and this note concluded "no ladder". That test was too narrow: two-fold series that start
  at 100 (100, 50, 25, 12.5, 6.25, 3.12, 1.56, 0.78), or at 80 or 3, are not powers of two, and a
  power-of-two test misses them. (The first test was already in native units, so it was not scrambled
  by mixing converted µg/ml values; it was the rung set that was wrong.) Redone (`ladder_and_same_study.py`) over four two-fold families a*2^k, a in {1, 1.5625,
  1.25, 3}, 1% tolerance, split by NATIVE unit (the four families and the tolerance were fixed by me; the
  set is not exhaustive). Log-uniform baseline 0.1-1000 (2 dp): 10.4% on any family.

  | Rows | n | native: any family | native: pure powers of 2 | after conversion to µM: any family |
  |---|---|---|---|---|
  | bounds, µM-native | 13,013 | 85.4% | 43.5% | (unchanged) |
  | bounds, µg/ml-native | 12,349 | 86.5% | 56.4% | 11.9% (n = 9,231) |
  | exact values, µM-native | 46,698 | 74.4% | 46.4% | |
  | exact values, µg/ml-native | 44,970 | 81.6% | 54.9% | 11.8% (n = 31,163) |
  | bounds on pure-bound pairs, µM / µg/ml | 9,965 / 9,128 | 85.8% / 87.0% | | 11.5% (n = 7,291) |

  So the ladder exists: about 86% of bounds sit on a two-fold family in their native unit, against a
  10% baseline. For µg/ml-native bounds the structure is erased by the molecular-weight conversion
  (86.5% -> 11.9%, the baseline): **a consumer given the converted µM label can no longer recognise the
  value as a rung, which is the structure that marks a ceiling.** It belongs beside the mass finding of
  §4.4. Exact values are also on a ladder (74-82%), only modestly less than bounds, so ladder
  membership alone does not distinguish a bound from a measurement. This supports, but does not test,
  the two-fold floor ("`>128` implies the next rung, 256, was not reached"): that still assumes the
  series continues at 2x past the bound, which these data cannot show.

**Same-study pairs (2,446 pairs with a bound and an exact value, all from one study).** Measurement
type is not the confound: bound and value are both MIC in 2,438 of 2,446 (the other 8 are blank or
carry a percent-inhibition string parsed as a concentration). Fields differing between the compared
records (largest bound with a value of the same study): strain as written 46.0%, salt 20.3%, ionic
strength 14.0%, medium 6.6%, pH 3.4%, CFU 1.4%, unit 0.2%, measure 0.3%; none of the eight differ in
28.2% of pairs (689). Pairs are keyed on SEQUENCE, so 28.4% of the compared pairs come from two
different DBAASP entries sharing a sequence (18.9% differing in termini, unusual residues or synthesis).
The ratio (exact/bound) is 0.25 in every stratum: no recorded difference (n = 536, 79% below 1x), same
entry (n = 1,578, 73% below), different entry with different modifications (n = 386, 78%). The cleanest
test takes every bound/value combination equal on all eight fields: **616 pairs (25.2%), median 0.25,
quartiles 0.12-0.50, 88% below 1x, none above 2x**; 545 pairs with the notes equal too (median 0.25, 88%
below). Only 72 of the 616 (7 of the 545) have the bound and value in the same DBAASP entry; the rest
span two entries with one sequence, whose modifications were not examined for these combinations.
Result at this stage: not endpoint, medium or strain. **Superseded 2026-12-13, same day: the next
paragraph explains it.**

**Same-study pairs, resolved: the join key conflates molecules (`same_study_raw_read.py`).** The 616
fully matched pairs are matched on the eight recorded condition fields, not on the molecule: pairs are
keyed on SEQUENCE. Of the 616, 71 (11.5%) have both records in one DBAASP entry and 545 (88.5%) in two
entries. **In all 545 the two entries differ in at least one structure-bearing field** (a non-SMILES
field in all 545): SMILES 448, N-terminus 303, unusual residues 145, intra-chain bonds 135, C-terminus
110, synthesis type 12, monomers 5, inter-chain bonds 2 (not exclusive); the entry names differ in 314.
No DBAASP field distinguishes "failed to inhibit" from "highest concentration tested": across the 1,232
records the fields present are measure, concentration, unit, medium (1,220), CFU (1,070), note (295; strain
or isolate labels such as "MRSA", "Clinical isolate"), salt type (60), ionic strength (14); `activity` is a
bare number equal to the bound (`>50` -> 50), with no relation. A wording scan of the note fields for
"highest", "maximum", "upper limit", "solubility", "not tested", "up to", "top concentration" finds
nothing in any of the 616 pairs' records. Twenty pairs read in full (seed 20261219) are lipidated,
acylated, amidated, cyclic, dimeric or lanthionine-bridged variants of one sequence.
Five were traced to the papers (Europe PMC full text, read in memory only):
- **PMID 32781586** (same entry; HP(6-20) analogue, E. coli, `>64` against `2` µM): one table gives MIC
  for each peptide under twelve buffer conditions; `>64` is the 100 and 200 mM NaCl conditions, 1-4 µM the
  low-salt ones. Unrecorded assay condition, not a molecule difference.
- **PMID 38275314** (Ranatuerin R2AW(1-22) `>512` against R2AW(1-22)-NH2 64-512 µM): the free acid is
  inactive to 512 and the C-terminal amide is active; two molecules, one sequence.
- **PMID 25157458** (cyclic CPP [KR5] `>114` (`>125` µM) against dodecanoyl C12-[R5] `136` (125 µM),
  P. aeruginosa): an unacylated and an acylated peptide.
- **PMID 36835362** (ATRA-1 `>50` and C8-ATRA-1 values in one table): parent and octanoyl derivative.
- **PMID 34347446** (lantha-8 `>32` against lantha-10 `32` µM, P. aeruginosa ATCC 27853): two
  lanthionine-bridged variants of one template; matches the paper's table.
In all five the paper uses `>X` in the usual way, no inhibition at the largest concentration it reports, and the
apparent contradiction lies between molecules (four) or assay conditions (one). Not traced: PNAS
36649429 (same entry; no MIC table in the full text, supplement not read) and one temporin paper.
**So `>X` is not overloaded in what was read; the direction is the join key.** It is dropped as an
open observation. Caveats: n = 5 traced of 616; the 71 same-entry pairs are explained in one traced
instance (unrecorded salt) and otherwise unexamined. **Consequence for the other ratio figures:** the
inter-study set (765 pairs, median 0.19) and the same-study set are keyed on sequence and so also join
variants; they stand as "same sequence", not "same molecule". The 99.7% in 2a is unaffected in
direction: joining variants can only ADD exact values, so "no exact value anywhere" is, if anything,
overstated downward.

**Direction (dropped 2026-12-13).** Exact values below the bound (84% inter-study, 80% same-study, 88%
with every recorded field equal) are explained by sequence-keyed joins of different molecules and, in
a minority, unrecorded assay conditions (above). Not carried as an observation about bound
conservatism or as a mystery.


### 1f. BenchAudit's interface: what a contributed peptide or unit-aware check would face

*(Read-only scan of `github.com/sieber-lab/benchaudit`, default-branch HEAD on 2026-12-13; the latest
release tag is v2.1. Files read as text through the GitHub API, nothing executed; HEAD may be ahead of
v2.1. GPL-3.0. Shape only, no implementation.)*

- **Registration: there is none.** Checks are not plug-ins. `run.py` loads a YAML config, builds a
  loader (`build_loader`) and then `build_analyzer`, which is a two-way factory on `modality`: `"dti"`
  gives `DTIAnalyzer`, anything else `SMILESAnalyzer` (`utils/__init__.py`). The conflict, contamination,
  duplicate and activity-cliff checks are inline in `SMILESAnalyzer.run` (`utils/analysis.py`, one
  ~200-line method). A new check means editing that method or adding a third analyzer class and a branch
  in the factory.
- **Input a check receives:** a dict of split name to DataFrame (`train`, `test` required; `valid`
  optional), normalised to columns `smiles_clean`, `label_raw`, `id`, `split`. Missing `smiles_clean`
  or `label_raw` raises `ValueError`.
- **Output a check returns:** an `AnalysisResult` with `summary` (dict), `per_record_df`,
  `conflicts_rows`, `cliffs_rows` and optional sequence- and structure-alignment rows; `ResultWriter`
  writes `summary.json`, `records.csv`, `conflicts.jsonl`, `cliffs.jsonl`. Extra checks can only add keys
  to `summary` or rows to those lists.
- **Labels:** `_coerce_label_value` turns strings into int/float where it can and leaves other strings
  as strings; there is no qualifier column and no censoring concept. A `>128` string would stay a string
  and meet code that expects a number (regression conflicts use a 3-sigma threshold on train/valid
  labels). A bound-aware check needs a qualifier column the loader does not carry.
- **SMILES assumptions:** the primary key for duplicates, contamination and conflicts is the cleaned
  SMILES string, with similarity from Morgan fingerprints, Murcko scaffolds and SMILES Levenshtein, and
  a CHEMBL-pipeline cleaner. Sequence is a first-class key only in the DTI path (target sequences,
  aligned with EMBOSS `stretcher`). A peptide benchmark keyed on sequence, with no SMILES, cannot enter
  the SMILES path without a SMILES column; a peptide check keyed on sequence fits the DTI analyzer's
  idea but not its ligand-target data model.
- **Units:** none. No unit column or conversion exists; a unit-aware check would add both.
- **The rank-fragility module** (`utils/rank_fragility/`) takes per-model prediction CSVs with
  required columns `molecule_id`, `y_true`, `y_pred`, validates `y_true` against the dataset labels,
  and groups by `canonical_smiles`. This confirms the §5 limitation: it needs per-label predictions,
  which QMAP does not release.
- **Consequence:** a contributed bound- or unit-aware check is a fork-and-edit, not a registration;
  the lowest-friction route is a separate analyser class fed a table with an explicit qualifier and unit
  column, plus a sequence key. Not tested; this is a reading of the code.


### 2. The mechanism: sources keep what aggregation flattens

**Inside one record.** A DRAMP record whose Activity field names an axis, while every on-axis measurement in that same record is an unreached bound (`>X`, or "not active up to X").

> *Population:* DRAMP general stratum, records whose Activity field names the axis by an explicit term (`intra_record_lead.py`). *Unit:* the record. *Scope:* these records, at the DRAMP snapshot used here, as our parser extracts their Target_Organism field. No join.

| Axis | All-bound / claims carrying an on-axis measurement | All-bound / all claims |
|---|---|---|
| antifungal | **50 / 940 (5.3%)** | 50 / 1,852 (2.7%) |
| antibacterial | **69 / 2,406 (2.9%)** | 69 / 4,238 (1.6%) |
| antifungal vs antibacterial, two-proportion z | z = 3.44, p = 0.0006 | z = 2.78, p = 0.005 |

- With the 4-unit floor applied as configured, the counts are identical (50 and 69): every bound in these records is at least 4 µM or 4 µg/ml.
- The clinical stratum has no all-bound record (antibacterial 0 of 5 measured claims), and the bare `Antimicrobial` term has none (8 measured claims).
- *Interpretation, labelled as such.* The observation is that no on-axis measurement in the record supports the label. Calling it an error requires knowing how DRAMP assigns its Activity field, and that rule is undocumented (below). DRAMP may assign labels from evidence outside the record; §11 states the inference and its limits.

**Across records, by policy.** DBAASP V4 documents that it keeps conflicting, condition-resolved records rather than resolving them: DBAASP V4 (Pirtskhalava *et al.* 2026, *Nucleic Acids Res* gkag1050; read from the full text) states two things:
- activity values "are not inferred, averaged across experimental conditions, or converted into synthetic labels";
- conflicting measurements "may coexist when they were obtained under different conditions or reported by different studies".

DBAASP's value-vs-bound pairs are therefore its documented curation policy. **This note no longer calls them contradictions: they are coexisting value–bound records.**

So a source preserves the condition, the bound and the conflict, and the benchmark's documented rule collapses them into one number per pair (§1, §30).

**Condition-dependence, at its measured scope only.**

> *Population:* the 3,357 coexisting pairs (3,398 before the 2026-12-13 anchor fix, §39f). *Denominator:* **1,867** pairs (1,896 before) where a value and a bound sit on the same named strain. *Join key:* raw strain string; conditions as recorded by DBAASP.

- **922 of the 1,867 (49.4%)** (941 of 1,896, 49.6%, before §39f) carry a recorded difference in medium, salt, pH or inoculum. For these, peptide × species averaging erases condition-dependent activity.
- **945 (50.6%) have identical recorded conditions** (955 before §39f). Their cause is unresolved.** The leading candidate is salt and pH that were never recorded.

The coverage figures support that candidate. In this snapshot (138,596 MIC rows) the fill rates are:
- medium 98.5% and inoculum 80.2%;
- salt type 5.0%, salt concentration 4.3% and pH 0.9%;
- serum 1.0%: it has no field, so this counts mentions in the medium or note.

- assay method 0%: our activity rows carry no assay-method field.

Salt, pH and assay method are three dimensions of absent metadata, measured in our snapshot (§8). The assay-method explanation in particular is unfalsifiable in our data. No claim is made about what V4 intended to record. The V4 paper mentions neither ionic strength nor serum; an earlier instruction saying it advertises both came from a third-party summary, not the paper. So about half of the same-strain coexisting pairs cannot be explained from the metadata recorded: the determining metadata was not captured (`condition_coverage.py`).

**Resolver-free supporting results:**

1. **DRAMP's Activity assignment rule is undocumented across three releases.** DRAMP 3.0 and 4.0 were read in full (§11). DRAMP 5.0 is the study lead's reading: its full text is behind a bot check this study does not pass (§18).
2. **Eight IC50 values duplicate hemolysis percentages, all from one source paper.** PMID 20708052 (Feliu *et al.* 2010) gives BPC88, 94, 96, 98, 184, 194, 198 and 202, each repeating the percentage's mean and error as an IC50 (e.g. "2 ± 0.2% Hemolysis=375 µM; IC50=2 ± 0.2 µM"). *What was checked:* the strings are in DRAMP's bulk file and on DRAMP's own record pages (2026-10-30). The paper's full text is paywalled and was not read, so the values are not verified against the publisher. BPC198's own value stays unresolved (§4).

### 3. Curation depth: absent from DRAMP, present in the article DRAMP cites

> *Population:* DRAMP (c) cells in the ref-3 candidate: DRAMP labels the axis, its record holds no measurement for the organism, and DBAASP holds a negative for it. *Join key:* (sequence, shared PMID, organism matched with `org_match`). An article can be checked only where DRAMP and DBAASP cite the same PMID (`type_a_partition.py`). *Scope:* these databases, at these snapshot dates, as our parser extracts them.

**Where an article check was possible, DBAASP had curated a measurement from the article DRAMP cites, in every case: n = 76, 76 / 76, 95% CI [0.952, 1.000]** (Wilson). In each, DRAMP cites the article and labels the peptide active on the axis but records no measurement for this organism; DBAASP curated an inactive reading from the same article.

**Coverage limit:** 57 further DRAMP (c) cells have no shared PMID, so their article cannot be reached by this route. They are reported separately, not counted as empty.

This answers directly the objection that absence from a database is not absence from the literature. Wherever the literature could be reached, the measurement was there, and DRAMP had not curated it.

### 3b. dbAMP's machine-readable distribution carries no provenance

> *Population:* dbAMP 3.0 (bulk `dbAMP3_pepinfo.xlsx`, 35,600 rows; web records at `ycclab.cuhk.edu.cn/dbAMP/information.php?db=<id>`), checked 2026-11-18 (`dbamp_web_references.py`). *Sample for the web check:* the 35 dbAMP rows of the human audit, plus a seeded random control of 40 other entries.

**The bulk file, which is what dataset builders consume, has no reference or PMID field for any entry.** Its columns are `dbAMP_ID, Name, Source, Tax, Uniprot, PDB, Targets, Seq`. So no activity label distributed in machine-readable form can be traced to its source through dbAMP. This is why 35 of the 36 audit rows first came up without an article passage.

**The web records do carry references, for most entries but not all.** Each card has a PubMed field:
- populated on 20 of the 35 audit rows and 28 of the 40 random controls: 48 of 75, or 70% of controls (95% CI 0.55–0.82);
- empty on the web record too for the other 15 audit rows and 12 controls.

**So the claim is scoped to the machine-readable distribution.** For every dbAMP entry, provenance is absent from the file a benchmark builder downloads. For roughly a third of entries, it is absent from the web record as well, so nobody can trace it from dbAMP at all. The web PMIDs are not stated to be the source of the Targets activity values specifically; they may cite the sequence's origin.

This bears directly on the thesis. A benchmark that ingests dbAMP labels from the bulk file inherits activity claims with no machine-readable path back to the evidence.

### 4. Type A: 393 cross-database contradictions, with the axis-level classes reported separately

**Definition.** A contradiction counts as same-organism (Type A) only when **both sides hold an organism-level measurement for the same organism**, and they disagree. Categories (b) and (c) are separate classes. This is the study lead's definition, which was not enforced until now (provenance note).

> *Population:* same-organism cells, distinct by (sequence, class, matched organism, negative measurement), organisms matched at species level. *Kinds* as `headline_split` (`type_a_partition.py`).

**Type A = category (a) = 393** in the ref-3 candidate (348 sequences; antibacterial 346, antifungal 45, antiviral 2). It is **399 without the floor**, which waits on its sheet. At the configuration quoted until now (no token fixes, no granularity fix, no species match), it is 389. The full configuration table is in §33.

*Negative side.* Every same-organism cell's negative is measured inactivity within a tested range. At the previously quoted configuration, 886 of 895 cells state a ceiling (`>X` or "not active up to X") and 9 rest on bare "Not active" rows. The claim is therefore **inactivity within the tested concentration range**. QMAP is published precedent for treating definite bounds as measurements (§22).

*Reading convention.* `>X` is read as "no inhibition at X, the highest concentration tested", the convention of the dilution MIC method (Wiegand, Hilpert & Hancock 2008). The statistics of censored MIC data are treated by Annis & Craig (2005) and Hammel *et al.* (2006).

*The ECOFF collision, audited* (`ecoff_audit.py`). In EUCAST usage, `>` can denote a value above an epidemiological cut-off rather than above the highest tested concentration.

> *Population:* every DBAASP activity field (216,331), every DRAMP primary Target_Organism / Activity / Comments field (34,920) and every dbAMP Targets segment (105,370).

- No field in any source uses ECOFF, epidemiological cut-off, EUCAST, CLSI, breakpoint or S/I/R wording.
- 618 fields match weaker terms ("wild type", "(S)"). In the rows read, these are strain or isolate descriptions (`Wild-type Streptococcus mutans`, `1 clinical isolate (S)`); 59 of them carry a `>` in the same field.
- The ECOFF reading of `>` therefore has no support in the corpus text (full list: `ecoff_audit_hits.csv`).

*Two parser defects fixed for ref-3, each measured.*
- **dbAMP Targets granularity.** A segment such as `Gram-positive bacteria: A (MIC…), B (MIC…)` was parsed as one assertion carrying only its first measurement: 587 multi-measurement segments, 1,734 measurements dropped. The flip validation confirmed that the parser implements the first-parenthetical rule *as written*. It did not test whether that rule is right for conflict detection, and it is not. One assertion per measurement turns **1** (c) cell into (a) and creates 29 new same-organism cells. The bias toward our own finding is therefore real but negligible.
- **Genus fallback.** The config says species-level matching, but the code fell back to the genus, which would pair hepatitis B with hepatitis C. Named viruses now match on their whole name, and a genus-only name matches nothing. This adds 23 same-organism cells, almost all dbAMP (c) cells on antiviral axes, because virus names that were previously an unmatchable group now resolve. Type A (a) changes by +1.

> *Scope of every absence below:* in these three databases, at these snapshot dates, as our parser extracts them.

| Class (ref-3 candidate) | Cells |
|---|---|
| **(b)** a label whose own source holds only bounds for the organism | 105 |
| **(c)** a label or target listing with no organism-level measurement in its own source | **432** |
| — DRAMP, cited article checkable (shared PMID): DBAASP holds a measurement for the organism from it, not curated by DRAMP | 76 |
| — DRAMP, cited article checkable, no such measurement | 0 |
| — DRAMP, no shared PMID: article check not possible | 57 |
| — dbAMP: a listing with no independent measurement (dbAMP's bulk file carries no PMIDs, so no article join; dbAMP mirrors DBAASP for 99.1% of shared measurements) | 299 |
| **(u)** DRAMP labels on antiviral or antiparasitic axes, unassessed | 9 |
| (b2), removed: the record-level label copied onto an organism that DRAMP's own entry records as a bound (§20) | 247 |

*The measured floor on curation disagreement* (§27, at the previously quoted configuration). Of the 895 same-organism cells then, 351 could be partitioned by a shared PMID. The other 544 have **no PMID join**: 387 lack a PMID on at least one side, including every dbAMP cell, and 157 cite different PMIDs on the two sides. Among the 351, in 28 cells two curation teams read a single recorded result oppositely. Those 28 are Type A (a) cells. "Single" means single as recorded: salt, pH and assay method are rarely or never recorded (§8).

### 5. Limitations and the known-error list

- **Absence scope.** Every absence holds *in these three databases, at these snapshot dates, as our parser extracts them*.
- **Known parser errors shipping in ref-3**, each measured (§8):
  - three DRAMP rule gaps (DRAMP29134, DRAMP32029, DRAMP30627), with zero effect on any conflict figure;
  - DRAMP33019, deferred, affecting no headline figure.
- **Defects fixed for ref-3**, each measured:
  - dbAMP Targets granularity: 1 cell moves (c) → (a), a real but negligible bias;
  - genus fallback: +23 same-organism cells, +1 Type A;
  - the 4-unit floor, which never ran in ref-1 or ref-2 (§31);
  - two config texts that contradicted the code's behaviour (§32).
- **The floor.** If its validation sheet comes back clean, ref-3 reports Type A 393 with the floor. If the sheet is not run, ref-3 reports **399**, with the floor clause recorded as unenforced.
- **Human validation.** The only human-validated figures are the hemolytic and cytotoxic audit bounds (0.886 each), on axes that contribute no Type A cell. The organism-measurement audit (§34, 120 rows, one auditor) will bound sections 3 and 4.
- **Supporting work, not blockers.** The floor sheet and the human audit bound sections 3 and 4. ref-3 is frozen when they land, but the paper's spine (sections 1 and 2) waits on neither.
- **Model consensus.** The flip validation (111 / 111, three models) is model consensus, scoped to the clauses it exercised (§7c).
- **The effect on reported performance is measured for one baseline, not for the leaderboard.** QMAP releases labels and per-split summary metrics but no per-label predictions, so the published metric cannot be *recomputed* with and without the contaminated labels (repository checked 2026-11-22: `eval_prev_works/*/results/*.csv` hold one row per split and property; the only per-peptide tables are the Cai *et al.* method's own dataset; the HuggingFace release holds labels only). One leaderboard method was therefore re-run and the effect measured directly (§1b): `Linear`, *E. coli*, reproduced to 1.6 × 10⁻⁵. Controlling for the binary bound-derived indicator, Pearson falls from the published **0.3607 to 0.295**, and **28.4%** of the prediction-label covariance is between-group rather than within either group (§1b). The two subsets' own correlations are indistinguishable (0.300 and 0.299), so no claim rests on comparing them. What this does **not** cover: the other leaderboard methods, the other species and HC50. `Linear` was chosen because it is the only deterministic entry, and it is also the weakest (Pearson 0.36 against 0.53 and 0.54), so the effect on the stronger neural methods is unmeasured; they fix no seed, so measuring them needs repeated fits to separate the effect from training variance. Nor is the whole −0.051 claimed as contamination: magnitude matching attributes roughly two thirds of it to range restriction (§1b).
- **No third party can run the rank-fragility analysis.** QMAP ships labels and summary metrics but not per-label predictions, so a protocol such as Schuh *et al.*'s rank-fragility analysis cannot be run on its leaderboard without re-training every method.
- **QMAP does not pool across molecules that share a sequence (read from code, 2026-12-13).** In `data/dbaasp/build_dataset.py` (commit 76f251a) the loop is over raw DBAASP entries, one `Peptide(sample)` at a time; each target's records are pooled in `targets[target.specie]` inside that entry's loop and the row is stored with `id=peptide.id`. The grouping key is therefore the entry id (and species), never the sequence, and `make_benchmark.py` splits whole rows. The sequence-key conflation found in the same-study and inter-study ratio sets (§1e) is a property of our joins, not of QMAP's labels. Not measured: a label can still pool records from different studies within one entry, which is separate.

*Snapshot: V4, verified by counts and schema, not by date* (`dbaasp_version_check.py`). The policy quotes apply only if our pull is V4 data. Against the paper's "August 2026 release snapshot":

| Figure | V4 paper | Our pull | Match |
|---|---|---|---|
| entries | > 25,000 | 25,069 | yes |
| natural entries | ~ 4,100 | 4,163 | yes |
| synthetic entries | ~ 21,000 | 20,906 | yes |
| entries with synergy records | > 800 | 820 | yes |
| pairwise synergy measurements | > 5,000 | 5,543 | yes |
| entries with MD trajectories | > 9,200 | 9,070 (entries with a structure model) | **no** |

The paper also reports 8,287 chemically modified entries and 5,690 with non-proteinogenic residues. Its definitions cannot be reproduced from our fields, so those are not compared.

Our records also carry all four features that V4's Table 1 lists as absent from v3: SMILES (20,816 entries), dedicated synergy records (820), dedicated antibiofilm records (724) and PubChem links (480). v3 held about 15,700 entries.

**Verdict.** The pull is V4 data: it cannot be v3, so the policy quotes apply. It is not shown to be the identical snapshot the paper describes, because one of six comparable counts falls short (9,070 vs > 9,200). The paper itself notes that the exact total is snapshot-dependent. The pull was made on 2026-08-27 from the live site (asset version 4.1.2); the paper was received on 14 Sep 2026 and published online on 31 Oct 2026.

Supporting findings outside this structure (evidence depth, the ESCAPE consequence, gap-size definitions) are in §28.

**Withdrawn from this section. Do not reintroduce.**
- The **93.5% within-article rate**, and the keying behind it: DBAASP's per-record reference index, which collides across records. The measured figure is 90.1%, keyed on PMID or title.
- **"Species-level aggregation destroys strain-dependent activity"** as the lead claim. Strain can explain at most 38.6%; 55.8% coexist on the same named strain.
- The **91-fold** evidence-depth ratio, which came from rounded percentages. Measured: 27.9-fold in the headline configuration (79.8-fold under the ref-2 filter).
- The stratified **RR of 1.11** anywhere outside the old-filter configuration. The headline configuration gives 0.84.
- **"One cell has no ceiling"** anywhere outside the 659 configuration. At 895 there are 9.
- The earlier 527 / 692 same-article figure (before (b2) removal). Superseded by §27.
- **Calling DBAASP's 3,357 value–bound pairs contradictions** (3,398 before §39f). DBAASP V4 documents that such values coexist by policy.
- **"Our 27 Aug pull is the V4 August release snapshot" asserted from two dates.** Replaced by the count check: V4 data, not shown to be the identical snapshot.
- **The 28 as the lead.** It is the measured floor on curation disagreement; the lead is 497 of 895.
- **"Only 28 of 895" as a statement about all 895.** The 28 are the opposite readings demonstrated among 351 same-article cells; 544 cells cannot be partitioned this way.
- **Type A = 895, 899, 887, 659 or 1,101.** These counted every same-organism cell, including (b) and (c), which the study lead's definition excludes. They are same-organism-cell counts, each tied to its configuration in §33. Type A is category (a): 393 in the ref-3 candidate (399 without the floor; 389 at the configuration formerly quoted).
- **"497 of 895" as the lead.** It stated the share of (b) + (c) inside a count that should never have contained them. The lead is intra-record contradiction.
- **"The other 544 cells have no shared article".** They have no PMID join; dbAMP carries no PMIDs in its bulk file.
- **"Verified against publisher pages"** for the eight duplicated IC50 values. They were checked against DRAMP's bulk file and record pages only.
- **"57 (c) cells with no measurement found".** Those 57 have no shared PMID, so no article check was possible. Every checkable cell (76 / 76) holds the measurement in the cited article.
- **Per-split range "21.2–23.3%".** Split 4 carries 2,914 of 12,163 (24.0%); the range is 21.2–24.0%.
- **"76 of 133" for curation depth.** The 57 have no shared PMID and could not be checked. The finding is 76 of 76 checkable cells.
- **GRAMPA, BATTLE-AMP, AMPBench-MT or PathoMIC described as treating bounds as measurements.** Only QMAP documents that rule; the others document different ones (§30). **Corrected 2026-12-12:** this withdrew a claim about what the benchmarks *document*, and that stands. What they *do* is a separate fact: GRAMPA's table carries bounds as values, and AMPBench-MT's table carries them via GRAMPA and EC-SA (§1d).
---

## 1. Two separate claims: agreement measures consistency, the audit measures validity

These are kept apart in the paper. The before/after agreement figures must not be read as evidence that the definitions are right.

### Claim 1 — consistency (κ)

| Condition | Comparison | Records | Antibacterial | κ |
|---|---|---|---|---|
| Rule unstated | Gemini run 1 vs Gemini run 2 | 101 | 101/101 | **1.00** |
| Rule unstated | Gemini vs the parser's rule ¹ | 101 | 70/101 | **0.47** |
| Rule pinned and stated | Argon ×2, Kimi 3.1 Pro, every pair | 166 | 166/166 | **1.00** |

¹ The second labeller in the original comparison was the agent label set (`agent_labels.py`). It agrees with the parser on all 101 antibacterial labels, so the 0.47 is in effect labeller-vs-parser.

Hemolytic, unpinned: Gemini run 1 vs run 2 100/101 (κ 0.98); Gemini vs parser 98/101 (κ 0.95).

**What this shows.** Pinning did not improve inter-annotator agreement. Unpinned, the labellers already agreed with each other perfectly. Pinning aligned them with the parser's rule. All 31 unpinned disagreements were one rule: whether DRAMP's bare parent term `Antimicrobial` asserts antibacterial activity. On that class of records, agreement with the parser went from 0/31 to 77/77. So the earlier gap was definitional (labellers consistently applying a different rule), not perceptual (labellers reading text inconsistently). It also shows the stated rules are written clearly enough to be applied reproducibly.

**What this does not show.** The labellers were given definitions we wrote. κ 1.00 measures that they *apply* those definitions identically. It says nothing about whether the definitions are *correct*: the broad reading, the 50% thresholds, or the treatment of sub-threshold endpoints.

### Claim 2 — validity (human audit, §6)

The human audit tests whether the consensus labels are correct readings of the records. It is the only check that can see a misreading shared by every model.

It is still not a test of the definitions themselves. The auditor was shown the same pinned definitions. Where the auditor applied them, agreement bounds the *reading*. Where the auditor applied a different definition (the bare-term rule, §6), the result is a definitional finding, not a validity figure. The thresholds rest on the reasoning recorded in `config.yaml`, not on any measurement here.

> Earlier versions of this file, and docstrings in `dramp_terms.py` and `bare_antimicrobial_sensitivity.py`, described the 0.47 as disagreement "between two independent labellers" and the before/after as showing the disagreement "disappeared". That overstated it; the docstrings are corrected. The same wording is in comments inside the frozen `config.yaml` (ref-1 and ref-2). It is left there, because editing it changes the reference hash, and is listed as an erratum for ref-3 (§9).

---

## 2. Cytotoxic activity-list terms — ruling

**Question.** Does an Activity-list term (`Cytotoxic`, `Anti Mammalian cells`) count as a cytotoxicity assertion when the dedicated Cytotoxicity column is empty or says no information was found?

**Evidence.** The three model runs agreed on 163/166 cytotoxic labels and split on exactly three records with this pattern: DRAMP00297, DRAMP00963 (`Cytotoxic`), DRAMP03024 (`Anti Mammalian cells`). Argon run 1 was inconsistent with itself across them.

**Ruling: positive.** Three reasons:
1. *Consistency.* Every other axis already takes positives from the Activity list — a bare `Antimicrobial` counts as antibacterial, and antifungal/antiviral/antiparasitic come from activity terms alone. Requiring cytotoxicity alone to be corroborated by a second field would be an unexplained exception.
2. *Silence is not denial.* `Not included yet` means the column was not curated. There is no contrary assertion to weigh the term against.
3. *The labellers already apply it.* All three unanimously called the `Toxin` record DRAMP04691 cytotoxic-positive on an empty column. They split only on which terms qualify.

**Precedence.** The column wins whenever it carries a reading; the term applies only when the column is silent. Corpus-wide this collision occurs once.

**Scope.**

| Term | DRAMP records | With empty column | Decision |
|---|---|---|---|
| `Cytotoxic` | 63 | 58 | qualifies |
| `Anti Mammalian cells` | 8 | 8 | qualifies |
| `Cytolytic` | 1 | 1 | qualifies |
| `Toxin` | 23 | 22 | qualifies — **weakest**, listed separately for a sensitivity drop |
| `Anticancer` | 3,187 | 2,445 | **excluded** |

`Anticancer` is excluded because it asserts *selective* toxicity to tumour cells, a therapeutic property — an ideal anticancer peptide is one that is *not* cytotoxic to normal cells. All three labellers agreed: 16/16 anticancer records with an empty column were labelled unlabelled.

**Adjudication is not agreement.** The three split rows were resolved by this rule and are flagged `adjudicated_cytotoxic=1` in the consensus file. They are excluded from the cytotoxic parser score, because the parser implements the same rule and would score it against itself. For DRAMP03024 the rule overrides a 2-of-3 majority that said unlabelled.

---

## 3. A scoring bug, and a claim it falsified

`parser_verdicts` keyed parser output by **sequence** (last record wins) and mapped back to an id with first-id-wins. DRAMP primary has **320 sequences carried by more than one record (960 records)**, so records sharing a sequence were scored against another record's verdict. In the 166-record sample, **17 axis-verdicts were another record's and 4 records had no verdict at all.** It produced impossible "errors" such as `Antimicrobial, Antibacterial, Anti-Gram+` scored as parser-negative (DRAMP21035, whose sequence-twin DRAMP21596 is `Non-antimicrobial`).

Fixed: verdicts are now computed per record from the exact text the labeller saw (`dramp_terms.record_states`). The original draw procedure is retained as history but refuses to overwrite the sample of record.

**Correction.** It was previously stated that all 6 antibacterial negatives in DRAMP are in the sample, i.e. complete enumeration of that class. **That was wrong: the sample holds 5 of 6.** The missing record is DRAMP21596, displaced by its twin. It was appended to the audit sheet as a separate enumeration row.

The stratum the headline correction uses, `antibacterial_positive`, contains no misassigned records.

---

## 4. Parser vs model consensus (per-record verdicts, ref-2)

| Axis | Definition-matched | Rule-divergent class | Overall |
|---|---|---|---|
| antibacterial | 89/89 | 77/77 | **166/166** |
| hemolytic | 151/155 | 10/10 | **161/165** (DRAMP33019 on the adjudication track, excluded) |
| cytotoxic | 162/163 | — (3 adjudicated, excluded) | **162/163** |

**These scores are not affected by the error-bar bug.** All were computed with ref-2, i.e. with the bug live. Re-scoring with only the error-bar fix applied changes no verdict on any of the 166 records (`score_dramp --parser error_bar`). The bug's 15 DRAMP hemolysis flips and 8 DRAMP cytotoxicity flips are all outside the sample:
- 11 sample records carry `±` in the cytotoxicity cell, and in every one the mean and the error bar fall on the same side of the threshold;
- the one sample record with `±` in the hemolysis cell is DRAMP33019, which is negative either way.

| Parser scored | antibacterial | hemolytic | cytotoxic |
|---|---|---|---|
| ref-2 (frozen) | 166/166 | 161/165 | 162/163 |
| ref-2 + error-bar fix only | 166/166 | 161/165 | 162/163 |
| all ref-3 candidate token fixes ¹ | 166/166 | 163/165 | 162/163 |

¹ Not a held-out figure. The `not active up to` hemolysis fix that recovers DRAMP33723/33727 was found on this sample.

Antibacterial positive precision against the model consensus is 1.000 (57/57 definition-matched). The headline correction is a no-op *if* the consensus holds. For hemolytic and cytotoxic the audit bounds that (§6). For antibacterial it does not; the one-axis sheet in §10 is designed to.

**Five genuine parser errors**, each a small rule gap, **deliberately not fixed in ref-2**:

| Record | Gap |
|---|---|
| DRAMP29134 | `(LC50=110 µM)` — hemolysis strips all parentheticals, deleting the value |
| DRAMP30627 | `No cytotixic` — misspelling not covered by the negation pattern |
| DRAMP32029 | `very low hemolytic activity` — no low/weak/negligible pattern |
| DRAMP33727, DRAMP33723 | `Not active up to 500 µg/ml` — present in the cytotoxic negation list, absent from hemolysis |

Fixing them and rescoring the same 166 records would measure a parser tuned on its own test set, and would change the parser under the labels. They belong in `ref-3`, validated on held-out records.

**DRAMP33019 is withdrawn from this list** and is on the adjudication track (`logs/adjudication_pending.json`), excluded from parser-error scoring until settled. Flip rows F007 and F049 carry the same curation defect, a mean and error duplicated in two units ("73 ± 1.6% Hemolysis=375 µM; IC50=73 ± 1.6 µM"). The pinned DRAMP rule resolves both at the percentage step (73% and 89%, both ≥ 50%, so positive) before it reaches the IC50 clause. So the rule ordering is robust to that defect by construction, however the adjudication lands. Both labellers and the fixed parser agree on both rows:

- The cell reads `Human erythrocytes: 14 ± 1.4% Hemolysis=375 µM; IC50=14 ± 1.4 µM`. The same mean and error bar appear in two incompatible units. An IC50 of 14 µM is inconsistent with 14% lysis at 375 µM.
- **Not a pipeline artefact.** The string is in DRAMP's bulk xlsx and on DRAMP's own record page (checked 2026-10-30).
- **It is systematic in the source.** The paper (PMID 20708052, Feliu et al. 2010) has 66 DRAMP primary records. All 8 that carry an IC50 in the hemolysis cell repeat the percentage's mean and error bar exactly: BPC88, 94, 96, 98, 184, 194, 198 and 202, e.g. BPC202 `2 ± 0.2% Hemolysis=375 µM; IC50=2 ± 0.2 µM`. The abstract says BPC88/96/98/194 "showed low hemolytic activity", which is incompatible with HC50s of 17–36 µM.
- **Unresolved:** BPC198's own value is in the full text (paywalled), not yet read.
- **The parser's ref-2 negative was right by accident.** ref-2 reads the percentage as **1.4%**, i.e. the error bar (§7c). With the error-bar fix it reads 14% and is still negative, now for the right reason.
- If the duplication is confirmed, the three-model and human positive is a shared artefact of a corrupted cell, and the parser's negative is correct.

---

## 5. Human audit design

30 records drawn from the 163 rows unanimous on all three axes, seed 20261030, stratified by minimum quotas on each minority class (antibacterial negative/unlabelled, hemolytic and cytotoxic positive/negative), remainder random. 14 quota draws, 16 random. Consensus labels and parser verdicts are withheld from the sheet; the pinned definitions are shown. Plus one enumeration row, DRAMP21596 (§3), outside the random audit.

---

## 6. Human audit results (`logs/dramp_audit_human.csv`)

**The returned labels are preserved exactly as returned.** Rulings and adjudication are recorded alongside each record in `outputs/tables/audit_reliability_bound.json`, never in place of the label. The artefact also stamps the sheet's sha256.

Scored **per axis, never pooled.** The three axes are labelled on the same records by the same person, so they are correlated within record. 30/30 + 30/30 is not 60 independent trials.

| Axis | Human = consensus | 95% Wilson | Status |
|---|---|---|---|
| hemolytic | 30/30 | **[0.886, 1.000]** | validity figure |
| cytotoxic | 30/30 | **[0.886, 1.000]** | validity figure |
| antibacterial | 18/30 | — | **not a validity figure; unbounded by this audit** |

**Hemolytic and cytotoxic.** There is no shared blind spot (consensus = parser ≠ human) on either axis. The human sides with the consensus against the parser on DRAMP33723 (hemolytic: negative vs parser unlabelled), confirming that parser error from outside the model set. The human also sides with the consensus on DRAMP33019, but that cell is on the adjudication track (§4) and confirms nothing until it is settled. If the duplication is confirmed, the hemolytic audit reads 29/30 against the truth (Wilson lower bound 0.833) while still reading 30/30 against the record text.

**Antibacterial.**

*Bare-term records: the auditor's reading is strict on 12 of 12, unanimous.* Dissent from the configured broad reading was recorded in the label or in the note. These records are filed with the existing broad/strict split. They are neither parser error nor consensus error: the auditor drew the line elsewhere on a rule the paper already reports both ways. For the broad/strict discussion this is direct human evidence: asked to apply the broad reading, an expert dissented from it on every bare-term record in the sample. That supports reporting the strict reading alongside the broad one as a primary figure, not a footnote. It does not make the strict reading correct for the pooling question the broad reading answers.

> The sheet's own instruction text said: "If you disagree with that reading, label what you think is right and say so in `note`." Per the study lead, the auditor was separately instructed to label bare-term records the rule's way and record dissent in the note. That instruction is not on the sheet. The count above takes the dissent wherever it was recorded.

*`Non-antimicrobial`: three records, now ruled.* DRAMP21614, DRAMP29003 (audit) and DRAMP21596 (enumeration) all read `Non-antimicrobial`. The auditor returned unlabelled; consensus and parser say negative. The returned labels stand as returned. **Ruling (2026-10-30): a negated parent term is an antibacterial negative.**
- **Justification — entailment direction under negation.** A positive parent-term claim does not entail the narrower positive: an antimicrobial may be antifungal alone. A negative parent-term claim does entail the narrower negative: denying a superset denies its subsets. The asymmetry with the strict reading of bare `Antimicrobial` is logical, not pragmatic.
- **Corroboration, not basis:** all three records carry bounded MICs against named bacteria above the 4 µM / 4 µg/ml floor.
- The returned labels read like the strict reading applied symmetrically. The ruling says that symmetry is not valid under negation.

**Consequence for the headline.** No Type A or Type B contradiction rests on a DRAMP antibacterial negative. Each of DRAMP's six antibacterial negatives produces exactly one Type U contradiction against dbAMP, and two of those (DRAMP21612, DRAMP21614) are artefacts of the dbAMP bound gap (§7b).

**The antibacterial axis is unbounded by this audit.** §10 is the instrument that bounds it.

---

## 7. Misspelled activity terms — extraction recall, separate from the definitional question

The audit record DRAMP37462 reads `Antimrobial; Antiviral`. The parser catches it, but only because `antimrobial` is listed by name in `config.yaml`. A misspelling the config does not list is silently dropped by the substring matcher. That is an extraction-recall problem, distinct from the bare-term question, where the term is read correctly and the issue is what it means.

`src/validate/activity_term_misspellings.py` finds every unmatched Activity token that is a near-spelling of a matched parser term (difflib ≥ 0.8). It reviews each one, then measures verdict and conflict-table changes when the spellings are corrected. Parser and config are untouched.

Six misspellings were found, all reviewed by hand: `anitibacterial`, `anitifungal`, `anitigram`, `antifunga`, `antbacterial` and `antubacterial`. No candidate is left unreviewed.

| | DRAMP primary | DRAMP patent |
|---|---|---|
| records | 11,763 | 18,715 |
| carry a misspelled term | 409 (3.5%) | 907 (4.8%) |
| … `Antimrobial` (caught by name in config) | 362 | 829 |
| … `not avaialble` (no parser effect) | 6 | 0 |
| carry a misspelling the parser **misses** | **41 (0.35%)** | **78 (0.42%)** |

Verdicts that change when the spellings are corrected:

| | primary, broad | primary, strict | patent, broad | patent, strict |
|---|---|---|---|---|
| antibacterial unlabelled → positive | 1 (DRAMP29330 `Antubacterial`) | 5 | 0 | 78 |
| antifungal absent → positive | 36 | 36 | 13 | 13 |

Under the strict reading, four primary records (DRAMP00060, 00245–00247, `Antimicrobial, Antbacterial, Antiviral`) are wrongly treated as bare-term records and lose their antibacterial label. All 78 patent `Anitibacterial` records are affected the same way.

On its own, the spelling fix moves Type A 861 → 863 (both antifungal, DRAMP(+) vs DBAASP(−)); no antibacterial cell moves. It is non-trivial for the antifungal axis and trivial for the antibacterial headline.

### 7b. dbAMP bounds written without `=`

The dbAMP Targets pattern expects `(MIC=>64ug/ml)`. A bound written `(MIC > 100 μM)` has no `=`, does not match, and falls through to a **positive listing**. Measured inactivity is counted as activity. On its own (`src/validate/dbamp_bound_parsing.py`), reading these as bounds moves Type A 861 → 867. This was one instance of a source-independent bug class; §7c audits the class.

### 7c. Bound- and number-token audit, all sources (`src/validate/flip_validation.py`)

Every parser entry point feeding the conflict table was run on its distinct inputs (81,298) under ref-2 and under the ref-3 candidate fixes in `src/conflict/bounds.py`. The candidate fixes cover:
- unicode and full-width qualifiers (`≥ ≤ ＞ ＜`, HTML entities);
- `=` optional before a dbAMP bound;
- `<X` / `≤X` read as activity;
- `not active up to X` read as a bound;
- Greek μ normalised so the negative floor sees the unit.

**Bound-token fix**, verdict flips by source and direction (distinct inputs / occurrences):

| Source | Direction | Distinct | Occurrences |
|---|---|---|---|
| dbAMP | positive → negative | 139 | 194 |
| dbAMP | no verdict → positive | 365 | 618 |
| DBAASP activity | no verdict → negative | 5 | 26 |
| DBAASP activity | no verdict → positive | 236 | 999 |
| DBAASP hemolysis | no verdict → positive | 10 | 32 |
| DRAMP hemolysis | no verdict → negative | 10 | 34 |

**Error-bar bug — its own line item.** ref-2 reads `84 ± 6.9%` as **6.9%**: the percentage patterns take the number immediately before `%`, which is the error bar. That is a threshold error of up to a hundredfold, and it flips verdicts in both directions. Measured with only this fix applied to ref-2 (`outputs/tables/error_bar_scope.json`):

| Source | Direction | Distinct | Occurrences |
|---|---|---|---|
| DBAASP hemolysis | no verdict → positive | 118 | 125 |
| DBAASP hemolysis | no verdict → negative | 9 | 11 |
| DBAASP hemolysis | negative → no verdict | 2 | 2 |
| DRAMP hemolysis | negative → positive | 15 | 15 |
| DRAMP cytotoxicity (validation only, not in the conflict table) | both directions | 8 | 8 |

dbAMP and DBAASP activity are unaffected: their values lead with the mean. An earlier tally attributed 23 dbAMP flips to `±`; separated properly, those are bound-token effects. Another 30 of the earlier 2,086 changes were a listing becoming a measured positive, not a verdict change.

**Status: admitted by model consensus on 2026-11-17 (result below); previously HELD.** The fixes were written and spot-checked by their author. That is the circularity ruled out everywhere else in this project, and these fixes move the headline rather than describe it. They are being validated as follows:
- **Sample:** a random sample of flipped inputs, stratified by fix × source × direction, up to 15 per cell (111 items, seed 20261031, `logs/flip_validation_sheet.csv`).
- **Labelled by:** the model runs, against the pinned bound rules stated on the sheet, with no verdicts shown.
- **Rule:** a cell where every item is unanimous and agrees with the fixed verdict is admitted. A cell with any disagreement or model split is **not discarded**: its disputed items go to human adjudication (`logs/flip_adjudication_sheet.csv`). The cell is then admitted if every final label (the human's where adjudicated, the models' otherwise) equals the fixed verdict, and rejected otherwise. Discarding a demonstrably correct fix on one model error would leave a known-wrong parse in the headline. A rejected fix that is revised needs a fresh draw.
- **Why direction is stratified:** errors in opposite directions cancel in aggregate and still corrupt Type A.
- **Result (2026-11-17): 111 / 111, all ten cells admitted, by model consensus.** Three independent model runs returned identical labels on every item: 70 positive, 39 negative, 2 no_verdict, with no blanks. The runs are Gemini, DeepSeek and Qwen (`data/external/flip_labels/`, SHA-256 prefixes ba350ea4250e, 43c27c1dfddc and 60bb8243dc28). No content of any item text was altered; Qwen's file collapses double spaces in 8 items. **This is model consensus, not human validation.** The unanimous label equals the fixed verdict on all 111 items, so no item went to adjudication (`outputs/tables/flip_validation.json`, final). The labels include the trap rows: the first-parenthetical-only rule (F055, F063, F067), the 0% vs sub-50% hemolysis split and the ordered DRAMP rules. The bound- and error-bar fixes are admitted.
- **Scope: the exercised clauses only.** The result shows agreement between the parser and the readers on the clauses the sheet exercised. It does not validate the pinned rule set as a whole and is not cited as doing so. No item carries a `>X` bound below the 4-unit floor, so the floor clause was never exercised, and it turned out never to have run (§31).
- **Methods appendix: written rationale.** Qwen wrote per-row rationale on 40 items, covering every trap row (F055, F063, F067, F070, F079, F086, F088, F099, F106; `data/external/flip_labels/qwen.csv`). This is independent written evidence that the pinned rules can be applied without ambiguity by a reader with no access to the parser.

No composed figure is quoted until then.

**Headline reporting, once admitted.** The paper reports:
- the corrected count from ref-3;
- ref-2's 861 as superseded, with the delta stated;
- the span of the count across defensible parsing configurations (spelling, bound and error-bar fixes on or off; bare-term reading broad or strict).

861 was never precise to ±6. The sensitivity of the count to extraction choices is itself a finding: it is the paper's argument applied to our own pipeline.

---

## 8. Limitations (labelling and validation)

- **The antibacterial axis has no human validity bound yet.** The auditor applied the strict bare-term reading on all 12 bare-term records, so antibacterial agreement (18/30) is not a validity figure. Parser antibacterial precision (1.000 vs consensus) rests on model consensus. The one-axis sheets meant to bound it were halted as circular (§10).
- **No DRAMP(+) cell is corrected for parser precision.** There is no non-circular precision instrument for the antibacterial, antifungal or antiparasitic activity terms (§10). Activity-term extraction is a string match, audited by code inspection and constructed cases; the hard-case sheet (§13) covers the cases where the parser makes a judgment.
- **A share of the headline is intra-DRAMP** (§11): 41 of 127 antifungal and 53 of 566 antibacterial Type A DRAMP(+) contradictions have DRAMP's own evidence all-bound on that axis.
- **Clipped fields exist in the sources** (§12): 5 DRAMP and 2 dbAMP evidence fields end inside a measurement.
- **Type A is category (a) only** (§0, §33). Type A was formerly counted over every same-organism cell, including (b) and (c), against the study lead's definition. In the ref-3 candidate it is 393; (b) is 105 and (c) is 432. (c) is defined *in these three databases, at these snapshot dates, as our parser extracts them*. The 247 (b2) cells the typer manufactured are removed (§20).
- **Three dimensions of absent metadata: salt, pH and assay method** (`condition_coverage.py`; DBAASP V4 snapshot, 138,596 MIC rows). Each could explain a coexisting value and bound on the same strain, and the source rarely or never records it.
  - *Salt:* salt type is filled on 5.0% of MIC rows and salt concentration on 4.3% (5.0% with either).
  - *pH:* 0.9%.
  - *Assay method:* 0%. The activity rows in our pull carry no assay-method field at all. Puxeddu *et al.* (2025, *Antibiotics* 14:848) show why it matters. They tested extracts, ionic liquids and antibiotics, not AMPs. Some showed no inhibition even at the highest concentration tested by disk diffusion, yet gave measurable MICs by agar or broth dilution, with differences above 20-fold. The authors conclude such method-dependent discrepancies "are likely not artifacts".
  - So the hypothesis that a bound standing against a value records a change of assay method rather than a disagreement is **unfalsifiable in our data**: the source does not record what a test would need.
  - The same gap leaves the 955 same-strain pairs with identical recorded conditions unresolved (§0).
- **DRAMP's Activity assignment rule is undocumented** (§11). The mechanism stated here is our inference from the all-bound rates.
- **dbAMP's 98 hemolytic labels have undetermined provenance** (§16). None traces to a measurement, and the card flag is uninformative. They support 8 Type U cells in ref-2 and are removed at ref-3 (Type U 1,654 → 1,646).
- **Unused dbAMP mammalian-cell values** (§16): 308 non-cancer and 1,530 cancer-line entries in Targets (ref-2 classifier counts) are not ingested. Ingesting them would make the cytotoxic axis three-database; that is the stated extension.
- **The cytotoxic axis is DRAMP + DBAASP** (§16). dbAMP has no cytotoxicity field, and its mammalian-cell values inside Targets are not ingested.
- **Coverage differs by source and axis** (§15). Only 38% of dbAMP entries carry any measured target value; every count should be read against §15.
- **The hemolytic and cytotoxic bounds are 0.886, from n = 30.** That rules out a large shared blind spot, not a small one. The hemolytic figure is contingent on DRAMP33019 (§6).
- **Three known DRAMP rule gaps ship unfixed in ref-3, with a measured effect of zero on every conflict figure** (`rule_gap_effect.py`). Of the five gaps in §4, the admitted token fixes recover DRAMP33723 and DRAMP33727. Three remain known-wrong:
  - DRAMP29134: the hemolysis value `(LC50=110 µM)` is stripped, so the parser gives no verdict where the consensus says positive;
  - DRAMP32029: "very low hemolytic activity" gets no verdict where the consensus says negative;
  - DRAMP30627: "No cytotixic" gets no verdict where the consensus says negative.

  Replacing the two hemolysis verdicts with the consensus verdicts adds DRAMP hemolytic assertions (+9 negative, +1 positive, one per listed organism). Type A, B and U, Type A after (b2) removal, and the 169 hemolytic cells are all unchanged. The cytotoxic axis emits no assertion into the conflict table, so DRAMP30627 cannot move a conflict count. The parser-vs-consensus scores carry them as known errors: hemolytic 163/165 with the token fixes, cytotoxic 162/163.
- **DRAMP33019 is deferred.** It is one record on the adjudication track (§4) and affects no headline figure.
- **Two config rules are stated but read by no code** (`config_rule_checks.py`; found by the config audit, §32). Neither moves a figure:
  - `conflict_typing.organism_match_level: "species"`. The code matches at species level but falls back to the genus when either side lacks an epithet. 41 headline Type A cells, all antiviral, match at that fallback, on the words "hepatitis" and "vesicular". All 41 name the same virus on both rows (hepatitis C virus, 31; vesicular stomatitis virus, 10). The mechanism would pair hepatitis B with hepatitis C if both occurred.
  - `sequence.lowercase_means_d_form: {dbaasp: true, dramp: false, dbamp: false}`. The code keys sequences case-sensitively for every source. 448 DRAMP and 343 dbAMP sequences contain lowercase; 275 and 140 of them already match another source exactly, and examples such as `ILkWKWkWWkWRR` read as D-residue variants. The config's claim looks wrong and the code's behaviour right: ignoring case would merge 57 DRAMP and 7 dbAMP sequences into their L-form counterparts. The config text is corrected at ref-3.
- **The effect on reported performance is measured for one baseline, not for the leaderboard.** QMAP releases labels and per-split summary metrics but no per-label predictions, so the published metric cannot be *recomputed* with and without the contaminated labels (repository checked 2026-11-22: `eval_prev_works/*/results/*.csv` hold one row per split and property; the only per-peptide tables are the Cai *et al.* method's own dataset; the HuggingFace release holds labels only). One leaderboard method was therefore re-run and the effect measured directly (§1b): `Linear`, *E. coli*, reproduced to 1.6 × 10⁻⁵. Controlling for the binary bound-derived indicator, Pearson falls from the published **0.3607 to 0.295**, and **28.4%** of the prediction-label covariance is between-group rather than within either group (§1b). The two subsets' own correlations are indistinguishable (0.300 and 0.299), so no claim rests on comparing them. What this does **not** cover: the other leaderboard methods, the other species and HC50. `Linear` was chosen because it is the only deterministic entry, and it is also the weakest (Pearson 0.36 against 0.53 and 0.54), so the effect on the stronger neural methods is unmeasured; they fix no seed, so measuring them needs repeated fits to separate the effect from training variance. Nor is the whole −0.051 claimed as contamination: magnitude matching attributes roughly two thirds of it to range restriction (§1b).
- **κ measures consistency of applying our definitions, not their correctness** (§1). No result here validates the thresholds.
- **One auditor.** There is no inter-human agreement figure.
- **ref-2 token handling is wrong in identifiable places** (§7, §7b, §7c). The ref-2 headline of 861 is therefore not the reported figure. The token fixes are admitted by model consensus (§7c); the corrected figure waits on the floor sheet (§31) and the ref-3 freeze.
- **dbAMP Targets granularity.** A segment such as `Gram-positive bacteria: A (MIC…), B (MIC…)` is parsed as one assertion carrying only its first measurement. Not yet measured.
- **The organism classifier was unvalidated in ref-2** (§17). An exhaustive audit against NCBI Taxonomy and Cellosaurus found fungi, viruses, nematodes, oomycetes, archaea, erythrocytes and assay prose filed as bacteria by default, and bacteria filed as virus or mammalian cells. ref-2 figures stand as published under ref-2. The fixed map changes Type A by +2 (861 → 863), withdraws the bare-term intra-record rate, and is applied at ref-3.

---

## 9. Errata and work queued for ref-3

ref-3 must land before submission.
- `config.yaml` comments (ref-1, ref-2): "two independent labellers … (kappa 0.47)" → the unpinned labellers agreed with each other (κ 1.00); 0.47 was labeller vs the parser's rule.
- The bound- and error-bar fixes in `src/conflict/bounds.py`: **admitted, all ten cells, 111 / 111** (§7c).
- **The 4-unit floor never ran** (§31). `negative_assertion_min_concentration` is nested under `dramp_activity_terms` in `config.yaml` but read from `thresholds`. Moving it is a config change that moves the headline, and it waits on the floor sheet.
- Misspelled activity terms (§7), moved into config.
- The `Non-antimicrobial` ruling pinned in config with its justification.
- The five DRAMP rule gaps (§4): two are recovered by the admitted token fixes. Three are deferred, with a measured effect of zero on every conflict figure (§8).
- DRAMP33019: deferred. It is one record on the adjudication track and affects no headline figure.
- Config text corrected to match behaviour: `organism_match_level` (species, with genus fallback) and `lowercase_means_d_form` (case-sensitive keys for every source), alongside moving the floor key (§31, §32).
- Remove `dbAMP_Hemolytic.fasta`, `dbAMP_Cytotoxin.fasta` and `dbAMP_Cytolytic.fasta` from the dbAMP activity map (§16): Type U −8, nothing else moves.
- When the cytotoxic axis is emitted, ingest DBAASP non-erythrocyte rows and DRAMP's Cytotoxicity column only: a two-database axis.
- Fix the mammalian-cell pattern to match the plural `RBCs`: 30 dbAMP erythrocyte segments currently filed as antibacterial (§16); 0 conflict cells move.

---

## 10. One-axis precision sheets — HALTED (circular frames)

**What was built.** Two sheets, antibacterial (n = 80 from 546) and antifungal (n = 60 from 121). Each frame selected DRAMP records whose Activity field contains an explicit axis term, on sequences carrying a Type A DRAMP(+) contradiction. The labelling instruction asked whether the record asserts the activity.

**Why they were halted.** The selection rule and the labelling instruction were the same term test. Human-vs-parser agreement was therefore fixed by construction. The sheets measure string-match execution and cannot produce a precision bound. This is the same failure as the pinned-definition κ (§1): a test whose answer is fixed by its own selection rule.

**What is kept.**
- **Antibacterial:** returned with 80 of 80 rows labelled positive. Reported only as a weak check against gross extraction failure in the trivial stratum, with the circularity stated (`axis_sheet weak-check`, `outputs/tables/antibacterial_sheet_weak_check.json`). No Wilson bound is quoted, and nothing is fed to `headline_correction`. The study lead's count was 55 labelled; the returned file holds 80 labelled rows, recorded as returned.
- **Antifungal:** cancelled, unlabelled.
- **Headline correction:** reports every DRAMP(+) cell uncorrected. Each axis's precision would apply only to that axis, but no non-circular instrument exists yet.
- **Reconciliation (566 vs 654), kept for the record.** 654 = 522 antibacterial + 123 antifungal + 9 antiparasitic, all DRAMP(+) vs DBAASP(−). 566 = 522 vs DBAASP + 44 vs dbAMP, antibacterial only.
- **Clustering, for the record.** There were 77 distinct evidence texts in the 80 antibacterial rows and 57 in the 60 antifungal rows. DRAMP03591, DRAMP21052 and DRAMP21183 appeared in both sheets, on different axes, which was correct. No interval follows from either sheet.

**Why this generalises.** Activity-field term extraction is a string match. It is audited by code inspection and constructed test cases: the term list is in config, the matcher is about ten lines, and its failure modes are enumerable (negation, scoping, misspelling, tokenisation). Human labelling belongs where the parser makes a **judgment**, not where it matches a literal. That is what the hard-case sheet (§13) does.

**Activity field governs — as a definition, not a scoring rule.** A DRAMP record asserts activity on an axis when its Activity field names that axis, even when every measurement on that axis is an unreached bound. This is the definition of the contradiction measurement. It is what makes "label unsupported by its own evidence" (§11) a well-defined quantity. It is not a basis for scoring extraction precision; that reasoning produced the circular frames.

---

## 11. Intra-record contradiction — a DRAMP label unsupported by its own evidence

**Definition** (`src/validate/intra_record.py`): the Activity field names the axis, the record carries at least one measurement against an organism of that kingdom (parsed from Target_Organism by `src/conflict/dramp_evidence.py`), and **every** such measurement is an unreached bound. This needs no human labels and is unaffected by the halt. Kingdom comes from the section header first (`Fungi:`, `Yeast:`, `Gram-negative bacteria:`), then from the organism name.

**Sample check.** The parser reproduces the study lead's antifungal list exactly: 17 of 60, the same 17 records. On antibacterial it finds **4 of 80**, accepted over the earlier 3. The fourth is DRAMP18201, whose sole evidence is `Staphylococcus aureus ATCC 29213 (MIC >31.59uM)`, with no section header and a space before `>`; the earlier pattern required a section header.

**Corpus-wide (DRAMP primary; the patent file has no evidence field):**

| Entry type, axis, claim | Claims | With on-axis measurement | All bound | % of claims | % of measured |
|---|---|---|---|---|---|
| general, antifungal | 1,852 | 937 | **49** | 2.6% | **5.2%** |
| general, antibacterial, explicit term | 4,238 | 2,407 | **73** | 1.7% | **3.0%** |
| general, antibacterial, bare `Antimicrobial` | 6,675 | ~~235~~ **8** | ~~57~~ **0** | — | **withdrawn (§17)** |
| clinical, antibacterial | 48 | 6 | 1 | 2.1% | — |
| clinical, antifungal | 9 | 0 | 0 | — | — |

Every all-bound record also meets the 4 µM / 4 µg/ml floor, so these are informative inactivity claims, not trivially low bounds.

**The 28% does not hold corpus-wide.** The antifungal rate is 5.2% of measured claims. The sample's 28% came from a frame conditioned on a Type A contradiction, i.e. on another database already holding a negative, so it was enriched for inactivity by construction.

**Where it does hold is inside the headline.** Of the ref-2 Type A contradictions with DRAMP on the positive side:

| Axis | Type A DRAMP(+) | DRAMP contradicted by its own evidence | Supported | No on-axis measurement |
|---|---|---|---|---|
| antifungal | 127 | **41 (32%)** | 69 | 17 |
| antibacterial | 566 | **53 (9.4%)** | 438 | 75 |

For a third of the antifungal contradictions, the cross-database conflict already exists inside DRAMP. DRAMP's own record shows the inactivity that the other database records, and the conflict is a DRAMP label contradicting DRAMP's evidence.

**What DRAMP documents, and what is our inference.**

*The assignment rule is undocumented.* Neither the DRAMP 3.0 descriptor (Shi et al., *Nucleic Acids Res* 2022, 50:D488, PMID 34390348) nor DRAMP 4.0 (Ma et al., *Nucleic Acids Res* 2025, 53:D403, PMID 39526377) states a rule for assigning the Activity field. Both describe the database as manually annotated. Neither says anything about organism classes that were tested and found inactive. The absence of a published assignment rule for the field that drives every downstream label is itself reportable.

*Our inference, not DRAMP's documented practice.* The all-bound rate on measured claims is 5.2% for antifungal and 3.0% for explicit antibacterial. From those rates we infer that the Activity field may record what was *tested* rather than what was *found*, e.g. a fungal breadth check tagged `Antifungal` after finding nothing. That is an inference from our counts; DRAMP does not say it.

> **Withdrawn (2026-11-03):** a bare-`Antimicrobial` rate of 24.3% (57 of 235) and the "least specific claim, least supported" ordering it gave. Every one of the 57 "bacterial" measurements was an antiviral assay written as prose: HIV-1 integrase ("Inhibition of 3′-processing catalyzed by integrase") and hepatitis-B antigen assays. The ref-2 classifier defaulted these to bacteria. Under the fixed map, only 8 bare-term records carry a bacterial measurement, and none is all-bound (§17).

*Two citable supports.*
- DRAMP 3.0 states that its new entries include "some peptides with insignificant antimicrobial activity" (Results, *New entries*). Inactive peptides are admitted by design.
- DRAMP 4.0 documents its update rule (Methods, data update): when a new reference reports an existing sequence with the same modifications, the new reference's activity, cytotoxicity, hemolytic activity and stability data are added to the existing entry. No reconciliation step is described. This is a documented mechanism by which one record can come to hold contradictory evidence.

*DRAMP 4.0 also states that each updated entry is double-checked by a different person.* That claim is reported alongside our defect counts: 180 corpus records contradicted by their own evidence (§11), 5 evidence fields clipped inside a measurement (§12), and 8 IC50 values duplicating hemolysis percentages in one paper (§4).

*The merge policy does not explain what we observe.* If merging references drove intra-record contradiction, contradicted records would carry several references more often than other measured claims. They do not:

| Claims with an on-axis measurement | Contradicted records with >1 reference | All measured claims with >1 reference |
|---|---|---|
| general, antifungal | 7/49 (14.3%) | 143/937 (15.3%) |
| general, antibacterial, explicit | 2/73 (2.7%) | 286/2,407 (11.9%) |
| general, bare `Antimicrobial` | withdrawn, artefact (§17) | — |

Most contradicted records cite a single reference whose own data shows no activity. The merge policy is a documented cause; it is not the observed one. **DRAMP33019 is not covered by it either.** That record has one reference (PMID 20708052), and the duplicated IC50 recurs in all 8 such records from that same paper, so it is a within-paper transcription pattern, not a merge.

As a corpus-wide prevalence the effect is a few percent. As a share of the contradictions the paper counts, it is a third of the antifungal headline: a label published without supporting evidence, inside a single database, before any cross-database propagation.

---

## 12. Clipped evidence fields

DRAMP18491's Target_Organism ends `Staphylococcus aureus (MIC= 1.81`, with no unit and an unbalanced bracket. **The clip is in DRAMP, not in our pipeline.** The bulk xlsx cell is 57 characters, and DRAMP's own record page ends at the same point. Every evidence field on every sheet we wrote equals the raw DRAMP text (`field_integrity.py`, `sheet_fidelity`: 0 mismatches across 8 sheets).

Corpus-wide (`outputs/tables/field_integrity.json`):

| Source, field | Fields | Unbalanced brackets | Clipped inside a measurement | Fields with a unit-less measurement |
|---|---|---|---|---|
| DRAMP general, Target_Organism | 11,683 | 54 | **5** | 115 |
| DRAMP general, Hemolytic_activity | 11,679 | 1 | 0 | 12 |
| DRAMP general, Cytotoxicity | 11,686 | 7 | 0 | 1 |
| DRAMP general, Activity | 11,686 | 2 | 0 | 8 |
| DRAMP clinical, Target_Organism | 94 | 0 | 0 | 4 |
| dbAMP, Targets | 17,816 | 22 | **2** | 255 |

**What the unit-less fields mostly are.** Unusual units the pattern does not list (`AU/μg`, `0.01X10-6 M`, `pmol/ml`), paired values sharing one trailing unit (`IC50=50, >50 µg/ml`), and stray spaces (`0. 5 µg/ml`). Counts are upper bounds.

**Effect on the conflict table.** The ref-2 typer reads only organism names from DRAMP's Target_Organism, so a clipped DRAMP value cannot change a verdict. The two clipped dbAMP fields end with no value at all (`MIC =`, `EC50: 0.29` with no closing bracket). Both fall through to positive listings, the same path as §7b.

---

## 13. Hard-case sheet (`logs/hard_case_sheet.csv`)

**Dropped (2026-11-17, study lead).** The sheet can affect at most three cells, which does not justify the round trip. It is not labelled. Its n-run adjudication path is reused by the floor scorer (§31).

**Labelling route (superseded).** The sheet goes to the same two model labellers as the flip validation, under the same protocol, with only disagreements sent to human adjudication. The resulting precision is therefore *model consensus with human adjudication of disagreements*. It is reported under that name and not as a human-validated figure: the standing rule keeps model labels out of the human ground-truth path (§1). The scorer's n-run path (`hard_case_sheet.py consensus`) reads every run in `data/external/hard_case_labels/` and keeps unanimous rows. Disputed rows go to a blank adjudication sheet (`logs/hard_case_adjudication_sheet.csv`, no model labels shown). Once the human file covers them, it scores under that provenance label. It was self-tested on synthetic runs before use.

**Frame:** where the parser's verdict is not a plain term match. DRAMP primary, antibacterial and antifungal axes. Population sizes were recorded before drawing (`logs/hard_case_manifest.json`):

| Stratum | Definition | Population | Already labelled | Eligible | Drawn |
|---|---|---|---|---|---|
| S1 | Activity token negates or scopes an axis term (`Non-antimicrobial`, `Antibacterial(membrane)`, `Anti-candidal`, `Antiendotoxin(bacterial membranes)`) | 13 | 7 | 6 | 6 |
| S2 | misspelled axis term the parser misses (the 41) | 41 | 0 | 41 | 20 |
| S3 | explicit axis claim; evidence lists organisms, none of that kingdom | 135 | 2 | 133 | 20 |
| S4 | parser not positive, but the claim appears outside Activity (an on-axis measured value, or the axis named in Comments/Title) | 249 | 20 | 229 | 20 |

**Design.**
- **Allocation:** equal, at most 20 per stratum, so no stratum is swamped. Seed 20261105, 66 rows.
- **Exclusions:** records in the 166 sample, the human audit, and both halted sheets.
- **Bare `Antimicrobial` is excluded from S3.** It is the definitional broad/strict split, not an extraction judgment.
- **Full-width-comma tokens are excluded from S1.** They still resolve by substring match.

**Header.** It states that the parser may be wrong on any record. It does not say the records were selected for containing a term.

**Scoring — never pooled.** Inclusion rates are 100% (S1), 49% (S2), 15% (S3) and 8.7% (S4). Pooling the 66 rows would over-weight S1 about 6× and under-weight S4 about 2×.
- Each stratum is reported on its own.
- A combined figure, if needed, is the stratified estimate with expansion weights N_h/n_h (1.00, 2.05, 6.65, 11.45), with stratified variance and a finite-population correction.
- Precision uses the stratified ratio estimator with linearised variance.
- No plain Wilson interval is computed on the 66 (`hard_case_sheet score`).

**Hard-case share of the headline.** Of the 702 DRAMP(+) Type A cells:
- **2** rest only on records in the hard-case frame, and **1** more touches one;
- **690** rest only on easy-case records;
- **9** are antiparasitic, outside the frame.

Hard-case precision therefore applies to at most 3 cells, and the rest take the easy-case figure. On its own, a hard-case precision is a lower bound on overall precision, not an estimate of it, because hard cases are where errors concentrate by construction. The easy-case figure is a string match with no measured precision; it is audited by code inspection. The hard-case sheet's main value is characterising extraction errors, not correcting the headline. S2 and S4 errors are missed positives, which would *add* DRAMP(+) contradictions rather than remove them.

**Two labels per row:**
- `label_activity_field`: what the Activity field alone asserts. This scores extraction.
- `label_record`: what the record as a whole asserts (positive / negative / unlabelled / conflicting). This separates the Activity-field claim from the record's evidence.

The parser's verdict is in the manifest, not on the sheet.

---

## 14. Type A by conflict kind (`src/validate/headline_split.py`, ref-2 cells)

A single 861 invites reading every Type A contradiction as two laboratories measuring the same thing and disagreeing. Each contradiction is classified by what its **positive** side is:

| Kind | Meaning | Count |
|---|---|---|
| (a) evidence vs evidence | the positive side is a measured positive value | **326** |
| (b1) label vs all its own evidence | a DRAMP label whose record's on-axis evidence is all unreached bounds; the other database's negative agrees with that evidence | **94** |
| (b2) label attributed to an organism its own record shows inactive | a DRAMP record-level label, supported by values against *other* organisms, paired with an organism for which DRAMP's own measurement is a bound | **200** |
| (c) label without evidence for that organism | dbAMP FASTA membership or listing (115); DRAMP with no on-axis measurement (92) or none for that organism (25) | **232** |
| (u) unassessed | DRAMP antiparasitic labels; the evidence parser does not resolve that kingdom | **9** |
| | | **861** |

**(b1) is the ~94 reported earlier.** Inside DRAMP, the label contradicts every on-axis measurement in the same record. The databases agree on the measurement and differ only on DRAMP's label.

**(b2) is a property of our construction.** DRAMP's Activity field is a record-level claim, and DRAMP makes no per-organism claim. The ref-2 typer attaches that claim to every organism in Target_Organism. Take DRAMP00336, labelled `Antibacterial`. Its own entry for *Staphylococcus aureus* reads `MIC >80 µM`, and DBAASP's *S. aureus* row is negative. That yields a "same-organism" contradiction in which both databases record the same inactivity. Under activity-field-governs these 200 meet the definition, but they are not disagreements about that organism.

How to report them is a decision for the study lead. The options are:
- keep them as Type A with this split shown;
- move them to a separate "label granularity" class;
- redefine DRAMP's positive assertion as attaching only to organisms without a contrary measurement in the same record.

The typer is unchanged until that is decided.

**Organism level vs axis level.** (b1) and (b2) together are the 292 cells where DRAMP's own measurement for the matched organism is a bound. Of the 693 assessed DRAMP(+) cells:

| DRAMP's own evidence | Cells |
|---|---|
| a value for the matched organism | 282 |
| a bound for it, and every on-axis entry bound | 92 |
| a bound for it, values for other organisms | 200 |
| no measurement for it, values for others | 25 |
| no measurement for it, others all bound | 2 (counted in b1) |
| no on-axis measurement | 92 |

---

## 15. Per-axis, per-database coverage (`src/validate/coverage_table.py`)

Every count in the paper depends on what each database is able to say on each axis. A source that records a label but no measurement cannot contradict a measurement on the same footing. A source that cannot express a negative can only ever be the positive side. This table would have surfaced the cytotoxicity gap and the dbAMP hemolysis question at Phase 1. Counts are entries (records).

Snapshots: DRAMP Phase 1 2026-08-16 (re-pull 2026-11-03, §18); DBAASP v4.1.2 live pull 2026-08-27; dbAMP 3.0 built 2024-09-02, retrieved 2026-08-16.

| Source (entries) | Axis | Organism/cell-level measurement | Label only | Carries a negative | Format can express a negative | In ref-2 conflict table | Provenance |
|---|---|---|---|---|---|---|---|
| DRAMP primary (11,763) | antibacterial | 2,670 | 8,313 | 513 | yes: rare Activity negation; bounds in Target_Organism | yes, in two roles (see below) | curated label; re-published literature values; assignment rule undocumented (§11) |
| | hemolytic | 2,219 | — | 1,503 | yes | yes | curated free text re-publishing literature measurements |
| | cytotoxic | 1,562 | 89 | 731 | yes | no (deferred) | curated free text; Activity terms are labels |
| DBAASP (25,069) | antibacterial | 22,140 | — | 9,975 | yes | yes | curated measurement rows from literature |
| | hemolytic | 12,445 | — | 4,279 | yes | yes | curated measurement rows |
| | cytotoxic | 4,772 | — | ~800 (`>X` doses) | yes | no (non-erythrocyte rows not ingested) | curated measurement rows |
| dbAMP (35,600) | antibacterial | 12,853 | 4,311 FASTA-labelled with no measured bacterial target; 1,668 organism listed with no value | 5,056 | Targets bounds only; FASTA labels positive-only | yes | FASTA labels + Targets values; 99.1% of values on DBAASP-shared sequences mirrored verbatim (**re-published**) |
| | hemolytic | 0 on the hemolytic axis; Targets holds 20 erythrocyte values on 8 entries, **misfiled as antibacterial** (§16) | **98** FASTA labels | 0 | **no** (labels are positive-only) | yes: 8 Type U cells | undetermined (§16) |
| | cytotoxic | 0 ingested; Targets holds values on 308 entries (non-cancer mammalian cells) and 1,530 (cancer lines) | 128 toxicity-category labels | 0 | no field | ingested as labels, emits 0 cells | toxicity category, not an endpoint (§16) |

**DRAMP antibacterial plays two roles.** The *axis-level* assertion, that the record claims antibacterial activity, comes from the Activity label. The *organism-level* measurements are read separately from Target_Organism, by `dramp_evidence.py`, and they decide what kind of contradiction a cell is (§14). DRAMP's measurements are used. In 282 of the 326 category (a) cells, DRAMP is the measured positive side.

**Reconciliation of §14, exact:**
- DRAMP(+) cells: 702 − 94 (b1) − 200 (b2) − 117 (c, DRAMP) − 9 (u) = **282** in (a).
- The rest of (a): 326 − 282 = **44** = 21 dbAMP(+) + 23 DBAASP(+).
- Non-DRAMP Type A: 861 − 702 = **159** = 136 dbAMP(+) + 23 DBAASP(+).
- dbAMP(+) splits as 21 (a) + 115 (c) = 136, so 159 − 115 = 44 = the non-DRAMP part of (a).
- Every term is a count from `outputs/tables/headline_by_kind.json`.

**dbAMP is mostly label-only.** Only 13,586 of 35,600 cached entries (38%) carry any measured target value. 17,816 (50%) carry any Targets text, close to the paper's 18,408 AMP–target interactions; the rest carry an activity label and nothing else. This is load-bearing for category (c) in §14: a dbAMP label meeting a DBAASP measurement is usually a label with no evidence of its own, not a disagreement between measurements. **The 35,600 vs 35,518 discrepancy, resolved.**
- *Release and date.* The cached file is `download/3.0/dbAMP2024.zip`, downloaded 2026-08-16. Its zip members and the xlsx's internal created/modified timestamps all date it to **2024-09-02**. That is after the paper's "as of June 2024" count and before the paper was published (indexed 2024-11-16).
- *What the 82 are.* The curated series is exactly the paper's 35,518: IDs `dbAMP_00001`–`dbAMP_35518`, with no gaps. The other 82 rows are a separate `dbAMP_G0001`–`dbAMP_G0082` series, named "Designed AMP No. N", 81 of them with Source "Newly-designed". Each shares only a number with a curated entry, never the ID string or the sequence.
- *What they carry.* Their Targets are bare `Escherichia coli` listings with no value. They appear in no activity FASTA, none of their sequences occurs in DRAMP or DBAASP, and they produce **0** conflicts. `dbAMP3.fasta` holds 35,599 records; `dbAMP_G0082` is absent from it.
- *At ref-3* the G-series is excluded as designed, not curated. Coverage counts then use 35,518 entries; no conflict count moves.

---

## 16. dbAMP toxicity assertions: provenance, and the cytotoxic axis

**What the pipeline ingests.** dbAMP's bulk download carries toxicity only as activity-FASTA membership:
- `dbAMP_Hemolytic.fasta` (98 entries) is ingested as hemolytic;
- `dbAMP_Cytotoxin.fasta` (115) and `dbAMP_Cytolytic.fasta` (14), 128 distinct entries, are ingested as "cytotoxic".

Membership is a positive-only label: no organism, no cell type, no value, no negative. The bulk `pepinfo` table has no hemolysis, cytotoxicity or toxicity column at all (`dbAMP_ID, Name, Source, Tax, Uniprot, PDB, Targets, Seq`).

**What dbAMP documents.** The dbAMP 3.0 descriptor (Yao et al., *Nucleic Acids Res* 2025, 53:D364, PMID 39540425):
- describes **HemoFinder** as a machine-learning tool for *predicting* hemolytic activity and half-life, trained on an external set of 1,359 high- and 1,198 low-hemolytic peptides;
- reports **no count of curated experimental hemolytic annotations**;
- lists "toxic peptides" at **0.33%** of entries (≈117 of 35,518). That is close to the 115-entry Cytotoxin file, so the two plausibly correspond.

**What the cached records show.**
- *The card flag carries no provenance information.* Each web card has an "Experimental Evidence" field that the bulk download omits. It was read from every toxicity entry's card (224 distinct entries, `data/raw/dbamp/toxicity_cards.json`, fetched at one request per 400 ms on 2026-10-31). It was also read from a seeded control of 20 entries carrying measured MICs (seed 20261031) and from 3 entries with experimental PDB structures. Every card reads **NO**, including all 20 MIC-measured controls. **That is the basis of the ruling, and the reasoning is this.** An entry whose Targets field carries a measured MIC is, by any reading, experimental. A field that reads NO on all 20 such entries is not reporting the absence of experimental evidence; it does not discriminate at all. So the field is *uninformative*, not *negative*. Its NO on the hemolytic entries says nothing either way, and provenance has to rest on the record contents instead: none of the 98 hemolytic records holds a measurement.
- *The 98 hemolytic labels carry no measurement.* In the bulk data, none of the 98 `Hemolytic`-labelled records has a measured erythrocyte row. On the cards, `Hemolytic` appears only in the activity list. The one partial exception is dbAMP_15883, whose Targets reads `RBCs Source of Human (Hemolytic activity expressed as the initial rate (A/t, min-1) i.e. at above 100)`: a descriptive kinetic statement with no endpoint value. 18 toxicity cards match a potency pattern:
  - 3 Cytotoxin entries, the staphylococcal hemolysins dbAMP_22977–22979, give HD50s against the red cells of five species;
  - 10 give LC50s against *T. cruzi*, *E. coli* or cancer lines, not hemolysis;
  - 4 read "HC50 is present" with no value;
  - 1 is dbAMP_15883.
- *dbAMP does hold some measured hemolysis, inside Targets, and ref-2 misfiles it.* dbAMP writes erythrocyte targets as `RBCs Source of Human (HD50 =3.32±0.12mM)`. The mammalian-cell pattern in `axes.py` matches `\brbc\b`, which the plural `RBCs` fails, so ref-2 files these rows under the default axis, **antibacterial**. Unlike DBAASP's path, dbAMP's path applies no bacterial-measure filter. There are 30 such segments (20 carrying a value) on 8 entries. They create 30 antibacterial assertions (15 measured positive, 13 listings, 2 negative) and **0** conflict cells. An earlier statement in this file that Targets holds no erythrocyte value was wrong; it relied on the same classifier.

**Conclusion on provenance: undetermined, and not demonstrably measured.** The data cannot show the 98 hemolytic labels to be HemoFinder output. Nor can it show them to rest on a measurement: no value, no organism and no informative experimental flag exist for any of them. A label that cannot be traced to a measurement, contradicting a measurement, is not a cross-database label conflict. The same category error was ruled out for definitional vs extraction disagreement and for label granularity.

**Conflict cells they support (ref-2).** The 98 hemolytic labels support **8 cells, all Type U**: 7 dbAMP(+) vs DBAASP(−) and 1 dbAMP(+) vs DRAMP(−). All 8 rest on label-only entries. They support no Type A or B.

| dbAMP hemolytic assertion, by provenance | Entries | Conflict cells (ref-2) |
|---|---|---|
| FASTA label, no measurement in the record, flag NO | 98 | 8 (Type U) |
| FASTA label backed by a measured erythrocyte row in the same record | 0 | 0 |
| measured erythrocyte rows in Targets, misfiled as antibacterial | 8 entries, 30 segments | 0 |
| HemoFinder predictions | none in the bulk data | 0 | The 128 "cytotoxic" labels support **0 cells**, because no other source emits a cytotoxic assertion in ref-2.

**Ruling.** All dbAMP toxicity memberships are removed from the conflict table at ref-3. The effect on ref-2 counts is Type U 1,654 → 1,646 (hemolytic U 178 → 170); Type A and B are unchanged. ref-2 is frozen, so its tables still contain the 8 cells; this is stated wherever ref-2's U is quoted.

**The cytotoxic axis is a two-database axis: DRAMP + DBAASP.** dbAMP has no cytotoxicity field. Its Cytotoxin and Cytolytic categories classify a peptide as toxic; they are not measured cytotoxicity endpoints, and they are removed at ref-3. dbAMP's Targets column does incidentally hold mammalian-cell values: 308 entries against non-cancer cells (e.g. `RAW 264.7 (10% Killing=128µM)`) and 1,530 against cancer lines (ref-2 classifier counts; recomputed under the fixed map in §17). They are **not ingested, and that is a limitation, not a scoping choice to defend**: ingesting them would make the cytotoxic axis three-database. That is the stated extension. In ref-2 the cytotoxic axis emits no conflicts at all: DRAMP's cytotoxic assertions are deferred, and DBAASP's non-erythrocyte rows are not ingested.

---

## 17. Figures through the organism / cell-type classifier: recomputed under the fixed map

**The audit: exhaustive, not sampled.** Every distinct target string the pipeline classifies was enumerated with the ref-2 verdict and the rule that produced it (`classifier_audit.py`, `outputs/tables/classifier_audit_strings.csv`):

| Source | Distinct strings |
|---|---|
| DBAASP activity species | 8,240 |
| DBAASP cells | 232 |
| dbAMP Targets segments | 51,578 |
| DRAMP Target_Organism entries | 4,760 |

**The structural flaw.** ref-2's `target_axis()` never identifies a bacterium. "Antibacterial" is the default fall-through for anything no fungal, viral, parasitic or mammalian pattern matched: 6,504 DBAASP strings and 40,070 dbAMP segments reach it that way.

**Independent reference.** Each string was resolved against NCBI Taxonomy and, for cell lines, Cellosaurus (`taxonomy_reference.py`; cached; no project pattern used):
- genera directly;
- abbreviated binomials expanded through the corpus's dominant full form (≥ 90%);
- homonym genera at the binomial;
- unresolved strings by core name;
- cell lines by exact identifier.

**Misfiles found** (occurrence-weighted, ref-2 verdict vs reference):
- *Fungi as bacteria:* DBAASP 2,634 occurrences (*Botrytis*, *Alternaria*, *Rhizoctonia*, *Colletotrichum*, *Pichia*…) and dbAMP 2,234, including abbreviated `C. albicans`.
- *Viruses as bacteria:* MERS-CoV, HCoV-229E/OC43/NL63, H1N1, H7, DENV-1–4, FIV, SIV, vaccinia.
- *Bacteria as virus:* *Haemophilus influenzae* (151), which matches `influenza`.
- *Microbes as mammalian cells:* *Aeromonas* **vero**nii and *Kluyveromyces* (klu-y-**vero**-myces); the `vero` pattern has no word boundary.
- *Erythrocytes as bacteria:* dbAMP `RBCs Source of …`; the plural fails `\brbc\b` (§16).
- *Others as bacteria:* nematodes (*Haemonchus*, *Trichostrongylus*), insects (*Galleria*, *Acheta*), oomycetes (*Phytophthora*, *Pythium*), protists (*Trichomonas*, *Eimeria*) and archaea (*Haloferax*, *Sulfolobus*).
- *Antiviral assay prose as bacteria:* "inhibition of strand transfer catalyzed by integrase".

DBAASP's 232 cell strings were read in full: the erythrocyte selection is correct (25/25, no misses).

**The fixed map (ref-3 candidate, `src/conflict/organism_map.py` + `data/reference/organism_map_table.json`).** It replaces the whole function rather than patching instances. In order:
1. erythrocyte, plural included;
2. a "virus" word;
3. the NCBI table: 18 homonym genera resolved at the binomial or, failing that, to their single microbial kingdom; 1,492 abbreviation expansions; 40 misspelt genera, each reviewed;
4. 28 listed acronyms;
5. a microbial binomial or abbreviated binomial anywhere in the string (a string naming more than one kingdom is not placed);
6. only then the cell line, on the **whole field** (§25);
7. a host-species prefix or cell word;
8. the section header only if the organism itself did not resolve;
9. otherwise **unknown**. Antibacterial now requires a positive match.

The table holds 1,021 keys. Oomycetes are their own class (§24).

Taxonomy outranks DRAMP's headers. DRAMP files `C. albicans` and `HeLa cells` under "Gram-positive bacteria:", and that is a curation finding, not a classification to inherit. ref-2's DRAMP evidence parser was header-first, which contradicted this, so the fixed-map recompute now gives it the map's precedence. Every override is counted in §24.

**Agreement of the fixed map with the reference:**

| Source | Agree (occurrences) | Disagree |
|---|---|---|
| DBAASP | 180,555 | 0 |
| dbAMP | 96,997 | 308 |
| DRAMP | 19,535 | 21 |

The dbAMP disagreement rose from 284 because the reference carries the same first-token error the precedence fix removed: 268 dbAMP occurrences are strings the reference calls a mammalian cell line and the map now places as bacteria (`MIC for Escherichia coli …`). The rest include the reference's own header strip splitting `E. coli O157:H7` at the colon. Residual `unknown`: DBAASP 57, dbAMP 657, DRAMP 1,185 occurrences, mostly assay prose and non-organism notes.

**Validation against ete NCBITaxa** (`ete_validation.py`, `outputs/tables/ref3_orgmap/ete_validation.json`). QMAP determines bacterial species "using the ete4 package with NCBITaxa", which is a citable precedent for this map's default inversion: a positive taxonomic match is required, and nothing falls back to antibacterial. ete4 does not build on this platform (no Windows wheel; Cython compile error), so ete3's `NCBITaxa`, the same taxdump name resolution, was used (taxdump retrieved 2026-11-03, hash in `data/raw/ncbi/manifest.json`).

*Library and database that produced the final figures:* ete3 3.1.3 and `~/.etetoolkit/taxa.sqlite`, built 2026-11-03 (SHA-256 `6703c6ee66fa7aae439ddfb2ebece7ba0dda224b79cdac8f334e8de820e987d7`). During the 2026-11-17 regeneration, ete3's default auto-update downloaded a new taxdump. It failed before replacing the database (a Unix `rm` call on Windows). The figures are identical before, during and after that run: 290,281 agree, 263 disagree, 34,178 unresolvable, 30 residue rows. Each run regenerated the residue table rather than re-stamping it. Auto-update is now disabled (`NCBITaxa(update=False)`). The map was validated rather than replaced: ete resolves only Latin names, and cannot place the cell lines, virus acronyms and assay strings the map also has to handle.

| Source | Agree (occurrences) | Disagree | ete cannot resolve the name |
|---|---|---|---|
| DBAASP | 178,656 | 2 | 14,479 |
| dbAMP | 94,975 | 224 | 10,170 |
| DRAMP | 16,650 | 37 | 9,529 |

**Residue, all 263 disagreeing occurrences** (290,281 agree):
- 254 (21 strings) are validator artefacts: the first word of "Herpes simplex virus" and "Avian … virus" resolves in NCBI to a metazoan name (*Herpes*, taxid 3065876; "avian", the common name of taxid 8782). The map's antiviral verdict is correct.
- 6 are the map saying `unknown`: *Gibberella saubinetii* (4) and `Archaea: Sulfolobus solfataricus …` (2). Conservative.
- 2 are multi-organism lists containing a virus, which the map assigns to antiviral (`Bacillus, herpes simplex virus.`).
- 1 is on the reference side (`Morganella morgannii`, a misspelled name under a homonym genus; the map's antibacterial verdict comes from the Gram-negative header).

**ete agreement cannot validate the cell rule.** The strings the rule fired on wrongly never resolve in ete, so they land in "ete cannot resolve the name" and can never appear as disagreement. The rule has its own validation (§25).

The validation found three real map bugs in its first pass (abbreviated homonym genera, `P. falciparum`-infected RBC, bracketed prefixes), and two wrong-axis errors in a later pass (`100 mM NaCl: Escherichia coli DH5a` → mammalian; the fungus `Polystictus versicolor` → other). All are fixed in the figures below.

**Every figure in this file that passes through the classifier, recomputed** (`recompute_orgmap.py`; each producer run in a fresh process; ref-2 tables untouched; token fixes NOT applied, so this isolates the map):

| Figure | ref-2 | ref-3 candidate (fixed map + note rows, §26) |
|---|---|---|
| Same-organism (formerly 'Type A') / B / U cells | 861 / 596 / 1,654 | **1,101 / 675 / 2,247** |
| Type A / B / U sequences | 745 / 576 / 1,499 | 927 / 654 / 1,882 |
| Sequences in ≥ 2 sources | 16,011 | 16,114 |
| Type A rate | 4.653% | 5.753% |
| Type A DRAMP(+) vs DBAASP(−) | 654 | 712 |
| Type A same-paper | 488 | 527 |
| dbAMP self-contradiction sequences | 1,720 | **1,748** |
| Strict reading: Type A / Type B sequences | 856 / 297 | 1,099 / 374 |
| Kinds (a) / (b) / (b1) / (c) / (u) | 326 / 292 / 94 / 234 / 9 | 389 / 303 / 99 / 400 / 9 |
| Hard-case-only DRAMP(+) cells | 2 | 2 |
| Intra-record antifungal all-bound / measured | 49 / 937 | 50 / 940 |
| Intra-record explicit antibacterial all-bound | 73 | 69 |
| Intra-record bare-term all-bound | 57 | **0** (artefact; §11) |
| Type A own-evidence contradicted, antifungal / antibacterial | 41 / 53 | 43 / 56 |
| Coverage: DRAMP / DBAASP / dbAMP antibacterial measured entries | 2,670 / 22,140 / 12,853 | **2,427** / 21,605 / 12,519 |
| Coverage: dbAMP antibacterial label-only | 4,311 | 4,378 |
| dbAMP non-cancer / cancer-line mammalian values | 308 / 1,530 | **382** / 1,533 |
| dbAMP hemolytic Type U cells | 8 | 8 |
| dbAMP bound gap: Type A with bounds read | 867 | 1,106 |
| Misspellings corrected: Type A | 863 | 1,103 |
| Positive wins: all measurements negative (§0) | 670 | 976 |
| Bounds as measurements: pure-bound DBAASP pairs / Type A with a bound negative (§0) | 16,291 / 789 | 16,053 / 784 |
| Same-organism cells, (b2) removed (formerly the 'Type A headline'; C2 in §33) | 661 | 895 |
| **Type A = category (a)** (§33) | 328 (C1) | **389** (C2) |
| Same-organism cells, ref-2 note filter, (b2) removed (C1) | 661 | 659 |
| Hard-case populations S1 / S2 / S3 / S4 | 13 / 41 / 135 / 249 | 13 / 41 / 135 / 249 |
| Cytotoxic-axis conflict cells | 0 | 0 |

**What moves, and why.**
- *Same-organism cells are robust to the classifier:* with the map alone they go 861 → 863. The note rows (§26) then take them to 1,101 before (b2) removal. Type A in the sense of §0 is category (a) (§33). Misfiled targets mostly moved assertions between axes that do not conflict, or out of every axis.
- *Not robust:* any figure that counted "bacterial measurements" by the default:
  - DRAMP antibacterial measured entries (−243, chiefly antiviral assay prose);
  - the bare-term intra-record rate (57 → 0);
  - the dbAMP non-cancer mammalian count (+74, cell strings now recognised).
- *The cytotoxic axis's zero-conflict result is unchanged.* It rests on ingestion (no cytotoxic assertion is emitted), not on the classifier.
- *The DBAASP genus leak* reported earlier as "4,714 rows, 2.94%" is superseded by this audit's occurrence-weighted figures (fungi as bacteria: DBAASP 2,672 rows) and by the fixed map.

Coverage rows count DBAASP measured entries from the raw file and do not include the note rows. Apart from the note rows, these are the ref-3 candidate figures for the classifier. ref-3 composes them with the admitted token fixes (§7c) and the dbAMP toxicity removal (§16).

---

## 18. Source snapshots, the DRAMP re-pull, and DRAMP 5.0

**Snapshot dates (every figure in this file names its snapshot):**

| Source | Release | Built / retrieved | Records |
|---|---|---|---|
| DBAASP | **V4** by counts and schema (5 of 6 comparable counts match the paper's August 2026 snapshot; MD-trajectory entries 9,070 vs > 9,200; `dbaasp_version_check.py`), site asset 4.1.2; V4 paper received 14 Sep 2026, online 31 Oct 2026 (Pirtskhalava *et al.*, gkag1050) | live pull completed 2026-08-27; **no historical snapshot exists**. v3 (~15,700 entries per the V4 paper) is not held; QMAP used v3 | 25,069 |
| dbAMP | 3.0 | file built **2024-09-02**, retrieved 2026-08-16; the current release (there is no dbAMP 4.0) | 35,518 curated + 82 designed |
| DRAMP, Phase 1 | 5.0 (homepage) | retrieved **2026-08-16** | general 11,687 / patent 18,715 / clinical 96 |
| DRAMP, re-pull | 5.0 | retrieved **2026-11-03** 10:59 UTC (`data/raw/dramp_snapshots/2026-11-03/`) | general **12,784** / patent 18,715 / clinical 96 |

All ref-2 figures use the Phase 1 DRAMP cache. Both DRAMP snapshots are kept.

**Withdrawn framing.** No conflict is reported as a "propagation failure". Establishing that dbAMP failed to adopt a DBAASP correction would need DBAASP's 2024 state, and DBAASP was only ever pulled live. dbAMP is not behind: its 2024-09-02 build is its current release. §19 replaces that framing with a measurable partition.

**The DRAMP re-pull, diffed against Phase 1** (`dramp_snapshot_diff.py`, `dramp_snapshot_conflicts.py`):
- *General:* +1,097 IDs and 0 removed. Columns are unchanged except that `half_life` was dropped; there is no new structured-activity column. Fields changed on shared IDs: Target_Organism 422, Hemolytic_activity 48, Activity 42 (plus non-evidence fields).
- *Patent:* 18,715 records, the same IDs; only Abstract (56) and Also_Publication_As (47) changed. *Clinical:* byte-identical.
- *Conflict table, ref-2 typer unchanged, only DRAMP's directory swapped:*

| | Phase 1 | Re-pull | Added | Removed | Changed kind |
|---|---|---|---|---|---|
| Type A | 861 | **860** | 0 | 1 | 0 |
| Type B | 596 | **642** | 46 | 0 | 0 |
| Type U | 1,654 | **1,676** | 23 | 1 | 0 |

45 of the 46 new Type B cells are DRAMP(+) vs DBAASP(−) antibacterial. The 1,097 new records add no Type A contradiction.
- *Unexplained:* DRAMP's update log records "updated 140 general data" (2026-10-19) between the two snapshots. 1,097 IDs were added. The log does not account for the rest; **unresolved**.

**DRAMP 5.0.** Ma T, Huang Y, Liu H, *et al.* DRAMP 5.0: an update integrating sequence and structure in a novel FASTS format for AI-driven design of antimicrobial peptides. *Nucleic Acids Res*, advance article 2026-10-15, doi:10.1093/nar/gkag989, PMID 42876369.
- *Verified by this study:* the abstract (via Europe PMC) gives 32,296 entries, 2,036 newly added. Our re-pull reproduces the general / patent / clinical counts exactly: 12,784 / 18,715 / 96. Patent entries are 18,715 / 32,296 = 57.9% of the stated total.
- *Not verified by this study.* The full text is subscription-only and the publisher page is behind a bot check, which the pipeline does not pass. The following are recorded from the study lead's reading of the full text:
  - updates approximately every 2–3 months;
  - the original text-based activity annotations were parsed into structured records split by target-organism category;
  - target-organism classification uses an externally maintained reference file covering bacteria, fungi and other microorganisms, extended during curation;
  - no documentation of how original MIC units were converted to µM;
  - no evaluation of patent-entry quality;
  - Figure 1, a cross-database overlap analysis retrieved 26 August 2026: sequence-level only, excluding sequences over 100 residues and predicted AMPs.

**Limitations of DRAMP's documentation, as they bear on this study:**
- *The Activity-field assignment rule is undocumented across DRAMP 3.0, 4.0 and 5.0.* 3.0 and 4.0 are verified here from their full texts (§11); 5.0 is per the study lead's reading. That span is reportable: the field that drives every downstream DRAMP label has no published rule across three releases.
- *Unit conversion is undocumented.* How original MIC units were converted to µM is not documented in 5.0 (study lead's reading). This bears on our threshold comparisons across µg/ml and µM sources: the 4 µM / 4 µg/ml negative floor is configured per unit, never by conversion. It was not applied in ref-1 or ref-2 (§31).
- *Patent quality is not evaluated* despite patents being about 58% of entries. That supports this study's separate patent stratum (primary = general + clinical).
- *Sequence overlap is not label agreement.* DRAMP 5.0's Figure 1 compares databases at sequence level, excluding long and predicted peptides. This study compares *labels on shared sequences*: two databases can hold the same sequence and still disagree about what it does, which a sequence-overlap analysis cannot show.

---

## 19. Timing, measured: does the evidence predate the oldest snapshot? (`evidence_dating.py`)

Every PMID on either side of a contradiction is dated from NCBI PubMed (esummary pubdate), one authority for all three sources. The cut-off is the oldest snapshot, dbAMP's 2024-09-02 build. A contradiction is *pre-snapshot* if every PMID on both sides was published before 2024-09.
- *Type A* is dated by the PMIDs of the matched positive/negative pair.
- *Types B and U* carry no per-pair provenance in the typer, so the union of each side's assertion PMIDs is used; this is the looser measure.
- A side without a PMID (dbAMP assertions carry none in the bulk data) is *undatable*.

| ref-2, Phase 1 DRAMP | Pre-snapshot | Post-snapshot | Undatable |
|---|---|---|---|
| Type A | **644** | **0** | 217 |
| Type B (looser) | 531 | 1 | 64 |
| Type U (looser) | 376 | 0 | 1,278 |

**Every datable Type A contradiction, all 644, rests on evidence published before the oldest snapshot. None post-dates it.** These are immune to the snapshot-age objection: the evidence on both sides was available to every source for years. The 217 undatable are the same 217 Type A cells recorded earlier as having at least one uncited side (`typed_conflicts.json`, `provenance_type_a`), reached independently. On the re-pulled DRAMP the figures are 644 / 0 / 216.

---

## 20. The (b2) cells and DRAMP's structured records — reported before any ruling

**Which format the parser consumes.** The bulk `general_amps.xlsx` `Activity` and `Target_Organism` free text, the same columns in both snapshots.

**Where the structured records are.** DRAMP's update log, 2026-02-28: "The Target Organism section has been redesigned from a text-based format to a structured table format". That is the **web record**. The bulk xlsx still ships the text. The per-activity downloads added 2026-04-08 (e.g. `Antibacterial_amps.xlsx`, 28,702 rows) carry `DRAMP_ID, Sequence, Name, Source, Activity, Pubmed_ID, Dataset, Length` and nothing organism-level. **No per-organism active/inactive label is published anywhere.** The web table is organism | measurement, the same content as the text.

**Web table vs our parse, every record behind a (b2) cell** (191 records, 1,375 web rows, fetched politely; `b2_web_check.py`):
- *148 / 191 identical* as multisets of (organism, value-or-bound).
- *43 differ, with errors on both sides.* DRAMP's own text-to-table conversion merges organisms into one row (DRAMP01257: one row reads "*Enterococcus faecalis* (MIC>19 µM);Gram-negative bacteria: *Pseudomonas aeruginosa*" with *P. aeruginosa*'s MIC). Our parser takes a strain token (`C623`, DRAMP02357) and a header fragment (DRAMP02086) as organisms.
- Per-record attribution of the 43 is **unresolved**.

**What DRAMP's own data says about each (b2) cell** (`b2_resolution.py`). The Activity list does carry one structured level, the Gram class (`Anti-Gram+`, `Anti-Gram-`), and Target_Organism groups organisms under Gram headers.

| (b2), 200 cells | Count | Reading |
|---|---|---|
| Gram-class claim supported elsewhere | **128** | The record names the matched organism's Gram class, and another organism in that class has a value. The class claim is satisfied. DRAMP's own measurement for the matched organism is a bound, *agreeing* with the other database. Resolvable from DRAMP's own data: there is no DRAMP organism-level claim of activity against this organism. |
| Gram-class claim contradicted | **38** | The record claims `Anti-Gram+`/`-` and **every** DRAMP measurement in that class is a bound. A class-level intra-record contradiction, the same mechanism as (b1) one level down (e.g. DRAMP00336: `Anti-Gram+`, every Gram-positive MIC >80 µM). Not an artefact. |
| no class named | **34** | An axis-level label only (`Antibacterial`, or antifungal). Resolvable as for the 128. |

**Ruling (study lead, conditional on the data source), executed: all (b2) cells are removed.**

*Data source of the organism-level attachment.* `typed_conflicts.assertions_dramp()` copies the record-level `Activity` state onto every organism parsed from `Target_Organism`. DRAMP's published per-organism content is organism | measurement, and no per-organism active/inactive label exists in any DRAMP file (above). In a (b2) cell, DRAMP's only per-organism statement for the matched organism is a bound, and the label is supported by other organisms. The positive at that organism is therefore this pipeline's inference about what a record-level label covers, so the ruling's second branch applies.

*Effect.* (b2) cells leave the same-organism count: 200 at ref-2 (861 → 661), 204 under the fixed map (863 → 659) and 206 with the note rows (1,101 → 895). In the ref-3 candidate, with the dbAMP split and species-level match, 247 leave (§33). Type A proper is category (a) (`type_a_sensitivity.py`; removed cells listed in `b2_removed_cells.csv`). The 38 class-level observations above stay in this section as a description of DRAMP's records and are not counted as conflicts or reclassified.

*Other kinds.* The same copying creates every DRAMP positive at organism level. (a) survives because DRAMP records an on-axis value for that organism. (b1) survives because the contradiction is at the level of the label itself. (c), 228 cells, survives because DRAMP names the organism as a target, but no value supports it there, so it is the weakest of the three.

---

## 21. DRAMP's organism reference file — not obtainable from DRAMP's public pages

The study lead's reading of DRAMP 5.0 is that target-organism classification uses an externally maintained reference file. It is not linked from DRAMP's Downloads page (checked 2026-11-03: datasets, FASTS, activity and subclass files, software links), and not mentioned on its Help, Readme or Update pages. The paper's full text, which might name it, is not accessible to the pipeline (§18). **Unresolved.** If the file is obtained, it is compared against the NCBI-built map for DRAMP's own strings: agreements validate the map, and disagreements are findings about DRAMP's classification.

Either way:
- the NCBI/Cellosaurus resolution is kept for DBAASP and dbAMP;
- the default inversion is kept: antibacterial requires a positive match, and everything unmatched goes to `unknown`, not to antibacterial.

---

## 22. Prior art: QMAP and ESCAPE (verified against their full texts, 2026-11-03)

**QMAP** (Lavertu *et al.*, *Sci Rep* 16:25387, 2026; open access).
- *Single database.* It draws MIC and HC50 from DBAASP v3 only.
- *No overlap with our core claims.* Its text contains no "conflict", "disagree", "contradict" or "discord"; "inconsistent" refers only to datasets and evaluation protocols. It reports no inter-database disagreement and does not check whether an activity label matches the record's own measured values. **Both of this study's core claims are unoccupied.**
- *Bound rule (cited as downstream harm of the bound-parsing finding, §7b/§7c).* "Undefined lower and upper bounds were represented as 0 and ∞"; "all definite bounds were treated as measurements"; IQR outlier removal; mean per peptide–species pair. Measured inactivity therefore enters a published benchmark as potency. That is the defect class of our dbAMP `MIC=>` gap, in production.
- *Undocumented.* How the 0 / ∞ placeholders behave under averaging is not stated. Averaging discordant duplicates collapses them silently (16,291 pure-bound and 3,401 coexisting value–bound pairs on our DBAASP snapshot, §0).
- *Precedent for our taxonomy approach.* It determines bacterial species "using the ete4 package with NCBITaxa". That is a citable precedent for the default inversion in §17: a bacterium requires a positive taxonomic match, with no fallback to antibacterial.

**ESCAPE** (Ojeda *et al.*, arXiv:2511.04814, 2025).
- 27 repositories, including dbAMP 3.0, DRAMP 4.0 and DBAASP v3.
- Duplicate sequences are merged "into a unified multilabel vector"; negatives are external non-AMP sequences.
- "Inconsistent annotations" is named as a problem but not quantified.
- No rule for conflicting annotations is stated; the example given is a union of positive labels. Handling of DBAASP inactive annotations and MIC thresholds was not found in the text read (HTML v1; end of Appendix A.3 and Appendices B and C not checked).
- Section 5.1 reports a 35.7% relative AP gain on antiparasitic over the second-best method (Table 2: 37.6 ± 2.87 vs 27.7 ± 1.33). Over all classes the mAP gain is 2.56%. On antibacterial, antiviral and antifungal the model is behind the best other method.

**Ventura** (2026, *Biomolecules* 16:1445; full text read). It states that pooling sources can create "labels that appear uniform while describing biologically different experiments", that censored results "should not be converted to an arbitrary point value without sensitivity analysis", and that "There is no universal inactive peptide". It is "a critical narrative, not a systematic review", with no audit, rates or counts. The concepts are cited to Ventura; nothing conceptual that it states is claimed here.

**DBAASP V4** (2026; full text read, PDF supplied by the study lead, SHA-256 in `literature_check.json`). Its curation policy is quoted in §0.

**Other benchmarks whose aggregation rule is measured in §0:** GRAMPA, Yan *et al.* 2023, AMPBench-MT, PathoMIC and BATTLE-AMP. **Standardisation:** Cisterna-García *et al.* (2026, *JCIM* 66:13708). **Template for this kind of audit:** Sidorczuk *et al.* (2022, *Brief Bioinform* 23:bbac343), on benchmark bias from the choice of negative data.

**What neither does**, and this study does:
- measure label-level disagreement between databases on the same sequence and organism;
- type it (A/B/U; kinds a/b/c, §14);
- date it (§19);
- check labels against their own source's measurements (§11).

---

## 23. Hemolysis definition vs QMAP's (`hemolysis_vs_qmap.py`)

**Correction to the premise.** Our DBAASP hemolysis rule is **not** restricted to human erythrocytes. It accepts erythrocyte rows of **any species** (25 cell strings, all verified as red cells, §17), including fish, chicken and lizard. Per row: a `>X` dose or a "not active" note is negative; 0% lysis is negative; ≥ 50% lysis at a numeric dose is positive; anything between gives no verdict.

**QMAP's rule.** HC50 measurements on *mammalian* erythrocytes only. A human-erythrocyte value is used directly where it exists; otherwise the other mammalian values are IQR-filtered and averaged. In DBAASP an HC50 row is the `50% Hemolysis` reading (4,043 rows). Mapped onto our threshold: any numeric HC50 is positive, and all `>X` bounds is negative.

**Where the definitions differ (DBAASP sequences with erythrocyte data: 10,432):**

| Difference | Sequences |
|---|---|
| Same verdict under both | 6,984 |
| Our verdict rests **only on non-HC50 rows** (0%, sub-50% or ≥ 50% readings at a stated dose), which QMAP ignores | **3,237** |
| Human and other-mammal rows disagree; QMAP takes the human value | 47 |
| Our verdict rests only on non-mammalian red cells | 20 |

Cross-tabulation, ours vs QMAP's:
- 1,888 positive / positive;
- 1,171 negative / negative;
- **2,477 negative / no verdict**, our negatives from 0% or `>X` dose readings;
- **687 positive / no verdict**, our positives from ≥ 50% lysis at a dose not recorded as HC50;
- 231 where ours is mixed;
- 53 where only QMAP has a verdict.

**Effect on our conflict table.** Of the 177 hemolytic contradictions with DBAASP on one side (all Type U), QMAP's rule would keep **46**, remove **98** (no HC50 row) and flip the DBAASP side of **33**.

**Reading.** Species scope (20) and human priority (47) are minor. The divergence is the *measurement type*. We read every lysis-at-dose row as evidence; QMAP reads only the 50% endpoint. Both are defensible:
- the 50% endpoint is the standard potency measure;
- a 0% reading at a high dose is direct evidence of no lysis that QMAP's rule discards.

This is a stated divergence, not a validation of either. The hemolytic Type U count is sensitive to it.

---

## 24. Oomycetes, and every override of a source's own grouping (`source_grouping_overrides.py`)

**Ruling.** Oomycetes are their own class (`oomycete`), not `other`: fungus-like, but not Fungi. Folding them into `other` would lose data silently and hide that sources file them with fungi. DRAMP01028, 01029 and 01030 list *Phytophthora cryptogea* inside their "Fungi" section (checked against the records).

**Census: 120 strings, 317 occurrences.**

| Source | Strings | Occurrences | Filed with fungi by the source |
|---|---|---|---|
| DBAASP | 26 | 156 | 156 (record `targetGroups` contains `Fungus`) |
| dbAMP | 77 | 97 | 8 under a fungal header; 89 have no header |
| DRAMP | 17 | 64 | 22 under a fungal header; 42 have no header |

**Antifungal axis, oomycetes excluded (primary) and included (stated sensitivity):**

| Figure | Excluded | Included |
|---|---|---|
| Type A / after (b2) removal | 190 / 161 | 190 / 161 |
| Type B | 47 | 48 |
| Type U | 431 | 431 |
| Conflicted pairs, all measurements negative | 307 / 635 | 306 / 636 |
| Positives in the union, all measurements negative | 793 / 7,466 | 792 / 7,466 |
| Intra-record: all-bound / measured claims | 50 / 940 | 50 / 944 |

The axis is insensitive to the choice. No conflict cell falls on the `oomycete` axis itself, because no source labels a peptide anti-oomycete.

**Every case where the map overrides a source's grouping** (full list in `outputs/tables/ref3_orgmap/source_grouping_overrides.csv`):

*Section headers:* DRAMP 84 strings / 264 occurrences; dbAMP 7 / 11.

| Header says → map says (occurrences) | DRAMP | dbAMP |
|---|---|---|
| antiviral → mammalian | 116 | |
| antifungal → antibacterial | 25 | |
| antibacterial → other | 23 | 1 |
| antifungal → oomycete | 22 | 8 |
| antibacterial → mammalian | 17 | 1 |
| antibacterial → antifungal | 16 | |
| mammalian → other | 13 | |
| antiparasitic → antifungal | 12 | |
| antifungal → other | 5 | 1 |
| mammalian → antifungal | 5 | |
| antiparasitic → antibacterial | 4 | |
| antifungal → antiparasitic | 3 | |
| antiviral → antibacterial | 3 | |

*DBAASP record-level `targetGroups`*, rows where none of the record's groups covers the map's axis: 622 of 193,061. By axis: antibacterial 70 / 157,003; antifungal 269 / 20,673; mammalian 21 / 10,173; antiviral 26 / 3,936; antiparasitic 11 / 894; other 69 / 226; oomycete 156 / 156.

---

## 25. The cell rule: precedence, whole-field constraint, direct validation (`cell_rule_validation.py`)

**The defect class.** This was the fifth substring-versus-whole-field error: `rbc` / `RBCs`, `vero` / *Aeromonas veronii*, `influenza` / *Haemophilus influenzae*, the bound tokens, and the Cellosaurus first-token lookup (`MIC for Escherichia coli …` → the line named `MIC`). The fix is rule precedence, with no new patterns: taxonomy runs first, including a scan for a microbial name anywhere in the string, and the cell rule sees only what taxonomy could not place. It must then match the whole field. The first-token keys included `MIC`, `EC50`, `Frog`, `Mink`, `Rat` and bare numbers.

**Effect on verdicts** (433 strings / 799 occurrences changed, every one reviewed):

| Candidate before → after | Strings | Occurrences |
|---|---|---|
| unknown → antibacterial | 224 | 359 |
| other → oomycete | 120 | 317 |
| unknown → antifungal | 44 | 52 |
| mammalian → unknown | 17 | 32 |
| mammalian → antibacterial | 23 | 28 |
| other → antiparasitic (`BSF T. brucei`) | 1 | 6 |
| mammalian → antifungal | 1 | 2 |
| antifungal → antibacterial | 1 | 1 |
| other → antifungal (*Polystictus versicolor*, listed override) | 1 | 1 |
| unknown → antiparasitic | 1 | 1 |

**Validation against Cellosaurus directly.** ete agreement cannot validate this rule (§17).
- *Strings reaching the rule:* 255 strings / 3,289 occurrences, using 211 distinct names.
- *Whole-name check:* all 211 are a whole identifier or synonym of a Cellosaurus line (205 character for character; 6 differ only in case or hyphenation). The line's species gives the axis the map assigned for all 211. No problems.
- *The constraint itself:* 240 strings / 755 occurrences begin with a known token but fail the whole-field test. Each is listed with its final verdict in `cell_rule_rejected.csv`: 623 occurrences still mammalian through a cell word (`Mouse lymphoma A20`), 67 antiviral (`Mink enteritis virus`), 22 antibacterial, 6 antiparasitic, 5 antifungal, 32 unknown.
- *Fixed controls:* 13 strings that must not reach the rule and 6 that must; none failed.
- *Added from the check:* 12 multi-word names that Cellosaurus lists whole (`MRC-5 SV2`, `HeLa S3`, `Hep 3B`, …).

**Limit.** A whole-name match shows that Cellosaurus has a line of that name, not that the curator meant it. Very short names (`HA`, `MEC`, `LS`) pass on the match alone. Their effect is confined to the mammalian and `other` axes, neither of which is an antimicrobial conflict axis.

---

## 26. NA-concentration "Not active" rows: a class-asymmetric ref-2 filter, corrected at ref-3

DBAASP often states inactivity with no concentration: `NA` plus a note such as "Not active up to 100 µM". The row has no measure group. ref-2's `assertions_dbaasp` applies `measure not in BACTERIAL_MEASURES` to antibacterial rows only, so these rows were dropped on antibacterial and kept on every other class: **5,217 antibacterial rows** (fixed map; counted per sequence copy). The filter was written to exclude non-MIC measures, and dropping these rows was a side effect.

**Ruling (study lead): include them on antibacterial at ref-3.** A filter that treats classes differently cannot be defended. The direction of the effect also shows the choice is not tuned to a result: including the rows raises the count and lowers the crude cross-axis ratio.

| ref-3 candidate, (b2) removed | Rows included (**headline**) | ref-2 filter (span) |
|---|---|---|
| Same-organism cells (formerly 'Type A'; C2 / C1 in §33) | 895 | 659 |
| **Type A = category (a)** | 389 | 328 |
| of which antibacterial | 666 | 430 |
| Resting on no stated tested ceiling | 9 | 1 |
| Crude all-negative ratio, non-bacterial vs antibacterial (§0, reported only with its stratified value) | 2.79 | 5.30 |
| Stratified by measurement depth (Mantel–Haenszel) | 0.84 | 1.11 |

**Implementation.** A switch read inside `assertions_dbaasp` (`AMP_NOTE_ROWS=include`), off by default so that ref-2 output is unchanged. `recompute_orgmap` sets it. A wrapper was tried first and was lost when two producers reloaded `typed_conflicts` (dead_ends.md). Coverage counts read the raw file and are unaffected.

---

## 27. Type A cells citing the same article on both sides (`same_paper_partition.py`)

> *Population:* Type A cells of the headline configuration ((b2) removed) whose positive and negative sides both carry a PMID and share one. Only DRAMP and DBAASP assertions carry PMIDs, so every such cell is DRAMP(+) vs DBAASP(−). *Join key:* (sequence, shared PMID, organism matched with `org_match`). *Evidence per cell:* DBAASP rows of that sequence citing the PMID, with strain string and recorded conditions; DRAMP Target_Organism entries for the organism in records of that sequence citing the PMID. Multiplicity is judged within each source, so one result recorded once in each database counts as one.

**Denominators:** 895 same-organism cells (C2 in §33; formerly 'Type A') → 508 with a PMID on both sides → **351 sharing one**. The other 544 have no PMID join: 387 lack a PMID on at least one side (every dbAMP cell, since dbAMP's bulk file carries no PMIDs) and 157 cite different PMIDs. None of the 351 was unlocatable.

| Same-PMID cells (denominator 351) | Cells | Reading |
|---|---|---|
| **The article reports more than one strain or condition for the organism** | **182** | The databases may have taken different results from one paper |
| — named strains differ | 114 | |
| — conditions only (same strain) | 59 | e.g. *S. aureus* ATCC 29213, MIC 0.26 vs > 500 with 100 mM NaCl (PMID 10430870) |
| — named vs unnamed strain only | 9 | |
| **The article reports one strain and one recorded condition** | **169** | |
| — DRAMP's entry is a value, DBAASP's a negative | **28** | The two teams read one result oppositely: curation disagreement in the strict sense |
| — DRAMP's own entry is also inactive; its record-level label is positive | 77 | Both databases read the result the same way. The disagreement is DRAMP's label against its own entry, the (b1) mechanism |
| — DRAMP gives no reading for the organism (in these three databases, at these snapshot dates, as our parser extracts them) | 64 | DRAMP's record-level label against DBAASP's result; the cited article does hold DBAASP's measurement |

In 15 of the 169, DBAASP itself holds both a value and a negative under that one strain and recorded condition.

**Limits.**
- *More than one result is not the same as selecting different results.* "More than one strain or condition" says the article offers the databases a choice. It does not show which result each database took.
- *Only the 28 are a curation-disagreement finding.* The 77 and the 64 rest on DRAMP's record-level label, which is the subject of §11 and §20.

ref-2 filter configuration, for the span: 661 cells, 316 sharing a PMID; 160 multiple results (97 / 54 / 9); 156 single (23 / 79 / 54).

---

## 28. Supporting findings moved out of §0

**Evidence depth.**

> *Population:* conflicted sequence × class pairs on the four antimicrobial classes. *Join key:* (sequence, class). *Denominators:* 989 non-bacterial, 2,560 antibacterial.

- 269 of 989 non-bacterial pairs (27.2%) rest on a single measurement, against 25 of 2,560 antibacterial pairs (0.98%): 27.9-fold.
- Stratified by depth, the risk of an all-negative pair is 0.84 times as high for non-bacterial classes (Mantel–Haenszel). This is not a label-quality claim; the crude RR is 2.79.
- Over all union positives, 415 of 852 antiparasitic positives (48.7%) have no measurement (in these three databases, at these snapshot dates, as our parser extracts them).

**ESCAPE consequence.** Ojeda *et al.* report a 35.7% relative AP gain on antiparasitic. On our snapshots that is the class where 48.7% of positives are unevidenced. That positive-wins applies is our inference from their multilabel merge.

**Gap size between coexisting values and bounds (3,357 pairs; 3,398 before §39f): definition-dependent.**
- Widest pair: median 8-fold, with 42.1% over 8-fold (42.7% before §39f).
- Closest pair: median 2-fold, with 57.2% within 2-fold (57.4% before §39f).

No magnitude conclusion is drawn from either. The aggregation argument does not depend on gap size: averaging a value with a `>X` bound yields a number that neither source reports.

---

## 29. References: each verified against its registry record (`literature_check.py`)

Each DOI, arXiv ID or PMID was resolved in Crossref, arXiv or Europe PMC, and author, title, journal, year, volume and pages were compared with the citation as supplied. All 18 resolve to the stated paper. "Full text" marks where the claims used here were read in the paper itself.

| Reference | Identifier | Full text read |
|---|---|---|
| Pirtskhalava M, *et al.* DBAASP V4. *Nucleic Acids Res* 2026, gkag1050 (online 31 Oct 2026) | 10.1093/nar/gkag1050; PMID 42963942 | yes (PDF from the study lead; publisher page behind a bot check) |
| Ventura. Artificial Intelligence for Therapeutic Peptide Discovery and Development. *Biomolecules* 2026;16(10):1445 | 10.3390/biom16101445 | yes |
| Puxeddu S, *et al.* Beyond One-Size-Fits-All. *Antibiotics* 2025;14(8):848 | 10.3390/antibiotics14080848 | yes |
| Cisterna-García A, *et al.* Antimicrobial Peptide Databases and Prediction Tools: Toward a Standard Evaluation Framework. *J Chem Inf Model* 2026;66(21):13708–13726 (online 27 Oct 2026) | 10.1021/acs.jcim.6c02141 | no; cited for scope only |
| Wan F, Wong F, Collins JJ, de la Fuente-Nunez C. Machine learning for antimicrobial peptide identification and design. *Nat Rev Bioeng* 2024;2(5):392–407 | 10.1038/s44222-024-00152-x | no; no specific claim attributed |
| Sidorczuk K, *et al.* Benchmarks in antimicrobial peptide prediction are biased due to the selection of negative data. *Brief Bioinform* 2022;23(5):bbac343 | 10.1093/bib/bbac343 | no; cited for its title claim |
| Wiegand I, Hilpert K, Hancock REW. Agar and broth dilution methods to determine the MIC. *Nat Protoc* 2008;3(2):163–175 | 10.1038/nprot.2007.521 | no; cited as the method reference |
| Hammel JP, *et al.* Comparison of censored regression and standard regression analyses. *Antimicrob Agents Chemother* 2006;50(1):62–67 | 10.1128/AAC.50.1.62-67.2006 | no |
| Annis DH, Craig BA. Statistical properties and inference of the antimicrobial MIC test. *Stat Med* 2005;24(23):3631–3644 | 10.1002/sim.2207 | no |
| Wang G, *et al.* APD6. *Nucleic Acids Res* 2026;54(D1):D363–D374 (online 10 Sep 2025) | 10.1093/nar/gkaf860 | no; no specific claim attributed |
| Witten J, Witten Z. Deep learning regression model for antimicrobial peptide design (GRAMPA). bioRxiv 2019 | 10.1101/692681 | abstract only; rule first taken from the public notebook, **superseded 2026-12-12** by the scraper, raw data and `grampa.csv` read directly (§1d) |
| Yan J, *et al.* MIC prediction against *E. coli* (Multi-Branch-CNN and Attention). *mSystems* 2023;8:e00345-23 | 10.1128/msystems.00345-23 | yes |
| Zhou Z, *et al.* AMPBench-MT. arXiv 2026 | arXiv:2607.25518 | yes |
| Lu Y, *et al.* PathoMIC. arXiv 2026 | arXiv:2608.26228 | yes |
| Szymczak P, *et al.* BATTLE-AMP. *Brief Bioinform* 2026;27(6):bbag649, published 2026-11-24 | 10.1093/bib/bbag649 (preprint: bioRxiv 10.64898/2026.06.19.733349) | **main text and supplementary text read in full 2026-12-13** (user-supplied PDFs; §39e); before that, abstract only and thresholds from the public configuration |
| Lavertu A, Corbeil J, Germain M. QMAP. *Sci Rep* 2026;16:25387 | 10.1038/s41598-026-56004-8 | yes (earlier round) |
| Ojeda S, *et al.* ESCAPE. arXiv 2025 | arXiv:2511.04814 | yes (earlier round) |
| Ma T, *et al.* DRAMP 5.0. *Nucleic Acids Res* 2026, gkag989 | 10.1093/nar/gkag989 | abstract only (§18) |

Corrections to the citations as supplied: Cisterna-García went online on 27 Oct 2026, not 28 Oct. APD6 is in the 2026 issue but went online on 10 Sep 2025. An earlier instruction said V4 advertises ionic strength, pH and serum capture. That came from a third-party summary. The paper mentions neither ionic strength nor serum, and the absent-metadata finding makes no claim about what V4 intended to record.

---

## 30. What published benchmark rules do to coexisting value–bound records (`benchmark_rules.py`)

This is the strongest harm evidence in the study. Each row is a published rule applied, as that benchmark states it, to records measured on our snapshot.

> *Population:* DBAASP MIC rows on antibacterial targets resolved to species (V4 snapshot, §0). *Join key:* (sequence, canonical species, unit). *Denominators:* 75,361 pairs; 16,043 pure-bound pairs (only `>X` rows); **3,357 coexisting value–bound pairs** (75,496 / 16,053 / 3,398 before §39f) (a value, range or `<X` at or below a `>X`). DBAASP keeps both kinds of record by policy (§0).

| Benchmark | Rule as the benchmark states it | Measured consequence on our snapshot |
|---|---|---|
| **GRAMPA** (Witten & Witten 2019) | geometric mean (mean of log10 MIC) per sequence and species. **Corrected 2026-12-12:** the scraper keeps the first number of the Activity cell (`re.search('[0-9]+\.?[0-9]*', …)`), so `>X` is stored as X and `float()` never sees a `>` (`data/DBAASP.ipynb`; `grampa.csv` read directly). *Previously stated, and withdrawn:* "a `>X` value fails `float()` and is dropped", from the public notebook | **the bounds enter as values: 4,643 of 4,653 pure-bound pairs in `grampa.csv` carry the bound (99.8%; null 5.4%); 4,958 rows, 9.7% of the table.** *Previously stated, and withdrawn:* "all 16,053 pure-bound pairs leave the benchmark" |
| **AMPBench-MT** (2026) | median pMIC of exact sequence–species evidence; strict pairs need pMIC SD ≤ 1.0 (full text) | **Corrected 2026-12-12:** its own DBAASP ingestion does drop bounds (pairs sole-sourced to DBAASP: 5 rows with `n_sources` = 1 (6 by tag alone, one having a hidden second source), 0 holding the bound), but 5,319 rows (7.2% of the table) carry the DBAASP bound as their target via GRAMPA and EC-SA (§1d); *previously stated, and withdrawn:* "exact-only drops the bounds as GRAMPA does". **On DBAASP-sourced evidence, where the rule holds, the SD filter catches only 16 of 3,398** (45 if the SD is a sample SD; the paper does not say). An explicit quality filter fails against this problem because the discordant evidence was removed before the filter saw it |
| **BATTLE-AMP** (2026) | MIC ≤ 32 µg/ml active, ≥ 128 µg/ml inactive, grey zone excluded (public `config/config.yaml`; bioRxiv full text unreadable here) | **of 1,643 coexisting pairs reported in µg/ml, 500 (30.4%) have rows on both sides of the cut**, so which row is kept decides the label. 688 have rows on the active side only, 341 on the inactive side only, 114 in the grey zone only |
| **QMAP** (2026) | definite bounds treated as measurements; mean per peptide–species (full text) | all 16,043 pure-bound pairs enter as finite MICs; all 3,357 coexisting pairs are averaged into one value that neither source reports (16,053 and 3,398 before §39f) |
| **PathoMIC** (2026) | median MIC per peptide–pathogen pair across "repeated assays conducted under different experimental conditions" (full text); bound handling not stated | **Corrected 2026-12-12:** bound handling is undeterminable from the release (no construction code, table not released; §1d). *Previously stated, and withdrawn:* "bounds dropped: as GRAMPA". Where bounds are kept as values, the median is itself a bound in 432 coexisting pairs |
| **Yan *et al.*** (2023) | average MIC where several entries exist (full text); bound handling not stated | **Corrected 2026-12-12:** GRAMPA's and QMAP's outcomes now coincide (both carry `>X` as a value), so "either" is one outcome |

**Standing caveat.** These figures apply each benchmark's documented rule to our snapshot. They are not counts of errors in the released benchmark artefacts, which were built from other snapshots with their own filters and may differ in implementation detail. Where a rule was taken from public code rather than the paper (GRAMPA, BATTLE-AMP), that is stated in the row.

---

## 31. The 4-unit floor never ran in ref-1 or ref-2 (`floor_inertness.py`, `floor_validation.py`)

**The rule as pinned.** A `>X` bound is a negative only if X ≥ 4 µM or X ≥ 4 µg/ml; below that it gives no verdict. The rule is stated in `config.yaml`, on the flip-sheet header and in this note.

**What actually ran.** `axes.py` reads the floor table from `thresholds.negative_assertion_min_concentration`, but `config.yaml` nests that key under `dramp_activity_terms`. The lookup has returned an empty table since the conflict typer was added (aed41d9, 2026-08-27). Every unit therefore fell back to a floor of 0, and every sub-floor bound counted as a negative. ref-1 and ref-2 both ran without the floor.

**What it touches** (configuration as ref-3 will run: fixed map, note rows, admitted token fixes):

> *Population:* DBAASP activity rows (182,681) and dbAMP Targets measurements (90,197) on antimicrobial axes. *Counted:* rows whose verdict is no-verdict with the floor and negative without it.

- 314 assertions: 224 DBAASP rows and 90 dbAMP measurements.
- Same-organism cells fall from 1,108 to 1,092 before (b2) removal, and from 899 to 887 after it (C3 → C4 in §33). **Type A (category a) falls from 390 to 384.** Type U falls from 2,278 to 2,236 and Type B from 676 to 675. In the ref-3 candidate the floor moves Type A from 399 to 393.

**Two earlier statements rechecked with the floor applied.** Both survive:
- §11's "every all-bound record also meets the floor" (69 / 69 antibacterial, 50 / 50 antifungal);
- the three `Non-antimicrobial` records' bounds (100–200 µM and 100 µg/ml).

The check behind them had been vacuous: it compared against a floor of 0.

**Validation before ref-3 relies on it.** The flip validation contained no sub-floor bound, so the clause has never been checked. A supplementary sheet is drawn: `logs/floor_validation_sheet.csv` (seed 20261117). It holds 40 items, 15 sub-floor bounds and 5 at-or-above-floor controls from each of DBAASP activity and dbAMP Targets, drawn from 88 and 69 distinct sub-floor texts. The pinned header is the flip sheet's, with no verdicts shown. Labels go to `data/external/floor_labels/`, then `floor_validation score`.

**Decision (study lead, 2026-11-17): ref-3 waits for the floor sheet.** Freezing a reference configuration whose `config.yaml` states a rule the code does not apply would reproduce, in our own artefact, the failure this paper documents in databases. The sheet goes to three model labellers (Gemini, DeepSeek, Qwen) under the flip protocol, and is scored before the freeze.

**Erratum, full span.** ref-1 and ref-2 never applied the floor. With the token fixes, same-organism cells are 899 without it and 887 with it, Type A (category a) is 390 and 384, and Type U is 2,278 and 2,236. In the ref-3 candidate, Type A is 399 without the floor and 393 with it.

**Scope of the flip result.** The 111 / 111 flip validation (§7c) shows agreement on the clauses it exercised. The floor was not among them, and is not covered by it.

---

### 31a. The floor sheet, scored (`floor_validation.py score`)

> *Population:* 157 distinct sub-floor bound strings (88 DBAASP activity, 69
> dbAMP Targets) and 8,166 at-or-above-floor ones (2,413 and 5,753), unchanged
> since the draw. *Sample:* 15 sub-floor and 5 control per source, seeded
> (20261117), 40 items. *Labels:* three independent
> model runs (`astra`, `gemini_neon`, `qwen`) in `data/external/floor_labels/`.

**39 of 39 scored items agree with the parser, with no split between the three
runs and one item withdrawn.**

| Cell | agreement | splits | withdrawn |
|---|---|---|---|
| DBAASP activity, sub-floor | 15 / 15 | 0 | 0 |
| DBAASP activity, control | 4 / 4 | 0 | 1 |
| dbAMP Targets, sub-floor | 15 / 15 | 0 | 0 |
| dbAMP Targets, control | 5 / 5 | 0 | 0 |

**The runs answered a different question from the one the sheet asked.** The
sheet asks for a 3-class `label` (positive / negative / no_verdict); all three
returned a binary `negative_assertion` (yes / no) with a reason. The mapping
applied is written into `read_floor_labels`: *yes* → negative, *no* → no_verdict,
because that is what the pinned rule does with a sub-floor bound. **A binary
answer cannot separate `no_verdict` from `positive`**, so agreement on a
sub-floor item establishes that the bound is not a negative assertion, not which
of the two non-negative classes it takes. Nothing in this study turns on that
distinction — both withhold the contradiction — but the agreement figure should
not be read as confirming the three-way classification.

**L038 withdrawn: a bound on a range, not a bound.** Its concentration reads
`>16-400 µg/ml`. The source is a single DBAASP activity row (DBAASPN_17106,
*Haemophilus influenzae*, MIC), so it is **not** pooled across organisms or
replicates; but the value is a range, and our parser takes the first number (16)
as the bound. The verdict is the same at either end, and that holds for the
whole class: the form occurs in **6 of 35,339 `>X` DBAASP rows (0.017%)** —
`>128-256`, `>64-256`, `>8-1560`, `>16-400`, `>256-128` (that last written in
reverse order) — and every one clears 4 µg/ml at both ends. The item is withdrawn
regardless, because a validation count should not contain a verdict that depends
on reading a range as a single bound.

**What the 40/40 does and does not establish.** It establishes that bound
extraction is right: that the labellers and the parser read the same value and
unit out of each string, and agree on whether it clears the stated floor. It is
**not** a validation of the rule itself. Two gaps are explicit:
- **The choice of 4 is not tested by it.** Every item was judged against 4
  because the sheet pinned 4. The defence of that value is the sensitivity
  sweep in §31b, not this agreement.
- **The `≥` boundary case is untested.** No item in the validation set sits at
  the floor: the closest are 3.5 µM below and 4.0 µM at it in the population,
  and within the sheet itself the nearest sub-floor value is 2.322 µM. So the
  behaviour of the rule *exactly at* 4 rests on the code, not on any label.

### 31b. Is 4 a free parameter? The floor's value and the 40 → 6 question (`floor_sensitivity.py`)

**The 40 sheet items and the 6-cell difference are counts of different things.**
A reader who sees 30 of 40 items failing the floor, and the floor moving Type A
by only 6, should be able to follow where the rest goes. The stages:

| Stage | Count |
|---|---|
| distinct sub-floor bound strings in the corpus | 157 |
| of those, sampled onto the validation sheet | 30 |
| Type A cells the floor removes (399 → 393) | **6** |

The sheet samples **the rule's input space**, not the cells the rule changes. A
sub-floor bound alters a headline figure only if it is the negative side of a
same-organism contradiction whose positive side carries an organism-level
measurement, and only if that cell is not already present under another bound
after deduplication on (sequence, activity, organism, measurement). Most
sub-floor bounds fail at the first test: they sit on peptide × organism pairs
where nothing contradicts them. The 6 cells that do move are driven by
**5 distinct bounds**: MIC >0.4 (×2), MIC >0.384, MIC >0.025, MIC >0.5, MIC >0.64 — all µM.

**The sheet does exercise them.** 5 of the 30 sub-floor items
(L006, L014, L017, L018, L039) carry the same
bound values as the cells the floor removes, so the labelled agreement is not
disjoint from the headline consequence.

**Why the floor's value does not matter: it is nowhere near the bounds it
excludes.** The 6 cells are driven by 5 distinct bounds, and every one of them is
far below 4 µM:

| Bound | multiple below the 4 µM floor |
|---|---|
| MIC >0.025 µM | **160×** |
| MIC >0.384 µM | 10.4× |
| MIC >0.4 µM (two cells) | 10.0× |
| MIC >0.5 µM | 8.0× |
| MIC >0.64 µM | 6.2× |

All six are antibacterial, and in all six the bound is DBAASP's. **The floor is
not adjudicating close calls: it excludes bounds between 6 and 160 times below
it, where "no inhibition up to X" cannot carry information about inactivity.**
A peptide untested above 0.025 µM has not been shown inactive against anything.
That is the answer to "why 4" — not that 4 is special, but that nothing the rule
touches is anywhere near it.

**The outcome confirms it.** Type A (category a) recounted in the C6
configuration across floor values:

| Floor (µM and µg/ml) | off | 2 | 2.5 | 3 | 4 | 8 | 16 | 32 |
|---|---|---|---|---|---|---|---|---|
| Type A (a) | 399 | 393 | 393 | 393 | **393** | 393 | 387 | 361 |

**The count is 393 at every floor from 2 to 8 — a four-fold range containing the
configured value — and moves only at 16 (387) and 32 (361).** Between 2 and 8 the
set of bounds reclassified does change; none of those changes reaches a Type A
cell. This is a stronger defence of the clause than the three-model agreement,
which establishes only that the bounds were read correctly (§31a).

**Withdrawn: the verdict-level "invariance window".** An earlier draft argued the
floor could sit anywhere in a 13- to 21-fold range without changing a verdict.
That was computed from the 40-item sheet, which holds 29 of the corpus's 149
sub-floor µM bounds. Over the whole corpus the gap closes to 3.5–4.0 µM (1.14×)
and 2.0–4.0 µg/ml (2×), because real sub-floor bounds sit at 3.5 µM and real
at-or-above-floor bounds sit exactly at 4.0. **No verdict-level invariance claim
is available, and the sheet must not be used to make one.** The mechanism above
and the outcome sweep are the defence; both are corpus-wide.

## 32. Config lookup audit: the last sweep before the ref-3 freeze (`config_audit.py`)

**Why.** The floor (§31) was a new bug class: a rule stated in `config.yaml` and read from the wrong section, failing silently to an empty table. The five earlier defects were pattern-matching errors. A rule stated in config but never applied is worse than a missing rule, because this note documented it as active.

**How.** `load_config()` returns a tracking wrapper while every module is imported and nine producers run end to end. The wrapper records every key lookup that fails (a `.get()` default, a false `in` test, a KeyError), and every value defined in `config.yaml` that nothing reads.

**Findings.**
- *Silent defaults: exactly one.* `thresholds.negative_assertion_min_concentration`, read at `src/conflict/axes.py:116` and defined under `dramp_activity_terms`. That is the floor (§31). No other lookup falls back to a default.
- *Values nothing reads: 99.* Almost all are acquisition settings read only by the download scripts (`sources.*`, `http.*`), paths, and decision and metadata records (`decisions.*`, `reference_configuration.*`). Rule-like values among them, each checked against behaviour:
  - `conflict_typing.report_pooled_rate: false` and `strata.dramp.separate: [patent]`: not read, but the code hardcodes the same behaviour.
  - `conflict_typing.types`, `label_states`, `target_ontology`, `sequence.standard_residues` / `nonstandard_residues` / `modifications_separate_columns`: descriptive only.
  - `conflict_typing.organism_match_level` and `sequence.lowercase_means_d_form`: **stated rules that differ from behaviour**, measured in §8. Neither moves a figure, and both have their config text corrected at ref-3.
  - `reference_configuration.deferred_and_NOT_in_this_configuration`: its first item (the genus table) is superseded by the fixed map (§17).

This audit is run once, as the last sweep before the freeze. Full output: `outputs/tables/config_audit.json`.

---

## 32b. Pre-freeze gate: a producer must not be able to default silently

The floor bug and the §33b map mismatch are the same failure: a producer that
runs standalone, depends on something the regeneration driver installs or on a
config key it cannot see, and emits a plausible figure instead of refusing. Two
sweeps close it, and both must pass before ref-3 is frozen.

### Pass 1 — the fixed organism map (25 producers)

`recompute_orgmap.patch()` installs the fixed map (§17) by rebinding
`axes.target_axis`, the `target_axis` attribute of three further modules, and
`dramp_evidence._kingdom`. Without it a producer emits stock-map figures that
differ by about 6 Type A cells per configuration (§33b). Two changes:

- **Every stamp now records it.** `provenance.stamp()` carries
  `fixed_organism_map: true|false`, read live rather than cached, because the
  driver patches per step and a cached value would describe the wrong run. No
  artefact in the release is ambiguous about which map produced it.
- **Every driver-managed producer refuses without it.**
  `provenance.require_fixed_map()` is the first statement of `main()` in all 25
  producers whose outputs are published under `outputs/tables/ref3_orgmap/`
  (the driver's `PRODUCERS` and `POST_OUTPUTS` lists, plus `floor_inertness`,
  `rule_gap_effect` and `floor_sensitivity`). A deliberate stock-map run — the
  driver's own `run_plain`, which produces the ref-2 columns — sets
  `AMP_STOCK_MAP=allow`, and its artefact then records `fixed_organism_map:
  false`.

The guard is deliberately over-inclusive: a few of the 25 (for example
`ecoff_audit`, `qmap_label_audit`) appear not to depend on the map, but they are
driver-managed, the driver supplies the map anyway, and refusing is the safe
direction. `floor_sensitivity.py` additionally asserts its own result against the
published figure (399 without the floor, 393 with it), which is what caught §33b.

### Pass 2 — config keys read from a path they are not written to (`config_path_check.py`)

**What the earlier sweep's criterion was.** `config_audit.py` (§32) is a
*runtime* sweep: it wraps `load_config()` and records lookups that fail — a
`.get()` falling back to a default, a false `in` — while every module is
imported and **nine producers run end to end**. It therefore sees only the code
paths those nine runs exercise. It found the floor, and reported exactly one
silent default.

**What this pass adds.** It is *static*: it parses every module under `src/` and
resolves config key paths without running anything, so it covers all ~59
modules and every branch, including the producers the runtime sweep never
invokes. It resolves aliases of a config sub-tree, module-level or
function-local — `_THRESHOLDS = load_config()["thresholds"]` followed by
`_THRESHOLDS.get("x")` — which is the exact shape the floor bug took, and it
classifies each miss by whether it would be **silent** (a `.get`, returning a
default) or **loud** (a subscript, raising `KeyError`). Paths it cannot resolve
statically are listed rather than ignored, so it never overstates its coverage.

**Result: 31 config key paths in the source, one missing, and it is the floor.**

| | |
|---|---|
| config paths resolved | 31 |
| missing, would default silently | **1** — `thresholds.negative_assertion_min_concentration` (`src/conflict/axes.py:116`) |
| missing, would raise | 0 |
| dynamic lookups unresolved | 0 |

So the bug class has exactly one instance and it is the one already known. The
check fails on any silent miss, so it is a gate, not a report.

**The remaining instance is a decision, not a mechanical fix, because it changes
numbers.** `axes.py` reads the floor from `thresholds.`; the key lives under
`dramp_activity_terms.`. Repointing either side makes `axes._NEG_FLOOR` non-empty
at import, which turns the floor **on by default in every producer**, where today
it is off unless a producer sets it (as `type_a_partition`'s C6 and
`floor_validation` do). Three options, to be settled before the freeze:
  1. move the key under `thresholds:` — floor on by default, every figure that
     involves a bound is regenerated;
  2. repoint the read to `dramp_activity_terms.` — identical effect;
  3. leave the lookup as it is and correct the config text to say the floor is
     applied by the producers that state it — preserves today's measured
     behaviour, and the ref-3 figures already have the floor on where intended.

Options 1 and 2 are what the config currently *claims*; option 3 is what the
code currently *does*.

### Pass 3 — the harness (`harness_check.py`)

The floor delta table (§32c) failed its own anchor, and the cause was in the code
that *runs* producers to compare them, not in the producers or the release. That
is the §32b failure class one level up, and each instance would have produced a
plausible wrong table rather than an error, so the harness is now in scope. Four
hazards, all statically visible, checked by parsing `src/`:

1. **An in-process call to another producer's `main()`.** The driver starts every
   producer in a fresh subprocess; a harness that runs several in one process
   inherits whatever each left behind. Two leaks were found and are in §32c: a
   module-level flag a producer never restored, and a name bound by
   `from … import target_axis` before the map patch ran. The check fails on any
   such call outside a declared set of 4 sites, each recorded with its reason
   (the driver's own `run_one`/`run_plain`, which run inside a fresh subprocess;
   `intra_record_lead`, itself a driver step; and `config_audit`, the runtime
   sweep, which records lookups and not figures).
2. **Staging outside the repository.** `tempfile.mkdtemp` / `TemporaryDirectory`
   with no `dir=` broke producers that print their output path with
   `relative_to(REPO_ROOT)`. One site is declared harmless with its reason
   (`intra_record_lead`, whose inner producer prints a literal path); it was not
   edited because it is a release producer.
3. **A guard ordered before the patch it depends on.** My own harness called
   `require_fixed_map` before installing the map it was about to require.
4. **`importlib.reload` outside a driver step.** Two uses exist, both in producers
   the driver runs in their own subprocess.

The check also had to be shown to fail, not only to pass. Pointed at the
committed in-process harness it fails on the `main()` call; pointed at a synthetic
module with a guard ahead of its patch, a bare `mkdtemp` and a stray `reload`, it
fails on all three. A fifth hazard it cannot see is the same class — state a
producer leaves behind — and is handled by running each producer in a fresh
subprocess rather than by detection.

## 32c. What a universal floor moves, and why the first measurement failed its anchor (`floor_universal_delta.py`)

**Decision (study lead): move `negative_assertion_min_concentration` under
`thresholds:`.** It is a concentration threshold, and the bounds it governs are
DBAASP's and dbAMP's, not DRAMP's, so `dramp_activity_terms` was the wrong parent
even before the code failed to read it. The current selective application is not
a design choice but the residue of a misnested key that survived two reference
configurations; shipping it would mean the paper applies two definitions of a
negative assertion across its own figures. The key has **not** been moved yet;
see "What the move touches" below.

**The measurement.** Each of the 11 producers behind the 40 cited figures was run
twice, floor off and floor on, each in its own fresh subprocess as the driver runs
it, into a staging directory seeded with the release and rewritten in the
driver's order. The release was not touched. **The floor-off column reproduces
all 40 released figures**, which is the anchor: the floor-on column is
believed only because the harness first reproduces the release.

**24 of 40 cited figures move, all slightly.** Range -7.1% to +0.3%.
**Type A contradictions 1101 → 1086** (-15, -1.4%); Type A rate
5.753% → 5.673%; Type B contradictions
675 → 674. Largest movers:

| Figure | floor off | floor on | delta |
|---|---|---|---|
| Type A overlap: antibacterial own-evidence contradicted (5 | 56 | 52 | -4 (-7.1%) |
| kind (b1) axis level | 99 | 95 | -4 (-4.0%) |
| kind (b) label vs own evidence, organism level | 303 | 296 | -7 (-2.3%) |
| Type U sequences | 1882 | 1843 | -39 (-2.1%) |
| bounds as measurements: Type A negative side is a bound | 784 | 769 | -15 (-1.9%) |
| Type A span: ref-2 note filter, b2 removed | 659 | 647 | -12 (-1.8%) |

The universal floor is a trim, not a reshaping, consistent with §31's observation
that `>X` values sit far above 4 (median 80 µM, 128 µg/ml) and with §31b: the
cells it removes are driven by bounds 6 to 160 times below it. The deltas were
identical in the first, failed measurement (Type A 1,101 → 1,086 there too), so
the leak described next affected both columns equally; only the levels were
wrong.

### Why the first measurement failed its anchor

It did not reproduce 4 of the 40 released figures. Each had a cause, and none was
a defect in the release or in the producers as the driver runs them. That is
worth stating plainly, because the early reading was that the artefacts were
stale, and they are not: all four were generated at `5518499`; since then the
producers changed only by three-line guard additions and `config.yaml` only in
comments; and run as the driver runs them, all four reproduce exactly (0 of 104,
166, 35 and 275 leaves differ).

| Figure | released | in-process harness | cause | verified by |
|---|---|---|---|---|
| kind (a) evidence vs evidence | 389 | 387 | the bare-term flag left False | bisect; flag forced False alone reproduces the cell set |
| dbAMP bound gap, Type A with bounds read | 1,106 | 1,104 | the bare-term flag | flag on 1,106, flag off 1,104 |
| intra-record bare-term all-bound | 0 | path absent | the bare-term flag | `bare_term` bucket present with flag on, absent with it off |
| pure-bound DBAASP pairs | 16,053 | 16,291 | import order | fixed map 16,053, stock 16,291 |

*The flag.* `bare_antimicrobial_sensitivity.main()` runs the rule on and then off
and never restores it, so every later producer in the same process reads the bare
parent term "Antimicrobial" as unlabelled although `config.yaml` says true. The
two kind-(a) cells it removed are `GIGASILSAGKSALKGLAKGLAEHFAN` against *E. coli*
(a "Not active" note row) and `WWVAARAARR` against *B. megaterium* (`MIC >20`),
both DRAMP(+) vs DBAASP(−) antibacterial and both resting on records
(`DRAMP01097`, `DRAMP21577`) whose only route to an antibacterial label is the
bare term. The producer now restores the configured value in a `finally`.

*The 238.* `silent_resolution` binds `target_axis` by name at import time. The
first harness imported another module that pulls it in before the map patch ran,
so it kept the stock classifier. The 238 is net: **250 pairs only under the stock
classifier** — fungi, oomycetes and one parasite it calls antibacterial
(*Botrytis cinerea* 51, *Alternaria alternata* 30, *Alternaria solani* 12,
*Colletotrichum gloeosporioides* 12, *Pichia pastoris* 18, *Pythium ultimum*, and
others; by the fixed map's axis for the species strings behind them, 242 antifungal,
8 oomycete and 1 antiparasitic, one pair carrying two strings) — **less
12 pairs only under the fixed map**, bacteria the stock classifier misfiles
(*Haemophilus influenzae* as antiviral, *Aeromonas veronii* as mammalian,
*Leucothrix mucor* as antifungal). **The 16,053 is our snapshot's correct count of pure-bound
pairs; its earlier description in §0 as GRAMPA's drop is withdrawn (§1d).** That fungal strings are counted as antibacterial by the
stock classifier is what the fixed organism map exists to correct, so this is
also a measurement of its effect on one count.

*A mechanism proposed and refuted.* The first explanation offered for the flag's
effect was that `importlib.reload(typed_conflicts)` discards the map patch. It was
tested and it does not: after the reload `typed_conflicts.target_axis` is still
the fixed map's. The producer had been correctly implicated by bisection; the
reason given for it was wrong.

**The guard had a hole this exposed.** `fixed_organism_map_installed()` checked
only `axes.target_axis` and would have stamped `fixed_organism_map: true` on a
producer holding a stale binding. It now checks every loaded `src.*` module, names
any that hold the stock classifier, and is evaluated at stamp time as well as at
the entry guard. All 26 guarded producers pass it in driver order, so it does not
obstruct the regeneration.

### What the move touches

Moving the key makes `axes._NEG_FLOOR` non-empty at import, so the floor applies
in every producer. That is the point, and it is also why this is a migration. Of
the six places that mention the key, `axes.py` already reads the new path (and
today finds nothing there); four read the old path with a subscript and would
fail loudly (`floor_inertness`, `floor_validation`, `intra_record_lead`,
`type_a_partition`); and `intra_record_lead` resets `_NEG_FLOOR` to `{}` after
its floored variant, which would be wrong once the floor is universal. Held until
those are edited together and the release is regenerated through the driver.

**On the assertion trap.** `floor_sensitivity.py` asserts 399 without the floor and
393 with it. Those are Type A (category a) in the C6 configuration, which
installs the floor explicitly, so they do not depend on where the config key
lives. They were not taken from any universal-floor run, and must not be: if a
later change moves them, the new expected values are to be derived from the C6
definition independently, never copied from the run being checked.

## 33. Type A re-partitioned: category (a) only, every configuration (`type_a_partition.py`)

**Definition enforced.** A contradiction is same-organism (Type A) only when both sides hold an organism-level measurement for the same organism and disagree. Kinds (b) and (c) are separate classes. Before this section, every "Type A" figure counted all same-organism cells. The provenance note records this as a failure to enforce an existing definition, not as a redefinition.

> *Population:* same-organism cells, distinct by (sequence, class, matched organism, negative measurement). All configurations use the fixed organism map; (b2) removed except where stated. *Absence scope for (c):* in these three databases, at these snapshot dates, as our parser extracts them.

| Configuration | Same-organism cells (before (b2) / removed / after) | **Type A (a)** | (b) | (c) (DRAMP / dbAMP) | (u) | Type B | Type U |
|---|---|---|---|---|---|---|---|
| C1 ref-2 note filter | 863 / 204 / **659** | **328** | 94 | 228 (108 / 120) | 9 | 598 | 1,667 |
| C2 + NA "Not active" rows (formerly quoted) | 1,101 / 206 / **895** | **389** | 97 | 400 (121 / 279) | 9 | 675 | 2,247 |
| C3 + admitted token fixes | 1,108 / 209 / **899** | **390** | 99 | 401 (122 / 279) | 9 | 676 | 2,278 |
| C4 + 4-unit floor | 1,092 / 205 / **887** | **384** | 95 | 399 (122 / 277) | 9 | 675 | 2,236 |
| C5 + one dbAMP assertion per measurement | 1,163 / 247 / 916 | **392** | 105 | 410 (133 / 277) | 9 | 675 | 2,200 |
| **C6 + species-level match (ref-3 candidate)** | 1,186 / 247 / 939 | **393** | 105 | 432 (133 / 299) | 9 | 689 | 2,169 |
| C6 without the floor | 1,208 / 252 / 956 | **399** | 109 | 439 (133 / 306) | 9 | 690 | 2,210 |

**Every superseded figure, assigned:**
- 1,101 is C2 before (b2) removal.
- 895 is C2 after it.
- 659 is C1.
- 899 is C3.
- 887 is C4.

All five are same-organism-cell counts, and none is Type A. They are on the withdrawn list (§0).

**Transitions from the granularity fix (C4 → C5):** 1 cell (c) → (a); 29 new same-organism cells; none lost. dbAMP Targets segments: 123,357; multi-measurement segments: 587; measurements dropped by the ref-2 parse: 1,734.

---

## 33b. Why a direct run of `type_a_partition.py` disagrees with §33 (resolved 2026-11-23)

**§33's figures are correct, and reproduce — but only with the fixed organism map
installed.** Running the module directly gives different counts, for every
configuration:

| Configuration | §33 (fixed map) | direct run (stock map) |
|---|---|---|
| C1 ref-2 note filter | 328 | 326 |
| C2 note rows | 389 | 395 |
| C3 token fixes | 390 | 396 |
| C4 floor | 384 | 390 |
| C5 dbAMP split | 392 | 398 |
| **C6 species match (ref-3 candidate)** | **393** | 399 |
| C6 without floor | 399 | 405 |

**The cause.** The fixed organism map (§17) is installed by
`recompute_orgmap.patch()`, which rebinds `axes.target_axis` and the
`target_axis` attribute of three modules to `organism_map.target_axis`, and
`dramp_evidence._kingdom` to `organism_map.evidence_kingdom`.
`type_a_partition.py` does not install it: its docstring says the figures are
"with the fixed organism map", and it relies on the regeneration driver having
patched the process. So `python -m src.validate.type_a_partition` is a
**stock-map** run, and it writes to `outputs/tables/type_a_partition.json`,
while the figures §33 quotes live in
`outputs/tables/ref3_orgmap/type_a_partition.json`, which the driver writes.
Two files, two different meanings, the same name.

**Verified.** One configuration in a fresh process, with and without the patch:
with it, C6 = 393, 939 cells, 1,186 before (b2) — identical to the driver's
artefact; without it, 399, 954, 1,196. Deterministic across three runs, one with
`PYTHONHASHSEED=0`.

**How it surfaced, and the cost.** `floor_sensitivity.py` asserts the published
value at the published setting before reporting its sweep, and the assertion
failed because that producer was also a stock-map run. Before the real cause was
found, two genuine bugs in the same producer had each produced a plausible wrong
answer that preserved the floor's 6-cell difference (385 / 379 from keying cells
on a 3-tuple instead of the 4-tuple `distinct_type_a` uses; 405 / 399 from
rebuilding `b2_checker` after `configure` rather than before). Ruled out along
the way: nondeterminism, process-order dependence, code drift since 2d5b06d,
input drift, and any cache written during a run.

**Consequences.**
- **Any producer that quotes a Type A figure must install the fixed map itself,
  or document that it is a stock-map run.** `floor_sensitivity.py` now calls
  `recompute_orgmap.patch()` and asserts 393 / 399.
- A direct run of `type_a_partition.py` is a diagnostic, not a source of
  publishable figures. At the ref-3 freeze it runs under the driver.
- Nothing in §33 or the 393 headline changes.

## 34. Dropped and not to be restarted (2026-11-17, study lead)

None of these bears on the reason for the review's rejection:
- the third (dbAMP) cytotoxic axis;
- the patent stratum;
- additional model-consensus runs;
- the hard-case sheet (at most three cells).

The floor sheet stays, because the floor moves counts inside (a) (§31). The n-run adjudication path built for the hard-case scorer now serves the floor scorer.

**What replaces them: a human audit on a non-circular frame** (`organism_measurement_audit.py`). It has 120 rows, stratified 30 each across (a)-antibacterial, (b), (c)-DRAMP and (c)-dbAMP, with parser verdicts and strata withheld. A single human auditor answers two questions per row. Does *this record* contain a measurement for this organism (value / bound only / none)? And, where a PMID exists, does the *cited article* report one? This bounds the lead's input and the 393 together, and separates "not in the database" from "not in the literature".

**Prepared for one sitting** (`organism_audit_passages.py`). The record-level question is left unaided: the sheet already carries the record's text. For the article-level question, the obtainable evidence is pre-fetched and placed inline: the open-access full-text passage naming the organism, else the abstract, plus the DBAASP records that cite the same PMID and name the organism. The auditor judges a passage instead of searching for one. Parser verdicts and strata stay withheld on both questions.

Coverage: 104 of 120 rows carry a passage (open-access full text on 16; abstract on 90, of which 83 also have DBAASP records citing the same PMID). For dbAMP rows the PMIDs come from dbAMP's web record, because the bulk file has none (§0.3b). By stratum: (b) 30 / 30, (c)-DRAMP 30 / 30, (a)-antibacterial 28 / 30, (c)-dbAMP 16 / 30.

**All 16 rows marked "unavailable" lack a PMID anywhere**: 15 dbAMP rows with no reference in either the bulk file or the web record, and 1 DRAMP row. No row with a PMID came up empty. This is a stated coverage limit, alongside the 57 curation-depth cells, and for dbAMP it is a finding in its own right (§0.3b).

Because the passages are copyrighted text, the passage-bearing sheet is kept out of the repository (`data/raw/audit/`, git-ignored); `logs/organism_measurement_audit_passages_manifest.json` records what was found for each row. The existing human audit (0.886 on hemolytic and cytotoxic) bounds axes that contribute no Type A cell, so until this sheet returns, nothing load-bearing in this study has a human bound.

---

## 35. Redistribution: what the release can contain (decided 2026-11-17)

**Why this is a submission blocker.** Our snapshots cannot be re-pulled identically: DBAASP is live, and DRAMP updates every two to three months (§18). Reproducibility therefore depends entirely on what can be published.

> **HOLD LIFTED 2026-12-13 (`notes/dbaasp_redistribution_hold.md`).** The decision below stands. The current Terms page (`terms_2026-12-13.txt`) carries the same Data Access Policy as the 2026-11-17 text, with no non-distribution clause; the contrary reading was a stale cached copy (the author's account). The terms PDF URL returned an empty body, so no PDF was read. The acknowledgement is kept verbatim in `data/raw/dbaasp/ACKNOWLEDGEMENT.txt`.

**DBAASP: raw records may be published, with attribution.** DBAASP's Terms and Conditions (Data Access Policy) say its data "may be accessed, downloaded, copied, used, adapted, and redistributed without restriction". The condition is that users acknowledge DBAASP as the source in any public material, including datasets. The page was retrieved on 2026-11-17 (rendered `https://dbaasp.org/terms-and-conditions`; text saved as `data/raw/dbaasp/terms_2026-11-17.txt`, SHA-256 d053bf9142db46b7…). The V4 paper's data-availability statement adds that data is available "without registration", with bulk download in FASTA, CSV and JSON.

**Decision.** The release includes the raw DBAASP snapshot as pulled (`peptides_detail.jsonl`, `peptides_list.jsonl`, 2026-08-27, hashes in `data/raw/dbaasp/manifest.json`). It carries DBAASP's suggested acknowledgement and the DBAASP v3 citation that the terms request, and the V4 paper is cited as well. Regeneration code and the accession manifest ship alongside. This replaces the Phase 1 working assumption of no redistribution, which was recorded in `config.yaml` as "unclear"; the config text is updated at ref-3.

**DRAMP: raw records may be published, general and clinical strata only.** DRAMP's home page states that data "is made available under an CCBY 4.0 License". It asks users to cite the original articles for general and clinical AMPs and to obtain authorisation for patent AMPs. The page was retrieved on 2026-11-18; the text is saved as `data/raw/dramp/LICENSE_2026-11-18.txt`, SHA-256 455e536dc348a57c….

*Decision.* The release includes the DRAMP general and clinical files as pulled (both snapshots, hashes in `data/raw/dramp/manifest.json`), under CC BY 4.0. It cites DRAMP 5.0 and points to the original articles through each record's PMID. The patent stratum is not redistributed, since it would need authorisation, and it is dropped from the study anyway (§34).

**dbAMP: not redistributed. Regeneration code plus accession manifest.** dbAMP's licence file (`download/LICENSE` on its download page; saved as `data/raw/dbamp/LICENSE_2026-11-18.txt`, SHA-256 b2f9535a7d53a2ed…) states that dbAMP data are licensed "for academic use free of charge". The rest of the file is a liability and warranty disclaimer. It grants no right to redistribute.

*Decision.* The release ships no dbAMP records. It ships the regeneration code and an accession manifest: dbAMP IDs, the SHA-256 of `dbAMP2024.zip` and the retrieval date. Anyone holding the same dbAMP 3.0 file can then reproduce every figure. Asking the dbAMP team for permission to redistribute remains open to the study lead; until permission is granted, this decision stands.

**Release, summarised:**

| Source | Raw records in the release | Basis |
|---|---|---|
| DBAASP | yes, with the required acknowledgement | Terms and Conditions, retrieved 2026-11-17 |
| DRAMP (general, clinical) | yes, CC BY 4.0, citing DRAMP and the original articles | home-page licence statement, retrieved 2026-11-18 |
| DRAMP (patent) | no: authorisation required; stratum dropped | same |
| dbAMP | **no: code plus accession manifest** | licence file: academic use, no redistribution grant, retrieved 2026-11-18 |

## 36. Verification pass, 2026-12-13: identity, DBAASP API, corrections

**36a. Which method is which (read from the QMAP repository at 76f251a; both DOIs checked on Crossref).**

| Directory | Leaderboard row | Citation | Method |
|---|---|---|---|
| `Linear`, `HemoLinear` | Linear model on ESM2 embeddings, N/A | QMAP's own baseline | linear probe on ESM2 |
| `Antimicrobial-Peptides` | J. Witten and Z. Witten, 2019 | doi 10.1101/692681, "Deep learning regression model for antimicrobial peptide design" | one-hot CNN |
| `AMP_regression_EC_SA` | J. Cai et al, 2025 | doi 10.1021/acs.jcim.4c01749, "BERT-AmPEP60: A BERT-Based Transfer Learning Approach to Predict the Minimum Inhibitory Concentrations of Antimicrobial Peptides for ..." (Cai, Yan, Un, Wang; *J. Chem. Inf. Model.*) | BERT-AmPEP60 |

**Cai et al. IS BERT-AmPEP60**: the leaderboard row, the directory (its README is that paper's title) and the DOI agree. §5.3's claim that EC-SA trains BERT-AmPEP60 and that BERT-AmPEP60 is a leaderboard method stands. I did not re-read QMAP's published text for how it names the methods; that comparison is the user's. **The "top entry" wording needed fixing** (§1c banner). E. coli, full benchmark, Pearson over the five splits, from the released CSVs: Witten 0.5228 (0.4813-0.5737), Cai 0.5184 (0.4707-0.5641), Linear 0.3607 (0.3204-0.4092); high efficiency: Witten 0.2512, Cai 0.2875, Linear 0.1546. The README leaderboard row for Witten (0.47 / 0.51 / 0.56 and 0.10 / 0.22 / 0.33) matches neither of its own CSVs; the Cai and Linear rows do match. "Both neural methods on the leaderboard" is unaffected; "QMAP's top entry" should read "the leaderboard's two leading neural methods".

**36b. The numeric `activity` field exists; the independent reading is wrong about the API.** `https://dbaasp.org/v3/api-docs` (OpenAPI, "DBAASP API", version 4.0.1, paths `/peptides` and `/peptides/{peptideId}`), fetched 2026-12-13 and read in memory: `TargetActivityView` has `concentration` (string), `unit` (`UnitView`) **and `activity` (number, format float)**, with no description and no relation. Beside it, raw records from our snapshot: `>100` µM -> `activity` 111.932; `>64` µg/ml -> 64.0; `>100` µM -> 309.178; `>200` µM -> 3.604. The field is a µg/ml normalisation of the number and drops the relation; it is not the web UI's Activity column, which is probably the concentration string. The last record (`>200` µM giving 3.604, an implied weight of about 18) is a normalisation defect in DBAASP's own value; unresolved and not used anywhere. The original claim stands.

**36c. DBAASP redistribution is on hold** (§35 banner; `notes/dbaasp_redistribution_hold.md`). The snapshot is git-ignored (`data/raw/**`), not tracked, and not on `origin/main` (only manifests and the saved terms text are). `licensing_evidence.py` now fails while the snapshot is tracked or on origin without a sign-off, and a local pre-push hook refuses such a push.

**36d. Corrections supplied by the verification pass; I have not verified them against the sources, except the arithmetic.** (i) Zueco *et al.*: title "... and deleting them can cost more than keeping them"; modelling result is a null after cross-validated tuning; cite as prevalence prior art, never as a harm finding (a Crossref search for the title returned no match, so the title is unconfirmed here). (ii) Schuh *et al.* do not list provenance among their audit criteria (BenchAudit's own documentation lists duplicates, contamination, similar pairs, label conflicts and activity cliffs; I did not read the paper). (iii) DAVIS pair-count gap is deduplication: 442 protein entries -> 379 unique sequences, and 68 x 379 = 25,772 (arithmetic checked). These claims are in the manuscript, which is not in this repository; the notes did not contain them.

**36e. Byte-identical result files (checked 2026-12-13, md5).** In `eval_prev_works/AMP_regression_EC_SA/results/`, `full.csv` equals `full_es.csv` and `high_efficiency.csv` equals `high_efficiency_es.csv`. The "early-stopping" variants are therefore not separate results.

**36f. The unused censoring handler.** `data/dbaasp/dbaasp/utils.py:188`, `activity_parser(minAct, maxAct)`: when `maxAct` is infinite it returns `minAct * 8`, so `[X, inf)` becomes 8X; defined, called nowhere (the only `activity_parser` in the repository is its `def`). The pipeline instead pools through `data/dbaasp/build_dataset.py`, whose comments at lines 60 and 109 read "We keep track of all defined bounds (not <, >, or nan)" while the code keeps the finite side of a `>`. **Precision on placement:** the comment and the function are in two different files, not two blocks apart in one; what can be said is that the file that does the pooling states a rule the code does not follow while the file that holds a bound-aware handler is never called. The 8X factor is a rule of thumb for a doubling series and is not claimed here as correct, only as a censoring handler the labels do not use.

## 37. Freeze ref-3, scoped to the bound-substitution paper (2026-12-13)

- **Configuration.** `config.yaml` carries `reference_configuration` id `amp-discord-ref-3`, frozen 2026-12-13, git tag `config/ref-3` (local, not pushed), SHA-256 `a3e1e0f3171568bf4488a5b608d0aae5ecab57e40df5734c6d787e1502b8448b`, verified by `python -m src.utils.freeze_config --verify`. That tool did not exist although the config header named it; it is now written.
- **The floor key.** `negative_assertion_min_concentration` (4.0 µM, 4.0 µg/ml, default 0) moved from `dramp_activity_terms` to `thresholds`, where `axes.py` reads it, and its four readers were repointed. **This enables the floor in the conflict engine; under ref-1 and ref-2 it never ran.** `config_path_check` passes (0 missing paths).
- **What was regenerated.** Thirteen artefacts the paper cites, each from the clean committed tree (`e163a07`) under ref-3, with their input files at the recorded hashes: the QMAP replay, the AMPBench-MT, EC-SA, Witten and GRAMPA checks, the leaderboard-corpus check, the checkability measurement, the ladder and same-study artefacts, the raw-record reader, the metric effect, the metric decomposition, the method re-run, and the `silent_resolution` anchor. **Compared with the committed versions, no cited value changed**, except `silent_resolution`'s conflict-side counts (Type A cells 1,101 -> 1,086, the documented fixed-map and floor delta, §0), which this paper does not cite beyond the 75,496 / 16,053 anchors (unchanged). The decomposition file differs only in NaN entries.
- **Gate scope.** `figure_citation_gate` now enforces a paper scope of 13 figures: file and path resolve; clean tree; config matches the reference; no file the figure depends on (producer, helpers, config, stamp code) has a last commit that is not an ancestor of the artefact's commit; fixed organism map where the producer resolves axes. A negative control (a dependency changed after the artefact) fails as it should. `needs_map` is false for producers that never call `target_axis`: the bound scans, the raw reader, the QMAP metric artefacts. 13 of 13 pass; 4 of 4 gates pass.
- **Not covered by this freeze.** The 40 cross-database conflict figures are reported by the same gate but not enforced; they belong to the separate conflict paper, with the 120-row human organism audit (`organism_audit_score.py` cannot run without the labels). They have **not** been regenerated under ref-3 and the floor's effect on them is as measured in the floor sweep (§31), not re-derived here.
- **Not freezable:** DBAASP raw redistribution (hold, §35 banner). The release ships regeneration code, the accession manifest and hashes.

## 38. DBAASP redistribution: hold lifted, snapshot published (2026-12-13)

- The raw snapshot is tracked: `peptides_list.jsonl` (6,706,131 bytes, as pulled) and `peptides_detail.jsonl.gz` (12,631,326 bytes, deterministic gzip, SHA-256 18763c52…; it decompresses to the manifest's 215,770,352-byte file with SHA-256 2d18656d…, checked). The uncompressed detail file exceeds GitHub's 100 MB limit and stays ignored.
- The acknowledgement and the Pirtskhalava et al. 2021 citation (NAR 49(D1):D288-D297, DOI 10.1093/nar/gkaa991) are in `data/raw/dbaasp/ACKNOWLEDGEMENT.txt`, verbatim, copied from the live page and string-matched against it. `licensing_evidence.py` now fails if the snapshot is untracked, does not hash to the manifest, or the acknowledgement text or DOI is absent. Any release, supplement or archive must carry the acknowledgement.
- The `pre-push` hook and the hold check are removed. Evidence re-hashed against the live page, not the PDF (empty body): terms_2026-12-13.txt SHA-256 4153aac8…. The 2026-11-17 text is kept.

## 39. After the laundering check: three follow-ups (2026-12-13)

**Decision (user):** the cross-database conflict work is a SEPARATE second paper; this paper stays on bounds substituted as point values in benchmark labels. 6.1% on the strict strain cut does not carry a combined thesis; species-level pooling of strain differences is not laundering. Nothing restructured.

**39a. The anchor carried phantom pairs; corrected.** 669 DBAASP records are multimers with no top-level `sequence`; 525 of them have an antibacterial MIC row. `inter_study_disagreement` keyed those on the empty string, so every multimer's rows for a species were pooled into one pair that joins to nothing and mixes different peptides: 102 of 74,162 pairs, 5 of 15,845 pure-bound pairs. They are now set aside and counted (`excluded_empty_sequence_key` in the artefact); `ladder_and_same_study` had the same defect (2,885 rows set aside). Regenerated under ref-3 from the clean commit (`2db9c0d`); `same_study_raw_read` follows; prefreeze gate 4/4, paper-scope gate passes.

| quantity | first version | corrected |
|---|---|---|
| pairs (sequence, species) | 74,162 | **74,060** |
| pure-bound pairs (the denominator) | 15,845 | **15,840** |
| of those, no exact value anywhere (dbAMP 8, DRAMP 43 unchanged) | 15,794 (99.68%) | **15,789 (99.68%)**, 0.99678 |
| bound + exact value from different studies, qualifying / with a ratio | 950 / 765 | **920 / 745** |
| lost to conversion (modified peptides) | 185 | **175** (19.0% of 920) |
| ratio exact/bound, primary: median, quartiles | 0.187, 0.061-0.523 | **0.1875, 0.0625-0.532** |
| same-study pairs (bound and value, one study) | 2,446 | **2,441** |
| of which all eight fields equal / and note equal | 616 / 545 | **611 / 540** |
| of those, in two DBAASP entries that differ in a non-SMILES structure field | 545 | **540** (same-entry 71 unchanged) |
| row-level sensitivity (every bound/value combination) n | 24,835 | **5,279** (phantom pairs carried 19,556 combinations; p90 2.0 -> 1.56) |

The unit-keyed anchor in `silent_resolution.json` (75,496 pairs, 16,053 all-bound, cited as the §30 anchor and by the gate) has the SAME defect: joinable it is **75,361 / 16,043** (135 and 10 empty-key). **Corrected later the same day (§39f).** Originally left open: `silent_resolution.py` is a dependency of nine gated artefacts, so editing it means regenerating all of them. Open decision. `laundering_check` already works on the 15,840 joinable pairs.

**39b. Papers read for the same-strain, same-article cells (in memory, Europe PMC / PMC; none saved).** Of the seven PMIDs behind the 11 same-strain same-article cells, four are subscription-only with no open copy and were NOT read (31212183, the named first target; 31181304; 31199117; 31194548). Three read:
- 25494332 (PLoS One 2014, T9W, *S. aureus* ATCC 29213): the paper reports **MIC = 128 µM and MBC > 128 µM**. DBAASPS_7768 holds both rows correctly (MIC `128`, MBC `>128`) and DRAMP holds `MIC=128`. The cell compares DRAMP's MIC with DBAASP's MBC bound: a measure mix made by the cell, not an error in either database (the "same measure only" sensitivity drops it).
- 10223951 (Antimicrob Agents Chemother 1999, Table 2, BacP1 `RLCRIVPVIRVCR`, *S. aureus* ATCC 25923): the paper reports **MIC 64 µg/ml for the cyclic peptide (BacP1) and MIC > 64 for the reduced one (Lin BacP1)**. DRAMP04053 (cyclic, `MIC=64`) and DBAASPS_1092 (Lin BacP1, `>64`; its P. aeruginosa 32 also matches the table) are each correct for their own molecule. Two molecules share one sequence key; the join made the cell.
- 10085049 (Infect Immun 1999, Table 2; CP208 `KKKSFIKLLTSAKVSVLTTAKPLISS`, CP209 `WKVFKSFIKKASSFAQSVLD`): the paper reports **MIC = 64 µg/ml for CP208 against *P. aeruginosa* H744 and for CP209 against Z61**, and `>64` for the other four strains of each. DRAMP04276/7 carry exactly those (`MIC=64`, strain tags H744 / Z61; their *E. coli* 32 / 11 match too, which supports the alignment of the flattened table). DBAASPS_186/187 carry `>64` for all five strains, including those two. **Here DBAASP holds a bound where the paper reports a value**: a smaller finding about one entry pair (2 cells), not about DRAMP.
- Result. In all three DRAMP matches the paper; in none did DRAMP drop a relation. The three cells have three different causes: a measure mix (MIC against MBC), a molecule mix (cyclic against reduced), and one DBAASP entry pair that turned two reported values into bounds. So the cell population does not point to relation-dropping in DRAMP at the source level; the direction the user's rule asked about is "DRAMP faithful" in 3 of 3, with the mechanism mixed, and the reading stops there. The four paywalled papers (including 31212183, the named first target) are unread: the reading is 3 of the 7 PMIDs, not a sample of the 11 cells (they cover 4 cells). Not read: DRAMP21342.

**39c. Free-text ceilings reach (`freetext_ceiling_reach.py`; join (UPPER sequence, canonical species); ±5% against the free-text dose in µM, permutation null 2,000 draws).**
- DBAASP note ceilings: 5,939 rows with concentration `NA` and a not-active note naming a dose. 81 are multimer rows (empty key); of the 5,858 left, 4,769 are antibacterial (993 antifungal, 48 antiparasitic, 28 antiviral, 20 oomycete); 5,848 carry NO activity-measure group (8 MIC, 2 MBC). 304 antibacterial rows have no µM dose (non-standard residues). Result: **3,859 antibacterial pairs, 3,416 with no numeric concentration row at all**, 443 with one.
- What the five benchmarks do: of the 3,416 note-only pairs, **0 are in QMAP; 0 of the 973 in EC-SA's two species; 0 in Witten & Witten's DBAASP.data; 0 among GRAMPA's DBAASP-origin rows; 1 in AMPBench-MT** (a three-source row, not sole-DBAASP). They are dropped. QMAP's code agrees: `parse_activity('NA')` returns NaN (`target_base.py:61`), its construction code never reads a note field, and its filter keeps only `activityMeasureType == 'MIC'` (a row with no measure group fails it; QMAP used an earlier DBAASP pull, so that last link is inferred). On the 443 mixed pairs a stored value equals a note dose in 60 of 340 (QMAP, null 12.7, p97.5 20), but only 12 of 287 once doses already stated by a numeric row are removed (null 7.7, p97.5 13); EC-SA 0 of 80; GRAMPA 2 of 125; Witten 1 of 117. No sign that any benchmark reads a number out of a note. **This is silent data loss, not a second substitution route.**
- One open lead, not DBAASP: 71 note-only pairs appear in AMPBench-MT via other databases (14 GRAMPA+YADAMP, 21 DRAMP, ...), and in 10 of them the stored value equals the DBAASP note dose (null 1.0, p97.5 3; 7 are GRAMPA;YADAMP rows, e.g. 150 µM for three insect-defensin-like sequences on *S. aureus*). Whether YADAMP stored a ceiling as a value, or two sources report the same top dose, is UNRESOLVED; it was not traced to a record.
- DRAMP relation-less doses: 1,639 Target_Organism parentheticals with a dose unit and no parsed measurement (254 with a measure word, 145 readable as measure, value, unit). Only 392 sit on a species-rank organism (106 bacterial; 227 `other` kingdom, e.g. cell lines); 1,079 of the 1,639 are not bacterial at all. Present in AMPBench-MT 34 entries (31 pairs), GRAMPA 37 (32), Witten 35 (30); QMAP 22 and EC-SA 13 only because DBAASP holds the pair. On rows that name DRAMP as origin, the stored value equals a dose in the parenthetical in 7 of 12 (AMPBench-MT; null 0.8, p97.5 3), 5 of 7 (GRAMPA), 4 of 9 (Witten): **where DRAMP is the source, these benchmarks do read the number out of the parenthetical and keep it as a value.** Whether any of those doses is a bound cannot be told from DRAMP's text (no sign), so a substitution is not demonstrated; the reach is a few dozen pairs.
- Caveat on presence: Witten and GRAMPA species strings that do not resolve to a species (10,016 DBAASP.data rows, 1,720 DRAMP.data rows) are not joinable, so their presence counts are lower bounds.

**39d. Recorded for the second paper (NOT measured).** Strain pooling looks like an independent source of species-level conflicts: a cell compares records on (sequence, species) while the records name different strains (DRAMP02348: MIC=128 for strain 97-4, MIC>128 for strain 99-1). It has never been quantified. Belongs with the conflict work; see notes/second_paper_strain_pooling.md.

**39c addendum (counted on all rows, not only convertible doses; `reach_summary` in `freetext_ceiling_reach.json`, stamped clean at `e0bdfed`).** Antibacterial DBAASP rows with concentration `NA` and a not-active note naming a dose: **4,769 rows on 4,089 pairs** (multimer rows excluded). On **3,623 pairs (4,108 rows) no concentration-held row of any measure exists**; **3,548 of those pairs (4,030 rows) reach none of the five artefacts under any origin**. 75 pairs (75 rows) appear in an artefact through another database only; 3 pairs name DBAASP as origin: one in AMPBench-MT (stored 1.02 µM, note dose 31.2 µM: not equal) and two in Witten & Witten's DBAASP.data on the sequence `TVVXNA`, whose non-standard residue gives no µM conversion, so whether the stored number is the note's cannot be tested (UNRESOLVED, two pairs). A further 466 pairs (661 rows) carry the note ceiling beside numeric rows. The 3,859 / 3,416 of the first count were pairs with a convertible dose only.

## 39e. BATTLE-AMP read (2026-12-13)

**Citation correction.** Szymczak *et al.*, *Briefings in Bioinformatics* 27(6):bbag649, published 24 November 2026, doi:10.1093/bib/bbag649, exists and was read here from the user's copies of the article and its supplementary text. I find no statement in the repository's notes that it does not exist; the nearest are the citation row (bioRxiv only) and "bioRxiv full text unreadable here", which recorded an access failure, not a fact about the paper. Any statement elsewhere that the paper does not exist came from a search that did not find it, not from a check of the data.

**What the two documents say about censoring, mass and units** (grep over both for censor, bound, inequality, "greater than", relation, qualifier: no hit in either; page and section references are to the user's PDFs):
- Supplementary S1, "Activity measurement curation", criterion (v): a measurement is kept if it has "a non-empty numeric concentration value". Nothing says what is done with a concentration written `>X` or `<X`.
- Main text, regression section: a mass concentration "varies with peptide molecular weight", so longer peptides "may cross a fixed threshold at different molar concentrations"; comparison deferred to Supplementary S8 and Figure S7.
- S8 converts all MIC values to µM, re-derives the StrainActivity labels under each unit with the same 32 and 128 thresholds, and reports that the unit changes which peptides count as active, the effect driven by peptide length: smallest for peptides of 10 residues or fewer, "roughly a quarter" of peptides in the 31-40 residue bin on *E. coli* ATCC 25922 (Fig. S7a); 32 µM corresponds to a median of 62 µg/ml on these peptides; and the unit "changes the difficulty of the classification task itself" (S8). It concludes that µg/ml is the more conservative choice.
- S5, "MIC unit harmonization": predictions in µM are converted to µg/ml with a molecular weight computed from the sequence (C[µg/ml] = C[µM] x MW[Da]/1000) and "Ground-truth labels undergo the same conversion". The weight is the sum of residue masses plus 18.01 Da.
- Thresholds: active at MIC <= 32 µg/ml, inactive at >= 128 µg/ml, (32, 128) excluded; per peptide, the minimum MIC across qualifying measurements (S1).

**Answers.** (1) Does the supplement analyse the conversion of censored values? **No.** (2) Does it discuss molecular weight entering a target? **Yes**, explicitly, as unit-dependent thresholds (S8) and as a conversion applied to the ground truth (S5). (3) Does it describe a converted label becoming a function of mass? **Yes, for exact MIC values**: the label of a peptide at a fixed numeric threshold depends on its molecular weight through the choice of unit, quantified by length bin. It does not say anything about a bound.

**Consequence for section 4.4 (the claim as recorded in `paper_structure.md`: "the mass-unit mechanism, µg/ml bounds converted by molecular weight, is separate").** A general statement that a unit conversion makes a threshold label depend on molecular weight is **not novel**: BATTLE-AMP states it and measures it for exact values, and must be cited where that general point is made. What the supplement does not contain is the censored case: a `>X µg/ml` ceiling that is a property of the assay is converted into a molar number whose value depends on the peptide and is then read as a measurement. The narrowing is from "labels depend on mass" to "a bound, whose meaning does not depend on mass, acquires a mass-dependent value". Whether BATTLE-AMP's own pipeline passes bounds through is the item-4 test (not yet run; it needs their repository).

## 39f. silent_resolution anchor corrected; nine dependent artefacts regenerated (2026-12-13)

`silent_resolution.py` set aside 2,885 multimer rows that were keyed on an empty sequence (producer commit `feae864`; artefacts committed `96a00ef`, each stamped clean at `feae864`, all from the fixed organism map). Eight of the nine dependent artefacts are value-identical (QMAP replay, AMPBench-MT, EC-SA, Witten, GRAMPA, leaderboard corpus, ladder and same-study, and `inter_study_disagreement` apart from the anchor text). `silent_resolution.json` moved 54 values, all explained by the 135 empty-key pairs it no longer holds:

| quantity | before | after |
|---|---|---|
| unit-keyed pairs | 75,496 | **75,361** |
| all-bound (pure-bound) pairs | 16,053 | **16,043** |
| mixed, contradictory (the "coexisting" pairs) | 3,398 | **3,357** |
| mixed, consistent / no bound | 81 / 55,964 | **80 / 55,881** |
| coexisting pairs with a value and a bound on one named strain | 1,896 | **1,867** |
| of which a recorded condition differs / identical conditions | 941 / 955 | **922 / 945** |
| widest-pair fold: over 8-fold / over 4-fold | 1,451 (42.7%) / 1,929 | **1,412 (42.1%) / 1,889** |
| closest-pair fold: within 2-fold | 1,949 (57.4%) | **1,921 (57.2%)** |
| bound/value row pairs whose medium differs (a per-row-pair counter) | 3,056 | **725** |
| Type A cells / with a bound negative | 1,086 / 769 | unchanged |

The medium counter is the large move: it counts bound/value ROW pairs, and the phantom pooled pairs carried most of them. A wrong number became right; it is not a regression. Lines left as they were because they record what an earlier run produced, not a current figure: the ref-2 versus fixed-map comparison tables (16,291 versus 16,053), the held GRAMPA "drops them" paragraph, the 3,401 stock-map count, and the §37 regeneration record. Neither 3,398 nor 1,896 is in the manuscript (user).

## 39g. BATTLE-AMP released tables: stated test and prevalence check (2026-12-13)

*Population:* the released `data/dbaasp/dbaasp_activity.csv` (33,272 DBAASP rows after their CFU, medium, pH, salt, MIC and non-empty-concentration filters) and the classification and regression tables under `data/activity/`, from `szczurek-lab/battleamp-snakemake` commit `8c659c0c` (shallow clone outside this repo, files read only as CSV; submodules not fetched). *Join key for the prevalence check:* (UPPER sequence, canonical species). *Producer:* `battleamp_bound_check.py`, artefact stamped clean at `b936da3`.

**The test, stated before the tables were read.** Prediction: if the pipeline keeps a row on a non-empty (not numeric) `concentration` and takes the minimum of the `activity` column, then a record `>16 µg/ml` is the value 16 and the peptide is labelled active. It would have failed if no released row had a `>` relation with an `activity` value at or below 32, or if every active label also rested on a non-bound row. Read from the code (`scripts/data_preparation/03_clean_dbaasp.py` line 165, `05_get_activity_datasets.py` lines 26-30), not inferred from the paper; the repository's README, docs, scripts and workflow rules contain no mention of censoring or of `>` as a relation.

**Result: the prediction holds, as a statement about the released rows.**
- Filtered population: 8,274 of 33,272 rows (24.9%) carry a `>` concentration. By the number the table stores in `activity` (µg/ml): **348 below 32, 156 equal to 32**, 2,314 between 32 and 128, 5,456 at or above 128. For µg/ml rows `activity` equals the stated number in 4,020 of 4,022; for µM rows it is the DBAASP-supplied µg/ml figure, above the stated µM number in 3,872 of 4,252.
- General-activity table (`broad`): 3,415 peptides labelled active; **43 have every row at or below 32 µg/ml a `>` row** (31 where all such bounds are below 32, 12 where one equals 32). Across the 15 classification tables the count runs from 12 to 62 per table. One released example: peptide 19934 (`WRT`), `>64 µM` stored as 29.4752 µg/ml on four targets, labelled active.
- MIC-regression tables (the target equals the minimum `activity` in every case): *E. coli* ATCC 25922, **493 of 2,535 peptides** have the target set by `>` rows only (28 at or below 32); *S. aureus* ATCC 25923, **366 of 1,570** (12 at or below 32).
- Prevalence check, same form as the other five artefacts: on 3,340 (sequence, species) pairs where our snapshot holds only `>X` rows and the five species tables hold a value, **3,339 (99.97%) store the bound** within 5%; permutation null mean 265.7 (7.95%), 97.5th percentile 294, max 308; the control (pairs with values only, against their minimum) reaches 8,707 of 9,780 (89.0%). Unlike the other tables, the release keeps the `>` string beside the number, so this is also visible row by row.

**What this does not establish.** Nothing about intent, about whether the authors handle bounds elsewhere in material not read here (the model submodules, the web service, the Zenodo predictions), or about any benchmark conclusion: no model result was re-run. The 43 peptides are 1.3% of the general-activity actives. Their pull of DBAASP differs from ours (V4, 2026), which the control shows.

## 39h. Uniform re-run of the six prevalence checks (2026-12-14; revised 2026-12-21)

*Producer:* `uniform_bound_match.py` (committed before the run; artefact stamped clean at `17eea98`, fixed organism map). The six existing artefacts and producers are untouched; the figures in §1d, §1e, §39g and `paper_structure.md` stand under their own rules. This section re-measures the same tables under one rule and prints each earlier figure beside the new ones. *Revised 2026-12-21:* rows are labelled as §1d and §1e name them; rates are never rounded to 100.0% when they are not total (3,339 of 3,340 is 99.97%); the sibling-id query below was added.

**Rows and families.** Seven rows from five artefact families. **GRAMPA (Witten & Witten) contributes two rows:** the raw scrape `DBAASP.data` (§1d's first level, "Witten, QMAP's vendored copy") and the released table `grampa.csv`; they are one family's two levels, not two independent tables. The `Antimicrobial-Peptides` training corpus (§1e) also contributes two rows, all rows and its DBAASP-only subset (the subset is inside the all-rows row). AMPBench-MT, EC-SA and BATTLE-AMP contribute one each.

**The rule.** Unit: one (UPPER sequence, canonical species) pair; every source's species string goes through one canonicaliser (initial+epithet map, then `organism.normalise`, species rank). Population: DBAASP pairs whose MIC rows are `>X` only (V4 snapshot), held by the source, with a positive bound and a positive stored value in µM. Stored side: every stored value the source holds for the pair, duplicates collapsed. Bound side: every `>X` bound of the pair; µg/ml → µM with our average-mass `mw`. A pair matches when any stored value is within ±tol of any bound, |stored/bound − 1| ≤ tol. No geometric-mean candidate, no median, no minimum. Windows ±0.1%, ±1%, ±5%, ±11%, all reported. Null: each source's stored-value lists permuted among its own pairs (a list moves as a unit), 2,000 permutations, seed 20261218, the four windows read off the same permutations. Species scope is each source's own and is stated per row.

| Artefact (as §1 names it) | Family; § | Scope (native) | Window | n | Matches | Rate | Null mean | Null p97.5 | Earlier figure (its own rule) |
|---|---|---|---|---|---|---|---|---|---|
| AMPBench-MT | AMPBench-MT; §1d | every species the table holds (species rank), all contributing sources | ±0.1% | 5,846 | 5,649 | 96.6% | 2.5% | 2.9% | 5,319/5,529 (96.2%), null 8.4%; dpMIC <= 0.05 log10 (-10.9% / +12.2%); n = table rows |
|  |  |  | ±1.0% | 5,846 | 5,653 | 96.7% | 3.0% | 3.4% |  |
|  |  |  | ±5.0% | 5,846 | 5,655 | 96.7% | 5.1% | 5.7% |  |
|  |  |  | ±11.0% | 5,846 | 5,659 | 96.8% | 8.1% | 8.8% |  |
| EC-SA collection, EC.csv | EC-SA; §1d | E. coli only | ±0.1% | 725 | 714 | 98.5% | 2.4% | 3.6% | 737/741 (99.5%), null 6.0%; +-5% relative, µM; n = peptide rows (joined on DBAASP id) |
|  |  |  | ±1.0% | 725 | 714 | 98.5% | 3.1% | 4.3% |  |
|  |  |  | ±5.0% | 725 | 714 | 98.5% | 6.3% | 8.1% |  |
|  |  |  | ±11.0% | 725 | 714 | 98.5% | 9.9% | 12.1% |  |
| GRAMPA raw DBAASP.data (Witten, QMAP's vendored copy) | GRAMPA; §1d | every species in the file (species rank) | ±0.1% | 4,543 | 4,528 | 99.7% | 3.0% | 3.4% | 5,250/5,263 (99.8%), null 5.8%; exact equality in the row's own unit; n = (DBAASP id, species) pairs |
|  |  |  | ±1.0% | 4,543 | 4,528 | 99.7% | 3.4% | 3.9% |  |
|  |  |  | ±5.0% | 4,543 | 4,529 | 99.7% | 5.4% | 6.1% |  |
|  |  |  | ±11.0% | 4,543 | 4,530 | 99.7% | 8.2% | 9.0% |  |
| GRAMPA grampa.csv, the released table | GRAMPA; §1d | rows whose database is DBAASP (species rank) | ±0.1% | 4,324 | 4,312 | 99.7% | 2.7% | 3.2% | 4,643/4,653 (99.8%), null 5.4%; +-5% relative, µM; n = (DBAASP id, species) pairs |
|  |  |  | ±1.0% | 4,324 | 4,312 | 99.7% | 3.2% | 3.7% |  |
|  |  |  | ±5.0% | 4,324 | 4,313 | 99.7% | 5.3% | 5.9% |  |
|  |  |  | ±11.0% | 4,324 | 4,314 | 99.8% | 8.1% | 8.9% |  |
| Antimicrobial-Peptides training corpus, all rows | Antimicrobial-Peptides corpus; §1e | E. coli only | ±0.1% | 571 | 529 | 92.6% | 3.0% | 4.2% | 535/571 (93.7%), null 6.9%; +-5% relative, µM; n = corpus rows |
|  |  |  | ±1.0% | 571 | 530 | 92.8% | 3.8% | 5.3% |  |
|  |  |  | ±5.0% | 571 | 532 | 93.2% | 6.8% | 8.8% |  |
|  |  |  | ±11.0% | 571 | 532 | 93.2% | 10.5% | 13.0% |  |
| Antimicrobial-Peptides training corpus, DBAASP-only rows | Antimicrobial-Peptides corpus; §1e | E. coli only; rows whose every source host is DBAASP | ±0.1% | 498 | 492 | 98.8% | 2.9% | 4.2% | 495/498 (99.4%), null 7.1%; +-5% relative, µM; n = corpus rows |
|  |  |  | ±1.0% | 498 | 492 | 98.8% | 3.7% | 5.4% |  |
|  |  |  | ±5.0% | 498 | 492 | 98.8% | 7.0% | 9.2% |  |
|  |  |  | ±11.0% | 498 | 492 | 98.8% | 10.5% | 13.1% |  |
| BATTLE-AMP species tables | BATTLE-AMP; §39g | the five species tables (species rank) | ±0.1% | 3,340 | 2,590 | 77.5% | 2.2% | 2.7% | 3,339/3,340 (99.97%), null 8.0%; +-5% relative, µg/ml; n = (sequence, species) pairs |
|  |  |  | ±1.0% | 3,340 | 3,339 | 99.97% | 4.0% | 4.7% |  |
|  |  |  | ±5.0% | 3,340 | 3,339 | 99.97% | 6.6% | 7.4% |  |
|  |  |  | ±11.0% | 3,340 | 3,339 | 99.97% | 9.9% | 11.0% |  |

**Reading the table (measured, no more).**
- At ±5%, rates run from 93.2% (Antimicrobial-Peptides corpus, all rows) to 99.97% (BATTLE-AMP, 3,339 of 3,340); null means at ±5% run from 5.1% (AMPBench-MT) to 7.0% (corpus, DBAASP-only); the highest p97.5 is 9.2%.
- AMPBench-MT is 96.6% at ±0.1% and 96.8% at ±11%: its rate does not depend on the window, so the ±0.05-log10 window (−10.9% / +12.2%) of the earlier 96.2% did not inflate it. Its null does depend on the window (2.5% at ±0.1%, 8.1% at ±11%).
- BATTLE-AMP is 77.5% at ±0.1% and 99.97% (3,339 of 3,340) at ±1% and above. Cause, measured: for rows whose DBAASP bound is molar, the stored µg/ml number is DBAASP's own `activity` field (peptide 19934, `WRT`, `>64 µM`, is 29.4752 in our DBAASP snapshot and in the BATTLE-AMP table, i.e. 460.55 Da implied against our 461.52 Da). Over the 1,251 peptides with a `>X µM` row in their table, |our mass / implied mass − 1| has median 0.097%, 90th percentile 0.24%, maximum 0.52%, and 52% are within 0.1%. The ±0.1% column therefore measures the mass-model gap for molar-native bounds, not a difference in what the table holds. Mass-native bounds match 1,594 of 1,595 at ±0.1%.
- Denominators moved from the earlier figures because the key moved to (sequence, species) with a common canonicaliser: AMPBench-MT 5,529 → 5,846, EC-SA 741 → 725, raw `DBAASP.data` 5,263 → 4,543, `grampa.csv` 4,653 → 4,324; the corpus and BATTLE-AMP are unchanged (571, 498, 3,340). The sibling-id query below measures how much of that movement is pairs leaving the pure-bound class.
- Rates under the uniform rule are within 1.1 points of the earlier ones for every row except BATTLE-AMP at ±0.1% (above). The corpus (all rows) moves from 93.7% to 93.2% at ±5% (the geometric-mean candidate of its own rule is no longer offered; the effect of that single change was not isolated).

**Sibling-id query (added 2026-12-21).** The three sources whose earlier checks keyed on the DBAASP id (EC-SA `ID`, and the DBAASP id in the URL of the raw scrape and of `grampa.csv`) classified a pair as pure-bound from that one id's rows. Keyed on (sequence, species), a pair pools every DBAASP id that shares the sequence. Of the (id, species) pairs pure-bound under id keying, how many are not pure-bound under sequence keying, and does another DBAASP id of the same sequence carry an exact value (a DBAASP MIC row of kind `value`)?

| Artefact | (id, species) pairs pure-bound under id keying | Still pure-bound under sequence keying | Left the class | Left, with another DBAASP id of the same sequence carrying an exact value | …carrying any value kind (value, range, `<`) | No DBAASP pair under the sequence key (not counted as left) | Left into coexisting / values-only |
|---|---|---|---|---|---|---|---|
| EC-SA collection, EC.csv | 741 | 723 | 18 | 18 (100.0%) | 18 (100.0%) | 0 | 18 / 0 |
| GRAMPA raw DBAASP.data (Witten, QMAP's vendored copy) | 4,939 | 4,560 | 351 | 320 (91.2%) | 351 (100.0%) | 28 | 348 / 3 |
| GRAMPA grampa.csv, the released table | 4,662 | 4,341 | 305 | 279 (91.5%) | 305 (100.0%) | 16 | 305 / 0 |

Every pair that left has another DBAASP id of the same sequence carrying some value kind (0 without), so the loss of pure-bound pairs is entirely pooling across ids of one sequence; for 91% of the pairs in the two GRAMPA rows, and all 18 in EC-SA, that sibling carries an exact value, and the rest carry a range or a `<` bound only. The id-keyed denominator counts only the (id, species) pairs whose values entered the uniform test (numeric value, convertible unit, species resolved); it differs from the 5,264 of the earlier artefact for that reason. Three raw-scrape pairs left into values-only (no bound under the sequence key); that was not examined. This is the first measurement of how often one sequence has several DBAASP ids; whether those ids describe one molecule is not tested here (notes §39b has two papers where they do not).

**AMPBench-MT species strings.** 73,656 rows hold 2,488 distinct species strings; 1,317 resolve to a canonical species (rank species) and 1,171 do not (3,616 rows, outside every species-keyed test). The resolved strings land on 991 canonical species; 314 of those are reached by more than one string (326 strings collapse into another string's species, touching 51,033 rows). 342 strings resolve only through the initial+epithet map (`T. viride`, `C.krusei`). 1,634 of 68,388 (sequence, species) keys hold more than one table row after canonicalising. Largest merges, e.g. `trichoderma viride` ← `T. viride`, `T.viride`, `Trichoderma viride`; `pseudomonas putida` ← `P.putida`, `Pseudomonas putida`, `Pseudomonas putidaATCC 17426`.

**Observed matches split by the unit DBAASP recorded for the bounds.**

| Artefact | Window | Matches / pairs by the unit DBAASP recorded for the bounds (molar = µM/nM/mM, mass = µg/ml) |
|---|---|---|
| AMPBench-MT | ±0.1% | mass 2,848/2,951; mass+molar 16/25; molar 2,785/2,870 |
| AMPBench-MT | ±5.0% | mass 2,852/2,951; mass+molar 16/25; molar 2,787/2,870 |
| EC-SA collection, EC.csv | ±0.1% | mass 376/378; mass+molar 2/4; molar 336/343 |
| EC-SA collection, EC.csv | ±5.0% | mass 376/378; mass+molar 2/4; molar 336/343 |
| GRAMPA raw DBAASP.data (Witten, QMAP's vendored copy) | ±0.1% | mass 2,193/2,193; mass+molar 18/18; molar 2,317/2,332 |
| GRAMPA raw DBAASP.data (Witten, QMAP's vendored copy) | ±5.0% | mass 2,193/2,193; mass+molar 18/18; molar 2,318/2,332 |
| GRAMPA grampa.csv, the released table | ±0.1% | mass 2,194/2,194; mass+molar 18/18; molar 2,100/2,112 |
| GRAMPA grampa.csv, the released table | ±5.0% | mass 2,194/2,194; mass+molar 18/18; molar 2,101/2,112 |
| Antimicrobial-Peptides training corpus, all rows | ±0.1% | mass 272/295; mass+molar 3/5; molar 254/271 |
| Antimicrobial-Peptides training corpus, all rows | ±5.0% | mass 275/295; mass+molar 3/5; molar 254/271 |
| Antimicrobial-Peptides training corpus, DBAASP-only rows | ±0.1% | mass 251/252; mass+molar 3/5; molar 238/241 |
| Antimicrobial-Peptides training corpus, DBAASP-only rows | ±5.0% | mass 251/252; mass+molar 3/5; molar 238/241 |
| BATTLE-AMP species tables | ±0.1% | mass 1,594/1,595; mass+molar 8/8; molar 988/1,737 |
| BATTLE-AMP species tables | ±5.0% | mass 1,594/1,595; mass+molar 8/8; molar 1,737/1,737 |

**Not established here.** Nothing about which source copied from which, nor about how a table was built; the match is a property of the released numbers. The windows are relative to the bound in µM with our mass model on both sides. The corpus and EC-SA are *E. coli* only by construction; the others hold many species (AMPBench-MT 205, raw scrape 203, `grampa.csv` 201, BATTLE-AMP 5 in the test).
