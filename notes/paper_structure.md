# Paper structure (2026-12-13): the practice is the subject, QMAP is the demonstration

Status: outline mapping the existing notes onto the new structure. The prose of §0/§1 in
`labelling_methods.md` is NOT yet rewritten; it still leads with QMAP and carries the
"corrected 2026-12-12" banners. Rewriting it from this outline is the next step, to be done once
the user confirms the order below. Every figure carries its population, denominator and join key
(standing rule); every absence is "in these three databases, at these snapshot dates".

## 1. The mechanism and its two regimes
Claim: a `>X` record is turned into the number X before it reaches a label.
- Regime A, at the parse: the scraper reads the first number in the cell (Witten & Witten,
  `DBAASP.ipynb` cell 3, regex `[0-9]+\.?[0-9]*`), so `>128` is stored as 128 and nothing downstream
  sees a bound. Evidence: raw `DBAASP.data` has 43,034/43,036 plain numbers, none beginning `>`.
- Regime B, at the pool: the bound is parsed correctly and then pooled as a finite value (QMAP:
  `[X, inf)` contributes X to the per-peptide minimum, then an IQR-filtered mean).
- Both give the same label; the code paths differ. Sources: notes §1 (QMAP replay, 99.96% exact),
  §1d (GRAMPA scraper and table).
- The mass-unit mechanism (µg/ml bounds converted by molecular weight, §4.4) is separate and holds
  from the arithmetic whatever a bound is worth. Keep it in its own subsection.
  **Narrowed 2026-12-13 (notes §39e):** BATTLE-AMP's supplement (Brief Bioinform 2026, bbag649, S5 and S8) already shows
  that a fixed threshold in µg/ml versus µM changes labels as a function of molecular weight, for exact values.
  Cite it for the general point; the claim that stays ours is the censored case (a bound acquiring a mass-dependent value).

## 2. Prevalence across four tables (measured, not asserted)
| Table | Population on DBAASP pure-bound pairs | Carry the bound | Null | Notes |
|---|---|---|---|---|
| QMAP labels | 13,528 joined labels (22.0%) | 99.3% | permutation | §1 |
| GRAMPA `grampa.csv` | 4,653 pairs | 4,643 (99.8%) | 5.4% (max 6.4%) | §1d |
| EC-SA (BERT-AmPEP60 training file) | 741 rows on pure-bound E. coli pairs | 737 (99.5%) | 6.0% (max 9.2%) | §1d |
| AMPBench-MT, inherited rows | 5,529 rows on pure-bound pairs | 5,319 (96.2%) | 8.4% (max 9.5%) | §1d; its own DBAASP path is clean |
| `Antimicrobial-Peptides` training corpus | 571 of 3,401 rows (16.8%) | DBAASP-only 495/498 (99.4%) | 7.1% (max 11.0%) | §1e |
| BATTLE-AMP released species tables | 3,340 pure-bound (sequence, species) pairs present | 3,339 (99.97%) | 7.95% (max 9.2%); control on values-only pairs 89.0% | §39g; the release keeps the `>` string beside the number; 43 of 3,415 general-activity actives rest only on `>` rows |
- Undeterminable and to be stated so: AMPBench-MT's own pipeline (no construction code released),
  PathoMIC (no data or construction code), Yan et al. (not tested). EC_SA seed variance unrun
  (RAM).
- Sharpest sentence available, now measured: both neural methods on QMAP's leaderboard are trained
  on data carrying the same artifact as the labels they are scored against (§1d, §1e).

## 3. Whether it matters: nothing can check it
- 15,789 of 15,840 pure-bound pairs (99.7%) have no exact value anywhere in the snapshot; upper
  bound (sequence-as-written matching). §1e. (Corrected 2026-12-13 from 15,794 of 15,845: five pairs
  were keyed on an empty sequence; notes §39a.)
- Inter-study disagreement (745 pairs; median exact/bound 0.19; first version 765) is reported as disagreement only: a
  selected set. It is not a measure of bound error and is not used to size any harm. §1e.
- Two-fold ladder (corrected 2026-12-13): ~86% of bounds sit on a two-fold family in their native
  unit (baseline 10%); µg/ml-native bounds fall to 11.9% after conversion to µM, so the conversion
  erases the structure that marks a ceiling (beside the mass finding, §4.4). The 2x floor itself is
  supported, not tested. Same-study pairs: direction unexplained after matching on all recorded
  fields (611 pairs, median 0.25; first version 616): resolved 2026-12-13 as the sequence key joining different
  molecules (540 of 611 span two entries that differ in structure fields; lipidated, amidated, cyclic
  variants) plus unrecorded assay conditions; `>X` itself is not overloaded in the five papers traced
  (notes §1e). Not a finding about bound conservatism.

## 4. QMAP as the worked case for metric consequences
§1b (metric effect, covariance decomposition, MW ceiling ladder), §1c (paired per-split gap: sd
0.0318 is 7.3x the mean gap 0.00438, SE 0.0142, 0.31 SE from zero), the QMAP-vs-GRAMPA paragraph
held under a SUPERSEDED banner (now convergence, not divergence). Scope statements keep their
populations: 442 E. coli label-split pairs = 8.1% of scored; 3,968 test labels = 11.2% of 35,361.

## 5. Limitations
Lower bounds throughout (DBAASP holds the pair only in part); the 1,313 unjoined labels; modified
peptides excluded from the µM conversion (18,134 rows, 175 of 920 qualifying pairs; first version 185 of 950); per-label
predictions absent from the QMAP release, so no third party can run Schuh et al.'s rank-fragility
protocol without retraining (one sentence, still to be written into §5 of the notes); EC_SA seed
variance; split-4 reproduction gap for `Antimicrobial-Peptides`; review copy of AMPBench-MT is not
proven identical to the official release.

## 6. Availability
Producers and artefacts under `src/validate/` and `outputs/tables/ref3_orgmap/`, stamped with
commit, dirty flag and the fixed-organism-map flag. Downloaded third-party files are listed with
SHA-256 in the notes and were read as text only; none executed. QMAP pipeline vendored at commit
76f251a.

## Open items before the rewrite
- Rewrite §0/§1 prose to this order (user to confirm the order).
- Pre-freeze: floor key, full regeneration through the driver, reference_configuration block,
  120-row human audit labels.
- BenchAudit interface scan: unstarted.
