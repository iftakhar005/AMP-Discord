# Task 3 — Typed conflicts (A / B / U), and a correction to the §0 framing

**Date:** 2026-08-27
**Code:** `src/conflict/typed_conflicts.py`, `src/conflict/organism.py`, `src/conflict/axes.py`
**Machine output:** `outputs/tables/typed_conflicts.json`
**Data state:** DBAASP detail pull at ~22,150 / 25,069 (88%). Provisional.

---

## 🔴 Flag first: §0's structural finding needs correcting

§3 of the instructions says to flag anything contradicting §0 immediately. Two of its claims are wrong as written, though the conclusion drawn from them survives.

### Claim 1 — "dbAMP cannot assert a negative at all"

**False.** dbAMP's bulk `Targets` column carries inline measurements:

```
Escherichia coli ATCC 25922 (MIC=>128µM)
Staphylococcus aureus (MIC=>64µg/ml)
```

Of 105,573 target entries, 93,625 (88.7%) carry a measurement and **18,996 (20.3% of measured entries) are `>X`** — explicit assertions of no inhibition. Probe A missed this because it only read FASTA membership, which *is* positive-only. The bulk table is a second, richer channel.

### Claim 2 — "99.4% of pairwise conflicts have DBAASP on the negative side"

That figure was an artefact of the same omission. With dbAMP's measurements parsed, dbAMP supplies negative evidence too.

### But the conclusion survives — for a better reason

dbAMP's measurements are **not independent**. On sequences shared with DBAASP:

| Measure | Value |
|---|---|
| Sequences with measurements in both | 11,767 |
| **Identical measurement sets** | 9,838 (83.6%) |
| Partial overlap | 1,886 (16.0%) |
| Nothing in common | 43 (0.4%) |
| dbAMP measurements appearing **verbatim** in DBAASP | 48,094 / 48,533 (**99.1%**) |
| dbAMP `>X` negatives appearing verbatim in DBAASP | 6,181 / 6,239 (**99.1%**) |

dbAMP mirrors DBAASP rather than curating independently. So the corrected framing is:

> AMP databases are not independent observers. One database holds quantitative dose–response measurements; the others largely re-publish them alongside curated activity labels that the measurements do not support. Where a measurement exists, a substantial fraction of peptides that curated catalogues list as active show no measured activity.

This is **stronger** than the original wording, because it identifies the mechanism — label propagation without evidence propagation — rather than resting on a database-count asymmetry. It also sets up the benchmark-audit extension in §2 directly.

---

## Results

Type A / Type B / Type U, counted as **distinct contradictions** (see "unit of analysis" below), against 15,953 sequences shared by ≥2 sources:

| Type | Definition | Contradictions | Distinct sequences | Rate of shared |
|---|---|---|---|---|
| **A** | same peptide, **same organism**, opposite results | 843 | 729 | **4.57%** |
| **B** | same peptide, **different organisms** | 596 | 576 | **3.61%** |
| **U** | organism unresolvable on at least one side | 2,080 | 1,897 | 11.89% |

No pooled rate is reported (`conflict_typing.report_pooled_rate: false`).

**Type A by activity:** antibacterial 599 · antifungal 183 · antiviral 51 · antiparasitic 10
**Type B by activity:** antibacterial 550 · antifungal 38 · antiviral 6 · antiparasitic 2
**Type U by activity:** antibacterial 722 · hemolytic 674 · antifungal 412 · antiviral 250

**Type A by source pair:** DRAMP(+) vs DBAASP(−) 642 · dbAMP(+) vs DBAASP(−) 132 · DRAMP(+) vs dbAMP(−) 46 · DBAASP(+) vs dbAMP(−) 23.

DBAASP remains the negative side of **91.8%** of Type A contradictions — down from the claimed 99.4%, and now for a defensible reason.

Type U is dominated by hemolytic (674), which is expected: hemolysis is measured on erythrocytes, so there is no microbial organism to match on. Those are undetermined by construction, not by data quality.

---

## Unit of analysis — why "distinct contradictions"

A contradiction is a **claim-versus-evidence pair**, not a database pair. Counting per source pair double-counts every mirrored datum:

```
DRAMP00336 (+) vs DBAASPR_4286 : MIC >80 µM vs S. aureus ATCC 12600
DRAMP00336 (+) vs dbAMP_04830  : Targets = S. aureus ATCC 12600 (MIC=>80µM)
```

One measurement, two routes, one contradiction. Deduplicating on
`(sequence, activity, organism, negative_measurement)` collapses 1,400 raw instances to 843.

---

## How the number moved, and why

Every drop came from removing an artefact, not from tuning:

| Stage | Type A rate | What changed |
|---|---|---|
| First run | 30.0% | naive — dbAMP `Targets` treated as positive regardless of its embedded value |
| + parse dbAMP measurements | 13.0% | `(MIC=>64)` is a negative, not a positive |
| + suppress shared data | 4.56% | the same measurement held by two databases is not two sources disagreeing |
| + dedupe by evidence | **4.57%** | one contradiction per claim–evidence pair, not per database route |

Three separate mechanisms were inflating Type A, all in the direction that made the finding look stronger. Each was found by spot-checking output against raw records.

---

## Also fixed: uninformative `>X` values

`MIC > 0.32 µM` was being read as "inactive". At that concentration it almost certainly means the assay never bracketed the MIC. `thresholds.negative_assertion_min_concentration` now requires ≥4 µM / ≥4 µg/ml for a `>X` row to count as negative.

The observed distribution shows this trims outliers rather than reshaping the result: median `>X` is **80 µM** and **128 µg/ml**, with only 3.5% below 10 µM and 0.5% below 1 µM.

---

## Caveats

1. **DBAASP is 88% downloaded.** All numbers provisional. The pull died once mid-run and was restarted; it is resumable and lost nothing.
2. **DRAMP has no measurements at all** — its assertions are curation statements, so shared-datum suppression cannot protect DRAMP-vs-X comparisons the way it protects dbAMP-vs-DBAASP. DRAMP(+) vs DBAASP(−) at 642 is therefore the least-protected cell in the Type A table and deserves the hand-validation in Task 5.
3. **Organism matching is species-level.** Strain differences (*S. aureus* ATCC 12600 vs USA 300) are treated as the same organism. Genuine strain-specific resistance would be misfiled as Type A. Retaining the full strain string means this can be revisited without re-parsing.
4. **`Gram-positive`-style group terms** resolve to rank `group` and therefore land in Type U rather than being guessed into A or B.
5. **The 4µM/4µg/ml floor is a judgment call.** A sensitivity sweep over the floor is not yet implemented.
