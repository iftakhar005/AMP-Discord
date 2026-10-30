# Labelling and parser validation — methods record

**Reference configuration:** `amp-discord-ref-2` (tag `config/ref-2`), supersedes `ref-1`.
**Ground truth status:** model consensus of three runs, audited by a human on 30 records (§6). One-axis antibacterial sheet (§10) and flip-validation sheet (§7c) out for labelling.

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

Antibacterial positive precision 1.000 (57/57 definition-matched). The headline correction is a no-op *if* the consensus holds. For hemolytic and cytotoxic the audit bounds that (§6). For antibacterial it does not; the one-axis sheet in §10 is designed to.

**Five genuine parser errors**, each a small rule gap, **deliberately not fixed in ref-2**:

| Record | Gap |
|---|---|
| DRAMP29134 | `(LC50=110 µM)` — hemolysis strips all parentheticals, deleting the value |
| DRAMP30627 | `No cytotixic` — misspelling not covered by the negation pattern |
| DRAMP32029 | `very low hemolytic activity` — no low/weak/negligible pattern |
| DRAMP33727, DRAMP33723 | `Not active up to 500 µg/ml` — present in the cytotoxic negation list, absent from hemolysis |

Fixing them and rescoring the same 166 records would measure a parser tuned on its own test set, and would change the parser under the labels. They belong in `ref-3`, validated on held-out records.

**DRAMP33019 is withdrawn from this list** and is on the adjudication track (`logs/adjudication_pending.json`), excluded from parser-error scoring until settled:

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

**Status: HELD.** The fixes were written and spot-checked by their author. That is the circularity ruled out everywhere else in this project, and these fixes move the headline rather than describe it. They are being validated as follows:
- **Sample:** a random sample of flipped inputs, stratified by fix × source × direction, up to 15 per cell (111 items, seed 20261031, `logs/flip_validation_sheet.csv`).
- **Labelled by:** the model runs, against the pinned bound rules stated on the sheet, with no verdicts shown.
- **Rule:** a cell where every item is unanimous and agrees with the fixed verdict is admitted. A cell with any disagreement or model split is **not discarded**: its disputed items go to human adjudication (`logs/flip_adjudication_sheet.csv`). The cell is then admitted if every final label (the human's where adjudicated, the models' otherwise) equals the fixed verdict, and rejected otherwise. Discarding a demonstrably correct fix on one model error would leave a known-wrong parse in the headline. A rejected fix that is revised needs a fresh draw.
- **Why direction is stratified:** errors in opposite directions cancel in aggregate and still corrupt Type A.

No composed figure is quoted until then.

**Headline reporting, once validated.** The paper reports:
- the corrected count from ref-3;
- ref-2's 861 as superseded, with the delta stated;
- the span of the count across defensible parsing configurations (spelling, bound and error-bar fixes on or off; bare-term reading broad or strict).

861 was never precise to ±6. The sensitivity of the count to extraction choices is itself a finding: it is the paper's argument applied to our own pipeline.

---

## 8. Limitations (labelling and validation)

- **The antibacterial axis has no human validity bound yet.** The auditor applied the strict bare-term reading on all 12 bare-term records, so antibacterial agreement (18/30) is not a validity figure. Parser antibacterial precision (1.000 vs consensus) rests on model consensus until the §10 sheet is returned. The headline correction remains a sensitivity curve until then.
- **Antiparasitic DRAMP(+) cells are uncorrected.** The headline correction applies each axis's precision only to that axis's cells (§10). The 9 antiparasitic contradictions have no instrument and are reported as-is. An axis whose sheet has not come back is left uncorrected; it is never filled in from another axis.
- **The hemolytic and cytotoxic bounds are 0.886, from n = 30.** That rules out a large shared blind spot, not a small one. The hemolytic figure is contingent on DRAMP33019 (§6).
- **κ measures consistency of applying our definitions, not their correctness** (§1). No result here validates the thresholds.
- **One auditor.** There is no inter-human agreement figure.
- **ref-2 token handling is wrong in identifiable places** (§7, §7b, §7c). The ref-2 headline of 861 is therefore not the reported figure. The corrected figure waits on the flip validation.
- **dbAMP Targets granularity.** A segment such as `Gram-positive bacteria: A (MIC…), B (MIC…)` is parsed as one assertion carrying only its first measurement. Not yet measured.
- **The fungus-as-bacterium organism misfiling** (2.94% of rows) is unfixed. The genus table is deferred until after scoring.

---

## 9. Errata and work queued for ref-3

ref-3 must land before submission.
- `config.yaml` comments (ref-1, ref-2): "two independent labellers … (kappa 0.47)" → the unpinned labellers agreed with each other (κ 1.00); 0.47 was labeller vs the parser's rule.
- The bound- and error-bar fixes in `src/conflict/bounds.py`, admitted cell by cell per the flip validation.
- Misspelled activity terms (§7), moved into config.
- The `Non-antimicrobial` ruling pinned in config with its justification.
- The five DRAMP rule gaps (§4), validated on held-out records.
- DRAMP33019 settled against the full text.

---

## 10. One-axis precision sheets (`src/validate/axis_sheet.py`)

The headline correction scales the DRAMP(+) Type A cells by the parser's precision **on the same axis**. An earlier version applied antibacterial precision to all 702 DRAMP(+) cells, including 127 antifungal contradictions. That extrapolated the strongest extraction axis onto the weakest one: the spelling audit (§7) found 36 primary records losing their only antifungal term. Antifungal is now measured on its own, and the 9 antiparasitic contradictions are reported uncorrected.

| Axis | Type A DRAMP(+) cells | Frame | n | Seed |
|---|---|---|---|---|
| antibacterial | 566 | 546 | 80 | 20261101 |
| antifungal | 127 (123 vs DBAASP + 4 vs dbAMP) | 121 | 60 | 20261103 |
| antiparasitic | 9 | — | — | uncorrected |

The antifungal frame is 123 parser-antifungal-positive records on sequences carrying a Type A DRAMP(+) antifungal contradiction, minus 2 already labelled. Every one of the 127 contradictions sits on a sequence in that frame. With half the frame sampled, the Wilson interval reported is conservative; a finite-population correction would tighten it.

### 10a. Antibacterial

**Reconciliation: 566 vs 654.** These count different cells of the ref-2 Type A table (861):

| Type A, DRAMP positive | Count |
|---|---|
| DRAMP(+) vs DBAASP(−), antibacterial | 522 |
| DRAMP(+) vs DBAASP(−), antifungal | 123 |
| DRAMP(+) vs DBAASP(−), antiparasitic | 9 |
| **DRAMP(+) vs DBAASP(−), all activities — the 654** | **654** |
| DRAMP(+) vs dbAMP(−), antibacterial | 44 |
| DRAMP(+) vs dbAMP(−), antifungal | 4 |
| **DRAMP(+), antibacterial, either negative source — the 566** | **522 + 44 = 566** |

So 566 = 654 − 132 non-antibacterial + 44 against dbAMP. Of the 566, 561 sit on sequences with at least one explicit-term DRAMP record. The other 5 rest only on bare-term records and are outside this frame by construction.

**Frame.** DRAMP primary records whose Activity carries an explicit antibacterial term, not negated:
- 4,286 records carry such a term: `Antibacterial` 4,269, `Anti-Gram+` 2,759, `Anti-Gram−` 2,621, `Antibiotic` 8, `Antilisterial` 2. DRAMP has no `Gram-positive` / `Gram-negative` activity term.
- 557 of those sit on a sequence carrying ≥ 1 Type A DRAMP(+) antibacterial contradiction under ref-2.
- **546** remain after excluding the 166 already-labelled records.

Each record supports at most two contradictions, so sampling by record is effectively sampling by contradiction.

**Sample.** n = 80, simple random without replacement, seed 20261101, recorded with the frame definition and the sample ids in `logs/antibacterial_sheet_manifest.json`. One axis, no definitional judgment, parser verdict withheld. A corpus-wide stratum over all explicit-term records is available as a separate draw (`--corpus`, seed 20261102), reported separately and never pooled.
