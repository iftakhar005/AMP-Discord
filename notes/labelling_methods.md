# Labelling and parser validation — methods record

**Reference configuration:** `amp-discord-ref-2` (tag `config/ref-2`), supersedes `ref-1`.
**Ground truth status:** model consensus of three runs, audited by a human on 30 records (§6).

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
| hemolytic | 151/156 | 10/10 | **161/166** |
| cytotoxic | 162/163 | — (3 adjudicated, excluded) | **162/163** |

Antibacterial positive precision 1.000 (57/57 definition-matched). The headline correction is a no-op *if* the consensus holds. For hemolytic and cytotoxic the audit bounds that (§6). For antibacterial it does not.

**Six genuine parser errors**, each a small rule gap, **deliberately not fixed in ref-2**:

| Record | Gap |
|---|---|
| DRAMP29134 | `(LC50=110 µM)` — hemolysis strips all parentheticals, deleting the value |
| DRAMP30627 | `No cytotixic` — misspelling not covered by the negation pattern |
| DRAMP32029 | `very low hemolytic activity` — no low/weak/negligible pattern |
| DRAMP33019 | `14% Hemolysis=375 µM; IC50=14 µM` — hemolysis checks percentages before a numeric 50-endpoint; cytotoxicity does the reverse |
| DRAMP33727, DRAMP33723 | `Not active up to 500 µg/ml` — present in the cytotoxic negation list, absent from hemolysis |

Fixing them and rescoring the same 166 records would measure a parser tuned on its own test set, and would change the parser under the labels. None affects the headline. They belong in a `ref-3` validated on held-out records. The human audit independently confirms two of them (§6).

---

## 5. Human audit design

30 records drawn from the 163 rows unanimous on all three axes, seed 20261030, stratified by minimum quotas on each minority class (antibacterial negative/unlabelled, hemolytic and cytotoxic positive/negative), remainder random. 14 quota draws, 16 random. Consensus labels and parser verdicts are withheld from the sheet; the pinned definitions are shown. Plus one enumeration row, DRAMP21596 (§3), outside the random audit.

---

## 6. Human audit results (`logs/dramp_audit_human.csv`)

Scored **per axis, never pooled.** The three axes are labelled on the same records by the same person, so they are correlated within record. 30/30 + 30/30 is not 60 independent trials.

| Axis | Human = consensus | 95% Wilson | Status |
|---|---|---|---|
| hemolytic | 30/30 | **[0.886, 1.000]** | validity figure |
| cytotoxic | 30/30 | **[0.886, 1.000]** | validity figure |
| antibacterial | 18/30 | — | **not a validity figure; unbounded by this audit** |

**Hemolytic and cytotoxic.** There is no shared blind spot (consensus = parser ≠ human) on either axis. The human also sides with the consensus against the parser on two of the six deferred parser errors: DRAMP33019 (hemolytic: consensus and human positive, parser negative) and DRAMP33723 (hemolytic: consensus and human negative, parser unlabelled). So those two are confirmed as parser errors by someone outside the model set.

**Antibacterial — 12 misses, two kinds.**

*Ten are definitional.* All ten are bare-`Antimicrobial` records where the auditor applied the strict reading (unlabelled) and the consensus applied the configured broad reading (positive). These are filed with the existing broad/strict split. They are neither parser error nor consensus error: the auditor drew the line elsewhere on a rule the paper already reports both ways.

> The audit holds 12 bare-term records. The auditor labelled 10 strict and 2 broad: DRAMP30441 and DRAMP30631, both `Antimicrobial, Antiviral`, both labelled positive. But both carry the note *"only antiviral specified, no bacterial claim"*, which argues the strict reading. The label and the note disagree. If the note reflects intent, the auditor is strict on 12/12. Nothing reported depends on which, because the axis is unbounded either way. Left as returned; flagged for the auditor.

*Two are genuine, plus the enumeration row: one rule, three instances.* DRAMP21614, DRAMP29003 (audit) and DRAMP21596 (enumeration) all have `activity_raw = Non-antimicrobial` and bounded MICs against named bacteria (>100 µM, >100 µg/mL, >200 µM, all above the 4 µM negative floor). The auditor marked all three unlabelled; consensus and parser say negative. All three go the same way: the auditor's reading counts fewer negatives. If it were adopted, 3 of DRAMP primary's 6 antibacterial negatives would become unlabelled. The one `Non-antibacterial` record in the audit (DRAMP20840) the auditor did label negative.

This rule is **unresolved and recorded, not ruled**. For the record, the parser's negative has two independent supports:
- Denying the broader class entails denying the narrower one. "Not antimicrobial" implies "not antibacterial", whereas "antimicrobial" does not imply "antibacterial". This is why the configured strict reading being asymmetric is defensible: it unlabels bare `Antimicrobial` but keeps `Non-antimicrobial` negative. (The asymmetry comes from negation being checked before the bare-term switch. It was not documented as a ruling until now.)
- The records carry measured inactivity against bacteria, above the concentration floor.

The auditor's labels read like the strict reading applied symmetrically, i.e. the parent term treated as uninformative in both directions.

**Consequence for the headline.** No Type A or Type B contradiction rests on a DRAMP antibacterial negative, so this disagreement cannot move 861 or 596. Each of DRAMP's six antibacterial negatives produces exactly one Type U contradiction against dbAMP, six in all (`activity_term_misspellings.json`, `conflicts_resting_on_dramp_negative`). Three of them are the disputed records. Adopting the auditor's reading would remove at most 3 of 1,654 Type U contradictions. Separately, two of the six (DRAMP21612, DRAMP21614) are artefacts of the dbAMP parsing gap in §7b.

**The antibacterial axis is unbounded by this audit.** The parser-vs-consensus antibacterial figures in §4 have no human bound, and that is stated in the limitations.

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

Conflict table (primary), as spelled → corrected:

| | broad | strict |
|---|---|---|
| Type A | 861 → **863** | 856 → 858 |
| Type B | 596 → 596 | 310 → 310 |
| Type U | 1,654 → 1,654 | 1,433 → 1,433 |

Both added Type A contradictions are antifungal, DRAMP(+) vs DBAASP(−). No antibacterial cell moves.

**Reading.** The count of affected records is non-trivial for the antifungal axis (36 primary records lose their only antifungal term) and for the strict-reading classification. It is trivial for the antibacterial headline. It is a separate extraction-recall issue, recorded as such and queued for ref-3. It is not pooled with the definitional finding.

### 7b. dbAMP bounds written without `=` (found during this check)

Checking which conflicts rest on DRAMP's antibacterial negatives turned up a parser gap on the dbAMP side. The Targets pattern expects `(MIC=>64ug/ml)`. A bound written `(MIC > 100 μM)` has no `=`, does not match, and falls through to a **positive listing**. Measured inactivity is counted as activity. `src/validate/dbamp_bound_parsing.py` measures it with the parser unchanged:

- 211 of 140,486 dbAMP assertions are affected: 167 antibacterial, 32 antiviral, 12 antifungal.
- Read as bounds: **Type A 861 → 867** (+6: four antibacterial and two antifungal, all DRAMP(+) vs dbAMP(−)); Type B 596 → 597; Type U 1,654 → 1,680.

So the reference headline undercounts Type A by 6 (0.7%) because of this gap. It is not fixed in ref-2, because the configuration is frozen. It is the first item for ref-3.

---

## 8. Limitations (labelling and validation)

- **The antibacterial axis has no human validity bound.** The auditor applied the strict bare-term reading on the bare-term records, so antibacterial agreement (18/30) mixes a definitional difference with reading accuracy and is not reported as a figure. Parser antibacterial precision (1.000 vs consensus) therefore rests on model consensus alone. The headline correction, which uses that precision, remains a sensitivity curve rather than a measured correction. The audit contained 8 explicit-term antibacterial positives and the auditor agreed on all 8. That is too few to bound anything and is not reported as a figure.
- **`Non-antimicrobial` with bounded MICs is an open rule** (§6). It affects 3 of DRAMP primary's 6 antibacterial negatives and no reported contradiction.
- **The hemolytic and cytotoxic bounds are 0.886, from n = 30.** That rules out a large shared blind spot, not a small one. The draw over-represents minority classes, so it is weighted toward where a blind spot would do most damage.
- **κ measures consistency of applying our definitions, not their correctness** (§1). No result here validates the thresholds.
- **One auditor.** There is no inter-human agreement figure.
- **Misspelled activity terms** are a residual extraction-recall gap (§7). It is +2 Type A when corrected, both antifungal. The census only covers near-spellings of terms the parser already knows.
- **dbAMP bounds written without `=` are read as positive** (§7b): 211 assertions. The ref-2 headline of 861 Type A undercounts by 6 (867 with bounds read). This is a parser error in the conflict path, not a labelling issue, and is fixed only in ref-3.
- **The fungus-as-bacterium organism misfiling** (2.94% of rows) is unfixed. The genus table is deferred until after scoring.

---

## 9. Errata queued for ref-3

- `config.yaml` comments (ref-1, ref-2) under `bare_antimicrobial_is_antibacterial` and the hemolysis edge cases: "two independent labellers … (kappa 0.47)" → the unpinned labellers agreed with each other (κ 1.00); 0.47 was labeller vs the parser's rule.
- The six parser rule gaps in §4, validated on held-out records.
- **First:** dbAMP Targets bounds without `=` (§7b), with Greek μ normalised so the negative floor sees the unit.
- Misspelled activity terms (§7), if ruled worth fixing; validated the same way.
- Related, not yet measured: a dbAMP Targets segment such as `Gram-positive bacteria: A (MIC…), B (MIC…)` is parsed as one assertion carrying only its first measurement.
