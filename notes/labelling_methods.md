# Labelling and parser validation — methods record

**Reference configuration:** `amp-discord-ref-2` (tag `config/ref-2`), supersedes `ref-1`.
**Ground truth status:** model consensus of three runs. Human audit drawn, not yet labelled.

---

## 1. The antibacterial disagreement was definitional, not perceptual

| Condition | Labellers | Records | Antibacterial agreement | κ |
|---|---|---|---|---|
| Rule **unstated** | Gemini vs agent | 101 | 70/101 (69.3%) | **0.47** |
| Rule **pinned and stated** in the prompt | Argon ×2, Kimi 3.1 Pro | 166 | 166/166 (100%), all pairs | **1.00** |

Hemolysis, where the definition was unambiguous from the start, was already at κ 0.97 in the unpinned condition and reached κ 1.00 pinned.

All 31 unpinned disagreements were a single rule — whether DRAMP's bare parent term `Antimicrobial` asserts antibacterial activity. On exactly that class of records, agreement went from **0 of 31** unpinned to **77 of 77** parser–consensus agreement pinned. A perceptual problem (labellers misreading text) would not disappear when a definition is written down; a definitional one does. It disappeared.

**Caveat a reviewer can raise:** the labeller sets differ between the two conditions. The clean like-for-like test is to re-run Gemini with the pinned prompt on the original 101. It is cheap and would close the objection.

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

**Correction.** It was previously stated that all 6 antibacterial negatives in DRAMP are in the sample, i.e. complete enumeration of that class. **That was wrong: the sample holds 5 of 6.** The missing record is DRAMP21596, displaced by its twin. It is appended to the audit sheet as a separate enumeration row.

The stratum the headline correction uses, `antibacterial_positive`, contains no misassigned records.

---

## 4. Parser vs model consensus (per-record verdicts, ref-2)

| Axis | Definition-matched | Rule-divergent class | Overall |
|---|---|---|---|
| antibacterial | 89/89 | 77/77 | **166/166** |
| hemolytic | 151/156 | 10/10 | **161/166** |
| cytotoxic | 162/163 | — (3 adjudicated, excluded) | **162/163** |

Antibacterial positive precision 1.000 (57/57 definition-matched). The headline correction is therefore a no-op *if* the consensus holds — which is what the audit bounds.

**Six genuine parser errors**, each a small rule gap, **deliberately not fixed in ref-2**:

| Record | Gap |
|---|---|
| DRAMP29134 | `(LC50=110 µM)` — hemolysis strips all parentheticals, deleting the value |
| DRAMP30627 | `No cytotixic` — misspelling not covered by the negation pattern |
| DRAMP32029 | `very low hemolytic activity` — no low/weak/negligible pattern |
| DRAMP33019 | `14% Hemolysis=375 µM; IC50=14 µM` — hemolysis checks percentages before a numeric 50-endpoint; cytotoxicity does the reverse |
| DRAMP33727, DRAMP33723 | `Not active up to 500 µg/ml` — present in the cytotoxic negation list, absent from hemolysis |

Fixing them and rescoring the same 166 records would measure a parser tuned on its own test set, and would change the parser under the labels. None affects the headline. They belong in a `ref-3` validated on held-out records.

---

## 5. Human audit design

30 records drawn from the 163 rows unanimous on all three axes, seed 20261030, stratified by minimum quotas on each minority class (antibacterial negative/unlabelled, hemolytic and cytotoxic positive/negative), remainder random. 14 quota draws, 16 random. Consensus labels and parser verdicts are withheld from the sheet; the pinned definitions are shown, so disagreement can only mean a shared misreading.

**What n=30 can show:** 30/30 gives a 95% Wilson lower bound of 0.886 on consensus accuracy; 29/30 gives 0.833. It rules out a large shared blind spot, not a small one. The cell that matters is *consensus = parser ≠ human*, which no model-only comparison can detect.
