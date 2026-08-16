# §A Probe — can each database express a `negative`, and what is the strict conflict rate?

**Date:** 2026-08-16
**Code:** `src/probe/negative_labels.py` · **Machine output:** `outputs/tables/probe_negative_labels.json`
**Data state:** DRAMP and dbAMP complete. **DBAASP detail pull 7,990 / 25,069 (32%)** — every DBAASP-derived number below is provisional and will be re-run at 100%.

---

## Headline

**The strict conflict rate is 10.4%, not near zero. The original framing survives; no pivot is required.**

1,317 strict conflicts (one database asserts `positive`, another asserts `negative`) among 12,640 sequences shared by ≥2 databases — an order of magnitude above the 1% threshold in spec §7.3 that would have triggered the pivot.

**But** the number has a structural weakness that a reviewer will find, described in "The catch" below. It should be confronted in the paper, not discovered by a referee.

---

## Q1 — Can each database assert "tested and found inactive"?

| Database | Can assert `negative`? | Mechanism | Count |
|---|---|---|---|
| **DRAMP** | Yes, weakly | Explicit `Non-antibacterial` / `Non-antimicrobial` terms in the `Activity` column; negation phrases in free-text `Hemolytic_activity` and `Cytotoxicity` | 6 antibacterial, 194 hemolytic, 219 cytotoxic |
| **dbAMP** | **No** | None. Labels come only from membership in per-activity FASTA files, which are positive-only lists. The bulk table (`dbAMP3_pepinfo.xlsx`) has 8 columns — ID, Name, Source, Tax, Uniprot, PDB, Targets, Seq — and no activity or outcome field. | 0 |
| **DBAASP** | Yes, strongly | Activity concentration recorded as `>X` ("tested to X, no inhibition"); also `concentration: NA` with a free-text note such as *"Not active at 64 µM"*; and for hemolysis, `activityMeasureForLysisValue` = `0% Hemolysis` | 9,827 of 64,258 activity rows (15%) |

**The §A worry was correct for dbAMP and wrong for the project as a whole.** dbAMP can only ever say `positive` or `unlabelled`. But DBAASP carries real negative assertions in volume, and that is enough to sustain the strict definition.

### Two traps found while writing the probe

Both of these produced wrong numbers on the first pass, and both would have silently inflated the headline:

1. **`targetActivities` mixes axes.** Bacteria, fungi, viruses, parasites and cancer cell lines all live in one list. Treating every row as antibacterial made an IC50 against a leukemia line read as "no antibacterial activity." Fixed by classifying the target species and restricting the antibacterial axis to MIC/MBC-family measures against bacterial targets.
2. **A hemolysis `concentration` is the dose *tested*, not a verdict.** The outcome sits in `activityMeasureForLysisValue` (`0% Hemolysis`, `50% Hemolysis` = an HC50). Reading a bare `conc = 50 µg/ml` as "this peptide is hemolytic" was wrong — it means only that somebody measured hemolysis at that dose.

Also, "no information found" ≠ "no activity". DRAMP's free-text columns contain both, and the probe checks the unlabelled pattern *first* so that *"No hemolysis information found in the reference"* can never be scored as a negative.

---

## Q2 — Strict conflict rate (exact sequence match, case-sensitive)

| Quantity | Value |
|---|---|
| Distinct sequences across all three databases | 38,449 |
| Sequences present in ≥2 databases | 12,640 |
| **Strict conflicts (positive vs negative)** | **1,317** |
| **Strict conflict rate among shared sequences** | **10.4%** |
| Complementary (positive vs unlabelled) | 439 |
| Concordant | 12,635 |

By activity:

| Activity | Conflicts |
|---|---|
| antibacterial | 492 |
| antifungal | 442 |
| hemolytic | 273 |
| antiviral | 90 |
| antiparasitic | 20 |

Pairwise sequence overlap: dbAMP∩DRAMP 8,857 · DBAASP∩dbAMP 6,462 · DBAASP∩DRAMP 2,839.

---

## The catch — read this before quoting 10.4%

Conflicts by database pair:

| Pair | Count |
|---|---|
| dbAMP `positive` vs DBAASP `negative` | 1,042 |
| DRAMP `positive` vs DBAASP `negative` | 440 |
| DBAASP `positive` vs DRAMP `negative` | 5 |
| dbAMP `positive` vs DRAMP `negative` | 4 |

**1,482 of 1,491 pairwise disagreements (99.4%) have DBAASP on the negative side.** This follows directly from Q1: DBAASP is the only source with negative assertions at scale, so it is the only source that can *generate* a strict conflict.

The honest reading is therefore narrower than "the field's databases contradict each other." It is:

> When a database records quantitative dose–response data, a substantial fraction of peptides that other databases list as active turn out to show no measured activity.

That is still a real and publishable finding — arguably a sharper one, because it identifies *where* the label noise comes from rather than just counting it. But the paper must not present 10.4% as a symmetric property of the field. Anticipated referee objection: *"this measures DBAASP's disagreement with everyone else, not a property of AMP databases in general."* It needs answering in the text, not in rebuttal.

---

## Spot-checked examples

Verified by hand against the raw records:

| Sequence | Name | DRAMP / dbAMP | DBAASP evidence |
|---|---|---|---|
| `FLPIVGKLLSGLSGLL` | Temporin-ALa | antibacterial | MIC50 `>61.46 µM` against **all 9** organisms tested |
| `HKTDSFVGLM` | Neurokinin A | antibacterial | MIC `>500 µg/ml` against 6 organisms |
| `GLLSGILGAGKHIICGLSGLC` | Nigrocin-OG4 | antibacterial | MIC `>100 µg/ml` vs *E. coli*, *S. aureus*, *B. subtilis* |
| `GFKEVLKADLGSLVKGIAAHVAN` | Alyteserin-1Ma | antifungal | MIC `>400 µM` vs *C. albicans* |
| `GLKDIFKAGLGSLVKGIAAHVAN` | Alyteserin-1a | hemolytic | HC50 `>100 µM`; 11% lysis at 100 µM |
| `GVVDILKGAAKDIAGHLASKVMNKL` | Fallaxin | hemolytic | HC50 `>200 µM`; `0% Hemolysis` at 50 µM |

One case worth noting: `FFPLALLCKVFKKC` (Japonicin-1CDYa) carries HC50 `>300 µM` with a note recording *"In Ref.2 HC50 = 180 ± 10 µM"* — an intra-database disagreement sitting inside a cross-database conflict.

---

## Counterfactual: what naive uppercasing would do (decision B2)

Case-folding sequence keys would merge 234 additional sequences into the shared set and change the conflict count by **−9**.

The direction is worth noting: uppercasing does not simply inflate the rate. It merges D-form and L-form records, and because `positive` wins over `negative` when records merge, it can *mask* genuine conflicts as well as create spurious ones. Either way the resulting number describes a set of molecules that does not exist. The case-sensitive key stands.

This counter is small at 32% of DBAASP and should be re-measured at completion — DBAASP is where the lowercase D-form encoding lives.

---

## Caveats

1. **DBAASP is 32% downloaded.** All DBAASP-derived numbers are provisional.
2. **Organism-specificity is not fully controlled.** dbAMP/DRAMP assert "is antifungal" in general; DBAASP asserts "showed no inhibition against the organisms tested here." The probe requires *every* DBAASP measurement on an axis to be negative before calling it negative, which mitigates but does not eliminate the mismatch. Quantifying it properly is Phase 2 work.
3. **dbAMP positives are not all experimental.** Its activity lists include computationally annotated entries. That is plausibly *why* it accounts for the largest share of conflicts, and it is a testable claim rather than an excuse.
4. **DRAMP free-text parsing is regex-based** and should be validated against a hand-labelled sample of ~100 records before any number goes in the paper.
5. **The 50%-hemolysis threshold is hard-coded in the probe.** It is a judgment call and must move to `config.yaml` before this leaves probe status.

---

## Recommendation

Proceed with the original framing — the strict definition holds up. Two additions:

- Report the database-pair asymmetry **as a finding**, prominently, rather than letting a referee surface it.
- Treat the threshold-derived analysis from §A not as a fallback but as a **complementary second axis**. The 11,699 dbAMP rows carrying an MIC embedded in the free-text `Targets` column, plus DBAASP's quantitative data, make it tractable — and it directly addresses the "this is just DBAASP" objection by deriving labels for every database under one common rule.
