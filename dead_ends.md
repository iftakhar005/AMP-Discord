# dead_ends.md — AMP-Discord

What was tried, why it failed. Do not repeat these.

- **dbAMP web-card "Experimental Evidence" field as a provenance signal** (2026-10-31). It reads NO on all 224 toxicity entries, on all 20 entries with measured MICs (seed 20261031), and on 3 entries with experimental PDB structures. It does not discriminate, so it cannot establish whether a label is measured or predicted.
- **Sampled checks of the organism classifier.** The `MIC=>` bound, error-bar, genus-leak and `RBCs` bugs were each found by looking at individual records. Sampling missed them; the replacement is exhaustive enumeration of distinct target strings.
- **Counting erythrocyte rows through `target_axis()`** (2026-10-31). It reported 0 erythrocyte values in dbAMP Targets because the classifier itself misfiles `RBCs Source of ...`. Classifier output cannot be used to audit the classifier.
- **Heredoc patches containing `\n` or `\b` inside Python string literals.** The shell or the patch script turned them into real newlines or backspace characters three times (intra_record.py, headline_split.py). Write patch scripts with the Write tool and verify the edited line.
- **One-axis precision sheets selected by an explicit axis term** (2026-10-30). The selection rule equalled the labelling instruction, so agreement was fixed by construction. Halted.
- **Reading the DRAMP 5.0 full text** (2026-11-03). It is not open access, and the OUP page is behind a Cloudflare bot check, which is not to be bypassed. Claims from the full text are recorded as the study lead's reading; only the abstract (Europe PMC) and our own re-pulled counts are verified.
- **"Propagation failure" between databases** (withdrawn 2026-11-03). Not measurable: DBAASP was only pulled live, so its 2024 state is unknown. Replaced by the evidence-dating partition (`evidence_dating.py`). Do not report conflicts that disappear on a re-pull as propagation failures.
- **Looking for structured organism-level activity in DRAMP's bulk files** (2026-11-03). Neither `general_amps.xlsx` (both snapshots) nor the per-activity files (`Antibacterial_amps.xlsx`) carries it. The 2026-02-28 "structured table" change is to the web record only, and it renders the same organism | measurement content.
- **DRAMP organism reference file** (2026-11-03). Not linked from the Downloads, Help, Readme or Update pages. Unresolved; needs the paper's full text or contact with the authors.
- **Cellosaurus lookups with an OR query** (`id:X OR sy:X`). It ranks variant lines above the base line ("MCF-7/Vector"); the base line falls off the page. Query `id:` first, then `sy:` with a 200-row page, then the hyphenated identifier ("K-562").
