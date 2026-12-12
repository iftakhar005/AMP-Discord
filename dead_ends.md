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
- **Running several figure producers in one Python process** (2026-11-03). `bare_antimicrobial_sensitivity.main()` leaves the bare-term rule switched off, so every later producer silently ran on the strict reading; the bare-term intra-record figure vanished. Run each producer in a fresh process (`recompute_orgmap.run_one`).
- **Treating any "X: Y" prefix as a section header in the organism map** (2026-11-03). It split serotypes (`Escherichia coli O157:H7` → `H7`, which Cellosaurus resolves to a human cell line) and genotypes (`ΔmutS::kan`). A prefix is a header only if it matches the header vocabulary.
- **Header-first kingdom in the candidate map** (2026-11-03). DRAMP files `C. albicans`, `HeLa cells` and `HEK293 cells` under "Gram-positive bacteria:". Taxonomy decides when the organism resolves; the header is only a fallback.
- **Installing ete4 on this machine** (2026-11-03). There is no Windows wheel, and the source build fails (Cython CompileError in `ete4/core/operations.pyx`). ete3's `NCBITaxa` is used instead: the same NCBI-taxdump name resolution QMAP relies on.
- **Comparing ete lineages without dropping the leading `root` node** (2026-11-09). `axis_of_lineage` expects the lineage to begin at the superkingdom; with `root` first, every comparison was off. Strip it.
- **Running ete3's first `NCBITaxa()` from the repo root** (2026-11-03). It writes `taxdump.tar.gz` into the working directory, which dirtied every stamp until the file was moved to `data/raw/ncbi/`.
- **Treating ete agreement as a bound on map error** (2026-11-09). ete resolves clean Latin names only. Strings carrying an assay prefix go to `ete_unresolved`, which is where the `cell`-rule leak sat (`MIC for Escherichia coli …` → mammalian). Check each map rule against the strings it fires on, as well as against the reference.
- **Reading "negative with no numeric bound" as free of a tested ceiling** (2026-11-09). 78 of the 79 such Type A cells are DBAASP notes like "Not active up to 100 µM": bounds in prose. Check the note before calling a negative non-bound.
- **Comparing all-negative shares across classes without stratifying by measurement count** (2026-11-09). A conflicted pair with one measurement is all-negative by construction. Crude RR 5.30 falls to 1.11 by depth.
- **Taking a fold gap from one definition only** (2026-11-09). Largest bound over smallest value grows with the number of rows. Report the closest contradicting pair beside it.
- **Identifying "same article" by DBAASP's per-record reference index** (2026-11-16). The index is local to a record ("1" is each record's first article), so pairs from different records collide. Key on the PMID, else the title. 3,177 by index became 3,063 by article.
- **Patching a module function with a wrapper when producers `importlib.reload` that module** (2026-11-16). The reload restored the original, and two producers silently ran without the note rows. Put the switch inside the function, read from the environment.
- **Withdrawn lead claims (2026-11-17), never reintroduce:** the 93.5% within-article rate (reference-index keying); "species-level aggregation destroys strain-dependent activity" as the lead (strain explains at most 38.6%); the 91-fold depth ratio (rounded percentages; measured 27.9-fold); stratified RR 1.11 outside the old-filter configuration; "one cell has no ceiling" outside the 659 configuration. Rule: any §0 figure states population, denominator and join key before it is argued from.
- **Backgrounding a whole `&&` chain with a trailing `&` in the Bash tool** (2026-11-17). It ran the commit and the regeneration unseen and untracked. Use `run_in_background` for the long part only.

- **ete3 `NCBITaxa()` with its default `update=True`** (2026-11-17). It decided the 3 Nov database was stale, downloaded a fresh taxdump and its `*.tab` parse files into the repo root (dirtying four stamps), then failed on a Unix `rm`. Use `NCBITaxa(update=False)` so the pinned database is used.
- **Trusting a config lookup that falls back to a default** (2026-11-17). `axes._NEG_FLOOR` read `thresholds.negative_assertion_min_concentration`, but the key sat under `dramp_activity_terms`. `.get(...) or {}` silently gave an empty table, and the documented floor never ran. Any config read that has a fallback must assert the key exists; any check against it ("meets the floor") must be shown to be able to fail.
- **Reporting a kind split inside the class it was meant to separate** (2026-10-31 to 2026-11-17). Kinds (b) and (c) were reported as sub-rows of Type A, so every headline counted them. When a definition excludes a kind, the excluded kind is a separately named class with its own count, never a row under the headline.

## Patch script end-anchors that search for "the next list item" (2026-11-22)

A notes patch replaced from the start of a bullet to the next `
- ` it could
find. The next list item was 200 lines away, so the replacement silently removed
the DBAASP V4 verification table, its verdict, the §28 pointer and the
withdrawn-list header. Caught by reading `git diff` deletions, restored with
`git checkout`, re-applied with the old block quoted verbatim as the anchor.
**Rule:** a patch replaces an exact known string, never a span bounded by a
pattern search, and every patch is followed by a look at the deleted lines.

## b2_checker() is configuration-sensitive, so it must be built once, first (2026-11-23)

`floor_sensitivity.py` recounted Type A at several floor values and got 405 / 399
where `type_a_partition.py` reports 399 / 393 — the same 6-cell difference,
offset by 6. Cause: `type_a_partition.main` builds `b2_checker()` once, before
any `configure()` call, and reuses it across all seven configurations;
`floor_sensitivity.type_a` rebuilt it inside the loop, after configuring C6.
`b2_checker` parses DRAMP activity states, so it reads the env switches
`configure()` sets, and under C6 it removes a different set of (b2) cells.

Two separate bugs produced two wrong answers in a row here, which is the lesson:
the first version also keyed cells on `(sequence, activity, organism)` instead of
the 4-tuple `distinct_type_a` uses, giving 385 / 379. Neither wrong answer looked
wrong — both preserved the 6-cell difference.

**Rule:** a producer that recounts an existing figure under varied settings
asserts the published value at the published setting before reporting anything
else. The assertion `counts[0.0] == 399 and counts[4.0] == 393` is what caught
both.

## Two files with the same name, one patched process (2026-11-23)

`type_a_partition.py` writes `outputs/tables/type_a_partition.json`; the figures
the methods quote live in `outputs/tables/ref3_orgmap/type_a_partition.json`,
written by `recompute_orgmap.py`, which first installs the fixed organism map by
rebinding `target_axis` in four places. The producer does not install the map
itself. So running it directly produces a stock-map run that silently disagrees
with the published figures by about 6 cells per configuration, under the same
file name in a sibling directory.

**Rule:** a producer that depends on the fixed map installs it itself and asserts
a known published value, or states in its docstring that it is a stock-map
diagnostic. "The driver patches the process" is not a property a module can rely
on when it is also runnable on its own.

## The comparison harness leaked state between producers (2026-11-24)

`floor_universal_delta.py` ran eleven producers in one process and then failed to
reproduce four released figures. Four wrong explanations were available and the
data refuted each before it was written down:

- *The artefacts are stale.* False: since the generating commit the producers
  changed only by three-line guard additions and `config.yaml` only in comments;
  run the way the driver runs them, all four artefacts reproduce with 0 differing
  leaves.
- *Note rows.* False: `AMP_NOTE_ROWS=off` gives 328, on gives 387, released 389.
- *`importlib.reload(typed_conflicts)` discards the map patch.* False, and stated
  before testing: after the reload `tc.target_axis` is still the fixed map's,
  because `typed_conflicts` re-imports `axes.target_axis`, which `patch()` had
  already rebound. The bisect had correctly implicated
  `bare_antimicrobial_sensitivity`; the stated reason for it was wrong.
- *One cause for four figures.* False: two figures moved by 2 and share a cause,
  one is structural and shares it, and the fourth (+238, the opposite sign) is an
  unrelated import-order effect.

The two real causes: `bare_antimicrobial_sensitivity.main()` runs the rule on and
off and exits with it off; and `silent_resolution` binds `target_axis` by name,
so importing it before `patch()` freezes the stock classifier into it.

**Rule:** a harness runs each producer in a fresh subprocess, as the driver does,
and its anchor (the floor-off column reproducing the release) is checked before
anything else is believed. **Rule:** a hypothesis about mechanism is tested
before it goes into a docstring or a note; the docstring written for the flag
fix first said it explained the 238, and it does not. **Rule:** a guard must test
the property it names, not a proxy: `fixed_organism_map_installed()` checked only
`axes.target_axis` and would have stamped `true` on a producer holding a stale
binding.

A recurring tooling failure, third time recorded: patch scripts written through a
shell heredoc corrupt backslash escapes (`\n` becomes a real newline). It
happened twice more this session despite the rule above, once in a script that
wrote the file before parsing it. Write the file with the Write tool, and parse
before writing.

## A ratio across populations, and a number read off a table by eye (2026-12-12)

**The ratio.** A requested scope figure, "1.7% of the 35,361-label test set", was
607 / 35,361: 607 is the number of *E. coli* bound-only label-split pairs, 35,361
is the number of distinct test labels across all species. Two things differ, the
population and the counting unit (the five splits overlap, so the 5,438 scored
*E. coli* pairs are 3,288 distinct labels, and the 607 pairs a smaller number
again). The matched figures are 11.2% of scored *E. coli* pairs, and 11.2% of all
test labels for the all-species µg/ml-native count (3,968 / 35,361) — a
coincidence of equal values from different populations, not a relation. This is
the standing rule (population, denominator and join key beside every figure)
catching a number that arrived from outside the repository.

**The number read off by eye.** The note first said our molecular weight differs
from QMAP's "by up to 1.7% (row 7)", read off a table. The script asserted a range
on it and failed: the maximum over the 20 rows is 2.8% (row 17, six residues).
**Rule:** a figure in prose is computed from the artefact in the same script that
writes the prose, with the row named by the code and not by a glance.

**A framing that overreached, in both directions.** "The mechanism does not explain
the bulk" and "the mechanism's reach is a few percent" were each too strong. The
bound-only test labels split 52.6% µM-native / 47.2% µg/ml-native; the identity
holds for the latter, and its effect on a score was measured on 442 pairs. State
the three things separately: what holds in principle, what was measured, and where.

