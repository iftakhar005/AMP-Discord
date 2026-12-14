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

## A benchmark's rule inferred from its code, then asserted of its table (2026-12-12)

**The claim.** "GRAMPA drops `>X` values" was read from a notebook (`float()` fails on
`>X`, so the row is discarded) and written into §0, §30 and the lead's QMAP-versus-GRAMPA
divergence as a measured contrast. It was never tested against the table, and the table
was believed absent: §0 said `grampa.csv` "is not in its repository". It is, as a regular
7.8 MB blob, in the repository's own tree.

**What refuted it, in the order it could have been caught.** (1) The scraper
(`data/DBAASP.ipynb`, cell 3) reads the Activity cell with
`re.search('[0-9]+\.?[0-9]*', ...)`, the first number, so `>128` is stored as `128` and
the loader's `float()` never meets a `>`. (2) The raw `DBAASP.data` has 43,034 plain
numbers among 43,036 values and none with `>` or `<`. (3) The released table:
4,643 of 4,653 pure-bound pairs carry the bound (99.8%; null 5.4%). Step 3 is one join and one
permutation null, about twenty lines, and it was always available.

**It propagated.** AMPBench-MT's "exact-only drops the bounds as GRAMPA does", PathoMIC's
"dropped: as GRAMPA", Yan *et al.*'s "either GRAMPA's outcome or QMAP's", the
"divergence" finding itself, and a sentence of mine in the harness section ("the 16,053
quoted in §0 for GRAMPA's drop"). Each was a deduction from the first claim and none was
a measurement.

**Why it was easy to believe.** The notebook's parse does call `float()`. What it parses is
not what DBAASP shows: the relation had already been discarded upstream, in a step the
notebook does not contain.

**A smaller instance of the same habit.** "Not in its repository" was asserted from QMAP's
vendored copy of the repository, which omits the file, and not from the repository's own
tree. Look at the tree (`gh api repos/<o>/<r>/git/trees/HEAD?recursive=1`) before saying a
file is absent, and check whether a large file is a real blob or an LFS pointer.

**Rule.** A rule read from code or from a paper is a hypothesis about the released table.
Test it on the table before attributing it. Where the table cannot be obtained, write "not
tested", never the rule. Where a benchmark releases only a loader or a runner, the table's
construction is outside what was read.

**Status of the other rules, so the check is not repeated blindly.** QMAP: replayed exactly
with its own code. AMPBench-MT: its direct DBAASP path holds, the paths through ingested
collections do not (§1d). BATTLE-AMP: the repository read is a benchmark *runner*; the §30 row
applies a configured threshold to our snapshot and makes no claim about its table. PathoMIC:
undeterminable from the release. Yan *et al.*: not tested.



## A selected set read as a population, and a denominator that dropped rows silently (2026-12-13)
`bound_error_distribution` paired a bound with an exact value from another study and read the
ratio as "how wrong a bound is". The pair only exists when someone also measured it, so the set
is selected for disagreement and the median (0.19) says nothing about a bound's error. Renamed
`inter_study_disagreement`; the result is recorded in notes §1e as disagreement, with the
direction finding unclaimed. In the same producer the pure-bound class was decided on rows our
molecular-weight rule could convert, so 18,134 rows were dropped before classification and the
headline read 14,381 of 14,433 (99.6%); on all rows it is 15,794 of 15,845 (99.7%). Rule: decide
class membership on every row and let only the arithmetic drop the unconvertible ones, counting
what it drops. The "two-fold ladder" was stated in the design before it was tested; the data
shows no ladder (bounds 49.6% on a power-of-two rung, exact values 50.4%), so the 2x floor stays
an assumption.


## A test too narrow for the thing it was meant to find, reported as absence (2026-12-13)
The two-fold-ladder check counted exact powers of two only and found bounds no more rung-like than
exact values (49.6% vs 50.4%); the notes then said "no ladder visible" and the manuscript carried
"the two-fold assumption failed". Widened to four two-fold families (a*2^k, a in 1, 1.5625, 1.25, 3)
and split by native unit, ~86% of bounds sit on a family (baseline 10%), and µg/ml-native bounds fall
to the baseline after conversion (86.5% -> 11.9%). Rule: before reporting an absence from a
structural test, state what the test cannot see and check that on a positive control. The first
test was already unit-keyed, so the "scrambled by mixing converted values" premise was not the cause.
Same-study pairs (a bound and a value from one study): not explained by measurement type (MIC in 2,438
of 2,446), medium or strain; kept as an open observation, not dropped.


## "Identical on every recorded field" read as "the same experiment" (2026-12-13)
616 same-study pairs matched on eight recorded condition fields, and the leftover disagreement (median
exact/bound 0.25) was kept as an open observation. The pairs are keyed on SEQUENCE, and DBAASP records
acylation, amidation, cyclisation and lanthionine bridges in other fields, so 545 of the 616 span two
entries that differ in structure fields. Five traced papers confirm it: the apparent contradiction is
between a parent and its lipidated, amidated or cyclic variant (four) or between assay conditions DBAASP
does not record (one, salt). Rule: a join key that drops modification matches molecules that are not the
same; "equal on the recorded fields" is only as strong as the fields recorded and the key used.
`>X` was not found to be overloaded (no field or note wording separates "no inhibition" from "highest
tested"; the papers use it in the usual sense). This also qualifies the inter-study ratio set as
"same sequence", not "same molecule".


## A leaderboard entry called "top" from one of two sources that disagree (2026-12-13)
`Antimicrobial-Peptides` was called QMAP's top E. coli entry, taken from the released results CSV
(0.5228). The repository README, which a reader sees first, ranks `AMP_regression_EC_SA` first (0.52 vs
0.51), because the README's Witten row does not match its own CSV. Neither gap exceeds the seed sd
(0.0169). Rule: "top" needs the source and the margin against run-to-run spread; say "the two leading
neural methods" when they are within noise. Identity itself was never wrong: Cai et al. is BERT-AmPEP60.

## 2026-12-13 — a search index served a superseded licence document; two readings agreed because they shared the cache
- **What happened (as the author reports it).** A verification pass concluded DBAASP publishes a bespoke, restrictive
  terms PDF and that our §35 redistribution decision was wrong. A second, independent-looking reading agreed. Both drew
  on the same stale copy served by a search index. The current Terms and Conditions carry a Data Access Policy
  permitting redistribution without restriction, conditional on acknowledgement, with no non-distribution clause.
  The only thing that resolved it was fetching the primary document.
- **Lesson.** Two readings agree only evidentially if they do not share a source. Agreement between secondary readings of one
  cached copy is one observation, not two. Fetch the primary document, record its retrieval date and hash, and say
  which copy each reading used. Same failure mode as the notebook-versus-table case, one level further out: there
  a derived artefact stood in for the table, here a cached index stood in for the document.
- **What I could and could not check.** The rendered page (2026-12-13) matches the policy wording in our 2026-11-17 saved
  text, so that file was not an older version of the policy. The PDF URL returned an empty body, so the PDF itself
  was never read here. The hold cost one round (check, hook, banners) that is now removed.

## 2026-12-13 — a search index served a superseded licence document; two readings agreed because they shared the cache
- **What happened (as the author reports it).** A verification pass concluded DBAASP publishes a bespoke, restrictive
  terms PDF and that our §35 redistribution decision was wrong. A second, independent-looking reading agreed. Both drew
  on the same stale copy served by a search index. The current Terms and Conditions carry a Data Access Policy
  permitting redistribution without restriction, conditional on acknowledgement, with no non-distribution clause.
  The only thing that resolved it was fetching the primary document.
- **Lesson.** Two readings agree only evidentially if they do not share a source. Agreement between secondary readings of one
  cached copy is one observation, not two. Fetch the primary document, record its retrieval date and hash, and say
  which copy each reading used. Same failure mode as the notebook-versus-table case, one level further out: there
  a derived artefact stood in for the table, here a cached index stood in for the document.
- **What I could and could not check.** The rendered page (2026-12-13) matches the policy wording in our 2026-11-17 saved
  text, so that file was not an older version of the policy. The PDF URL returned an empty body, so the PDF itself
  was never read here. The hold cost one round (check, hook, banners) that is now removed.

## 2026-12-13 — first laundering run undercounted bounds: a ceiling written in a free-text note is invisible to a concentration-only parse
- First run read bounds from the concentration field only: 322 of 393 negative sides were "a bound", 71 "no value". Reading the
  71 showed concentration "NA" with notes such as "Not active up to 500 µg/ml". With note ceilings parsed: 389 of 393
  (consistent with the older 886/895). Lesson: before reporting a share of "no value", read the rows behind the residue.
- First reading of the 36 equal-value cells as "relation dropped" was wrong for 12 of them: DRAMP02348 holds MIC=128 for
  strain 97-4 and MIC>128 for strain 99-1 of one species; the species-level cell pools strains. Compare strains before
  calling an equal number a substitution.

## 2026-12-13 - an anchor that counts a key which joins to nothing
- inter_study_disagreement keyed DBAASP rows on `str(rec.get("sequence") or "")`; 669 multimer records have none, so their
  rows for a species all landed on ONE pair per species. 102 of 74,162 pairs (5 of 15,845 pure-bound) were phantoms, and in the
  row-level sensitivity they carried 19,556 of 24,835 bound/value combinations. The headline moved by 5 pairs, the sensitivity
  by a factor of five: the size of a bug in a key is not the size of its effect. Rule: assert that every key joins to something,
  and count what does not, before an artefact is stamped. The same key sits in silent_resolution (16,053 -> 16,043 joinable).
- Reading a paper table through a text flattening: the three tables were checked against DRAMP's own strain tags before the
  columns were trusted (CP208 H744, CP209 Z61, E. coli 32 / 11 all matched), which is what made the "DBAASP has a bound where
  the paper has a value" reading safe to state.

## 2026-12-13 - a prediction made from a methods paragraph, settled by the rows
- The supplement's criterion (v), "a non-empty numeric concentration value", did not say what happens to `>X`; two readings were
  possible and the paper could not choose between them. The released CSV keeps `concentration` and `activity` side by side, so the
  answer was a count of rows, not an argument. Rule: when a release carries both the raw string and the derived number, test on
  the pair; do not reason from the prose.

## 2026-12-14 - modal-ceiling contrast (0.473 vs 0.305) is not reportable as a difference
- Source: qmap_metric_decomposition.json, pooled molecular_weight_test, r(prediction, -log10 MW), Fisher-z 95% intervals.
  >128 ug/ml ceiling: n = 183, r = 0.473, CI [0.352, 0.578]. >100 uM ceiling: n = 90, r = 0.305, CI [0.105, 0.482].
  The intervals overlap over [0.352, 0.482]. A Fisher-z test of the difference gives z = 1.52, two-sided p = 0.13.
- Consequence: the pair is not a "bound labels track mass more than uM-native labels do" result, in any form. The pooled groups
  do not separate either: bound-derived ug/ml 0.453 [0.387, 0.514] against value-derived ug/ml 0.387 [0.349, 0.425] and
  uM-native bound-derived 0.433 [0.358, 0.503]; the model correlates with mass at about 0.38-0.45 in every group.
- What stays: the identity (label = 3 + log10 X - log10 MW at a fixed ug/ml ceiling) and the within-ceiling figures as descriptions
  (notes section on the mass mechanism already makes no claim of separation). What goes: any sentence comparing the two modal
  ceilings or reading 0.45 as evidence of the mechanism.

## 2026-12-14 - the BATTLE-AMP +-0.1% shortfall is not monoisotopic-vs-average mass
- First reading: their units.py uses monoisotopic residue masses, so a molar bound converted with our average mass would miss at 0.1%.
  Measured on their 5,207 sequences: |avg/mono - 1| <= 0.09% for every sequence, so that cannot make a 0.1% miss. The released
  ug/ml on molar-native rows is DBAASP's own `activity` field (WRT: 29.4752 = 64 uM x 460.55 Da); our mass against the implied mass
  differs by median 0.097%, max 0.52% over 1,251 peptides. Record the mass gap against DBAASP's implied mass, not against their code.
