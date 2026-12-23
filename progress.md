# progress.md — AMP-Discord

Resume from here. Reference configuration: `amp-discord-ref-2` (tag `config/ref-2`, frozen). Methods record: `notes/labelling_methods.md`. Dead ends: `dead_ends.md`.

## Current task (started 2026-11-03): exhaustive organism / cell-type classifier audit

**Why:** four unvalidated patterns were found one at a time: `MIC=>` bounds, the error-bar-before-`%` read, the DBAASP non-bacterial genus leak (4,714 rows), and `\brbc\b` vs `RBCs`. The classifier is a pure function of the target string, so every distinct string gets a verdict in a reviewable table, with no sampling. The whole map is fixed at ref-3, not patched instance by instance.

**Baseline (ref-2, before any change; source `outputs/tables/*.json` at commit a385af4):**
- Type A 861 / B 596 / U 1,654 contradictions (`typed_conflicts.json`)
- Type A by kind: (a) 326, (b1) 94, (b2) 200, (c) 232, (u) 9 (`headline_by_kind.json`)
- dbAMP self-contradiction 1,720 sequences (`dbamp_self_contradiction.json`)
- dbAMP mammalian Targets values: 308 non-cancer + 1,530 cancer-line entries (`coverage_table.json`)
- dbAMP erythrocyte rows misfiled as antibacterial: 30 segments / 8 entries with a value (`dbamp_toxicity_provenance.json`)
- cytotoxic axis: 0 conflict cells

### Done
- dbAMP cache discrepancy resolved: 35,600 rows = 35,518 curated (IDs 1–35,518, no gaps) + 82 `dbAMP_G` "Newly-designed" rows. The file was built 2024-09-02 (zip member and xlsx timestamps): after the paper's June 2024 snapshot, before publication. The G rows are bare E. coli listings with 0 overlap with DRAMP/DBAASP and 0 conflicts. `dbAMP3.fasta` holds 35,599 records; `dbAMP_G0082` is absent from it.

- Methods-note edits applied (uncommitted): DRAMP antibacterial two roles; §14 reconciliation, verified term by term against `headline_by_kind.json`; Experimental Evidence reasoning; 1,838 as a limitation; cache resolution.
- Step 1 done: `src/validate/classifier_audit.py` → `outputs/tables/classifier_audit_strings.csv`. Distinct strings: DBAASP species 8,240, DBAASP cells 232, dbAMP segments 51,578, DRAMP entries 4,760. "antibacterial" is never positively identified: 6,504 DBAASP and 40,070 dbAMP strings reach it only by the default fall-through.
- DBAASP cell strings (232) reviewed in full: erythrocyte selection is correct (25/25, no misses).
- Reference pass 1 done: `src/validate/taxonomy_reference.py` (NCBI) → `classifier_audit_reference.csv`. Disagreements found: fungi→antibacterial (DBAASP 2,634 occurrences, dbAMP 2,234 incl. "C. albicans"), viruses→antibacterial (MERS-CoV, HCoV, H1N1, DENV), Haemophilus→antiviral ("influenza"), Aeromonas veronii and Kluyveromyces→mammalian ("vero" lacks a word boundary), nematodes/insects/oomycetes/archaea→antibacterial.
- Candidate map written: `src/conflict/organism_map.py` (not imported by ref-2) and `src/validate/build_organism_map.py` → `data/reference/organism_map_table.json`.
- Recompute module written: `src/validate/recompute_orgmap.py` → `outputs/tables/ref3_orgmap/` (ref-2 tables are not touched).

- 2026-11-03 instruction round (DRAMP snapshot, b2, timing, DRAMP 5.0). Done:
  - DRAMP re-pulled → `data/raw/dramp_snapshots/2026-11-03/` (10:59 UTC). General 12,784 / patent 18,715 / clinical 96. Phase 1 cache kept.
  - Record diff: general +1,097 IDs, 0 removed (`outputs/tables/dramp_snapshot_diff.json`).
  - Conflict diff: A 861→860, B 596→642, U 1,654→1,676 (`dramp_snapshot_conflicts.json`).
  - Evidence dating: Type A 644 pre-2024-09 / 0 post / 217 undatable (`evidence_dating.json`; re-pull `evidence_dating_2026-11-03.json`).
  - b2: 128 Gram-class claim supported, 38 contradicted, 34 no class named (`b2_resolution.json`). Ruling NOT implemented; awaits the study lead.
  - Web tables vs bulk parse for all 191 b2 records: 148 identical, 43 differ, with errors on both sides (`b2_web_check.json`).
  - DRAMP organism reference file: not on the public pages, unresolved. Methods §18–21 written.
- Unresolved: per-record attribution of the 43 web-vs-bulk differences; why DRAMP's log records 140 updated general entries while 1,097 were added.

- Reference pass complete: residual homonyms DBAASP 72 / dbAMP 582 / DRAMP 162; unresolved 392 / 4,454 / 1,278 distinct strings (`classifier_audit_reference.csv`).
- Candidate map built: `data/reference/organism_map_table.json`, with 1,009 keys, 18 homonym genera resolved at binomial level, 1,492 abbreviation expansions, 40 fuzzy genera (all reviewed correct) and 28 acronyms.

- Recompute done (commit cf0505e). The fixed map gives Type A 861→863, B 596→598, U 1,654→1,672. The bare-term intra-record 57/235 is an artefact (HIV-1 integrase prose defaulted to bacteria) and is withdrawn from §11. Fixed-map agreement with the reference: DBAASP 0 disagreements; dbAMP 285 and DRAMP 14, all reference-side except 3 occurrences. Methods §17 written.
- Map bugs found and fixed along the way: serotype colons split as headers (`O157:H7` → `H7` → a human cell line), header-first kingdom, homonyms dropped to unknown, missing host-species prefixes. See dead_ends.md.

- Classifier audit, reference and fixed-map recompute outputs committed with clean stamps (c6f7ace, generated at 74afe2c).

- 2026-11-03 prior-art round:
  - QMAP and ESCAPE verified from their full texts.
  - Harm under each resolution rule: `outputs/tables/silent_resolution.json` (ref-2) and `ref3_orgmap/silent_resolution.json` (fixed map). Positive wins: 670/2,734 sequence × class pairs are false positives by all evidence. Bounds-as-measurements: 16,291 pure-bound DBAASP pairs; 789/861 Type A cells have a bound as the negative side.
  - Hemolysis vs QMAP: `hemolysis_vs_qmap.json`. 3,237 sequences rest only on non-HC50 rows; of 177 hemolytic DBAASP-side cells, 46 kept / 98 removed / 33 flipped.
  - Methods §0, §22 and §23 written. ete4 not installable; ete3 used.

- ete validation done: 290,239 occurrences agree, 305 disagree (254 validator artefacts, 46 map `unknown`, 5 others including 2 wrong-axis map errors). Final outputs stamped clean at f25dc58, committed d03508c.
- `cell`-rule leak found: at least 15 strings / 21 occurrences naming a microbe are read as mammalian because an assay prefix matches Cellosaurus (§17). Not fixed; goes into ref-3. Effect on the figures unresolved.

- 2026-11-09 ruling round, outputs clean at 1505e1a:
  - b2: the positive at organism level is our copy of the record-level label, so all removed. Type A 863 → 659 (fixed map), 861 → 661 (ref-2).
  - Oomycetes are their own class: 120 strings / 317 occurrences. Antifungal axis insensitive (§24). Source-grouping overrides counted (§24).
  - bioRxiv dependency dropped.
  - Cell rule: taxonomy first, whole field, validated directly against Cellosaurus: 211/211 names (§25).
  - Bound dependency: 784/863 (90.8%), 580/659 after b2; 79 without numeric bounds, of which 78 are prose ceilings (§0).
  - Asymmetry: 506/989 vs 170/1,761, RR 5.30, z 24.26; depth-adjusted MH RR 1.11 (§0).
  - Magnitude replaces the old threshold wording. Gap definition changes the conclusion (widest: median 8-fold; closest: median 2-fold).

- 2026-11-16 round, outputs clean at afaf214:
  - Note rows included on antibacterial (ruling): Type A headline **895**, span 659 (§26).
  - §0 restructured: (1) within-article aggregation, measured as 90.1% within one article, strain at most 38.6%, same named strain 55.8%; (2) evidence depth 27.2% vs 0.98% (27.9-fold), stratified RR 0.84; (3) counts. The bound dependency is stated as total (886 stated ceiling + 9 bare "Not active"). Both gap definitions reported. Ojeda sentence uses 48.7% unevidenced.

- 2026-11-17 round, outputs clean at ad067b3:
  - Item (1) reframed to condition-dependence and measured. 1,896 same-strain pairs: 941 (49.6%) carry a recorded condition or inoculum difference; 955 (50.4%) have identical recorded conditions (unresolved).
  - Same-PMID partition (§27): 351 of 895; 182 multiple results, 169 single (28 opposite readings, 77 DRAMP label vs its own entry, 64 no DRAMP reading).
  - Standing rule added: every §0 figure states population, denominator and join key. Withdrawn list added to §0 and dead_ends.md.

- 2026-11-17 (later) round, outputs clean at d907087:
  - DBAASP V4 full text read (PDF from the study lead). The three curation-policy quotes are verified. Our snapshot is the V4 August 2026 release; no migration needed.
  - §0 rewritten to one thesis (final; not to be restructured again). Lead: 28 opposite readings of one result among 351 same-article cells. 497 of 895 (55.5%) have a positive with no supporting measurement.
  - Value–bound pairs renamed "coexisting" (DBAASP policy). Benchmark rules measured: QMAP, GRAMPA, Yan, AMPBench-MT, PathoMIC, BATTLE-AMP.
  - Condition coverage (V4 snapshot): salt type 5.0%, salt concentration 4.3%, pH 0.9%, serum 1.0%. ECOFF audit: no ECOFF/EUCAST/breakpoint wording in any source.
  - 18 citations verified (§29). Puxeddu cited as method-dependence (the authors say not artefact).
  - Regeneration is resumable, atomic and detached. Unseen commit ad067b3 logged in notes/provenance.md.

- 2026-11-17 (final) round: §0 now leads with 497 of 895 (55.5%), and the partition sums to 895 (389 + 497 + 9 unassessed). The 28 is the measured floor on curation disagreement, with two caveats. DBAASP version verified by counts: V4 data, 5 of 6 counts match, MD entries 9,070 vs > 9,200, so not shown to be the identical snapshot. Benchmark table moved to §30. V4 does not mention ionic strength or serum; the earlier claim that it did came from a third-party summary.

- 2026-11-17 flip validation scored: 111/111, all 10 cells admitted (gemini + deepseek identical). Token fixes admitted.
- 4-unit floor never ran (config key under the wrong parent). It touches 314 assertions; Type A 899 -> 887 if enforced. Floor sheet drawn (40 items); ref-3 freeze waits on it, or freezes without the floor.

- 2026-11-17: Qwen third flip labeller, three-way unanimous; flip re-scored with 3 runs (model consensus). External `_analysis/` moved out of the repo.
- Config audit: one silent default (the floor); two stated rules differ from behaviour (organism match level, lowercase), 0 figures moved. Rule gaps: 0 effect on conflict figures. Hard-case scorer has an n-run + adjudication path.
- ref-3 waits for the floor sheet (three model runs).

- 2026-11-17 (review round), outputs clean at 797706f:
  - Type A re-partitioned to category (a): 393 in the ref-3 candidate (399 without floor; 389 at C2). (b) 105, (c) 432, (u) 9.
  - §0 leads with intra-record contradiction: antifungal 50/940, antibacterial 69/2,406, z = 3.44.
  - dbAMP granularity fixed (587 segments, 1,734 measurements; 1 cell (c)->(a)). Species match fixed (+23 cells, +1 (a)).
  - QMAP released-label audit: 13,528 / 61,416 labels (22.0%) rest on bound-only DBAASP evidence.
  - Dropped: third cytotoxic axis, patent stratum, extra consensus runs, hard-case sheet.

- QMAP: 8,405 / 35,361 joined test-split labels bound-only; 99.3% of bound-only labels equal a bound (strong form); drift at most 96. DRAMP (c) curation depth: 76/76 checkable cells hold the measurement in the cited article; 57 not checkable. Ruling wording recorded with reviewer provenance.

- §0 final structure: (1) QMAP test labels 8,405/35,361 bound-only, 99.3% equal a bound, drift capped at 0.71%; (2) mechanism (intra-record, V4 policy); (3) curation depth 76/76, CI [0.952, 1.000]; (4) Type A 393 + classes; (5) limitations. Floor sheet and human audit are supporting work, not blockers.

- Drift residual stated: 1,821 labels (2.9%) outside the join. Unjoined labels are non-canonical peptides, bound-only at 28.9%, so the headline shares are conservative lower bounds; including them gives 23.9% for the test splits.
- DBAASP redistribution decided: raw snapshot publishable with attribution (terms retrieved 2026-11-17). DRAMP/dbAMP terms to check before release.
- Audit sheet pre-fetched: 84/120 rows with passages; the 36 unavailable all lack a PMID.

- Abstract-level statement leads with the conservative reading (lower bounds; 22.2% / 23.9% after the O/B encoding join; 56 of 62,729 unjoinable).
- dbAMP provenance finding: bulk file has no reference for any entry; web PubMed field on 48/75 sampled; the claim is scoped to the machine-readable distribution.
- Terms decided: DRAMP general+clinical CC BY 4.0, redistributed; dbAMP academic-use only, code plus manifest.
- Audit passages: 104/120; the 16 unavailable have no PMID anywhere.

- QMAP releases no per-label predictions (summary metrics per split only; checked 2026-11-22). Limitation stated: label contamination measured, effect on reported performance not; training experiment named as the route.

- Bound-derived label concentration measured (no model): test-split µM-native bound-derived labels put 60.2% of their mass on five values (24 effective values) against 21.2% for value-derived; on a fixed round-ceiling set, 75.7% vs 22.1%, +53.5 pp [+52.1, +54.9], and +49.9 pp under the one-row-per-label pooling control. µg/ml-native bounds do NOT concentrate (2.2% vs 0.9%): molecular-weight conversion spreads one ceiling over many values. So the "test set rewards the ceiling convention" statement holds for the µM-native portion (4,424 of 35,361 test labels) and is explicitly not claimed for the rest.
- QMAP's "Linear" baseline re-run locally for E. coli (its own code path, splits, filters and metric code). Reproduces the published row to 1.6e-5 on all five splits, n identical. MEASURED EFFECT: removing the bound-derived test labels takes mean Pearson 0.3607 -> 0.3094 (-14.2% relative), negative in all five splits, below a same-size random-removal null (2,000 draws) in every split. RMSE barely moves (0.982 -> 0.996), so the inflation is specific to correlation metrics. Magnitude-matched control: about one third of the drop survives matching (0.3402 vs 0.3571), decisive in 2 of 5 splits, so most of the raw drop is range restriction and that is stated. A quarter of bound-derived labels have no value-derived label at their magnitude at all; bound-derived labels are 20.2% of test labels but 60.5% of labels >= 100 uM. Dropping them from training too: 0.3607 -> 0.2617. Limitation reworded from "a future study could" to what was done and what it does not cover.
- Environment for the re-run lives outside the repo at ../AMP-Discord-ext (venv, frozen requirements, qmap wheel, ESM2 cache). `_analysis/` is now gitignored because, being untracked, it marked every provenance stamp dirty; both new outputs are stamped clean at HEAD.

- Floor sheet scored: 39/39 agreement, no splits, L038 withdrawn as a bound on a range (6 such rows in DBAASP, 0.017%, all clearing the floor at both ends). Schema mismatch documented: the runs answered binary negative_assertion, not the sheet's 3-class label.
- Floor sensitivity: the floor removes exactly 6 Type A cells, and the count is FLAT from floor 2 through 8, moving only at 16 and 32. The verdict-level invariance window is much narrower than the sheet suggests (corpus: 3.5-4.0 uM, 1.14x; 2.0-4.0 ug/ml, 2x), so the "13-fold" claim is not available; the outcome-level invariance (2-8, four-fold) is.
- **RESOLVED (§33b):** §33's Type A figures (393 / 399) are correct and reproduce, but only with the fixed organism map installed by recompute_orgmap.patch(). A direct run of type_a_partition.py is a stock-map run and gives 399 / 405; it also writes a different file (outputs/tables/type_a_partition.json) from the one §33 quotes (ref3_orgmap/). Verified: patched single config = 393 / 939 cells / 1,186 before b2, identical to the driver's artefact. floor_sensitivity.py now installs the patch and asserts 393 / 399. Rule: a producer quoting a Type A figure installs the fixed map or says it is stock-map. ref-3 freeze is NOT blocked.

- Top leaderboard entry re-run (Antimicrobial-Peptides, 10 seeds x 5 splits): published mean 0.5228 reproduces within seed spread (re-run 0.5099, sd 0.0169), but split 4 does not (published 0.4813 above our max 0.4670). RANKING: the quantity that matters is the PAIRED per-split gap from QMAP's own CSVs (-0.043, +0.043, +0.014, +0.015, -0.007; negative in 2 of 5 splits; paired sd 0.0318 = 7.3x the mean gap 0.00438; SE of the mean 0.0142, so the mean gap is 0.31 SE from zero). The seed sd of 0.0169 is one entry's training noise, kept separate and NOT the evidence for the ordering; the other entry (EC_SA, ProtBert fine-tune, ~6.7 GB to train vs 7.3 GB RAM here) is unmeasured. QMAP itself reports no training-seed variance (main text; supplement not read), calls the neural gap "modest", and its own per-split gaps already change sign in 2 of 5 splits (-0.043, +0.043, +0.014, +0.015, -0.007; paired sd 0.032). So this CONFIRMS and QUANTIFIES a caveat the paper makes qualitatively and adds the training-seed component; it does not disclose anything concealed. Between-group share 25.6% vs Linear's 28.4%; drop r->partial 0.058 vs 0.066 — similar, so contamination does not reorder the methods.
- Licensing evidence was NOT tracked (data/raw/** is ignored): now committed with line endings pinned so the recorded hashes verify, and gated by licensing_evidence.py.
- Stratified weighted scorer for the 120-row audit written and self-tested; blocked on the human labels.
- Floor universal-floor delta table, ANCHORED: the floor-off column reproduces all 40 released figures (each producer in a fresh subprocess); 24 of 40 move, all small (-7.1% to +0.3%); Type A 1101 -> 1086. The four earlier mismatches were harness leaks, not release defects: the bare-term flag left False by bare_antimicrobial_sensitivity (389/387, 1106/1104, bare_term bucket; verified causally) and an import-order binding of target_axis in silent_resolution (16,053 vs 16,291 = +250 fungal/oomycete pairs -12 misfiled bacterial pairs). Release untouched; 16,053 in section 0 stands. The floor key is NOT yet moved: 4 readers use the old path and intra_record_lead resets the floor to {}. prefreeze_gate: 2/4 pass; both failures expected (floor key nesting; 40 artefacts predate the stamp flag).

- QMAP's dbaasp pipeline READ (data/dbaasp @ 76f251a, still main's head 2026-12-12) and REPLAYED with its own Peptide/Target/consensus code on our raw V4 rows. Conversion (only unit string 'ug/ml', 1e3*v/MW, 3 s.f.; MW = integer residue masses -18 each +18, ACT +42, AMD -1, or RDKit MolWt of SMILES when the sequence has X) and the bound->point step (>X parsed as [X, inf); build_dataset pools the finite MIN, so a lone bound becomes X) are BOTH QMAP's own code. DBAASP's raw `activity` is a separate numeric in ug/ml with no relation (99.97% = the row's concentration on ug/ml rows) but QMAP does not read it. `activity_parser` (8X) is dead code. Replay is EXACT for 13,522/13,528 labels (99.96%; test 8,399/8,405); all 6 misses are ONE X-containing peptide, DBAASPN_21686 (222 vs 216, 2.7%).
- Permutation null for the 99.07% (tolerance +-5% relative to the candidate; label shuffle within native unit, 2,000 draws, seed 20261212): null mean 7.0% (max 8.1%), 0 of 2,000 reach it; free-MW null 6.4% (max 7.8%); doubling-series analytic 14.08%. Exact replay null: 0.22% ug/ml, 10.3% uM (shared ceilings).
- Mass-mechanism scope restated with populations (section 1b): demonstrated on 442 E. coli label-split pairs = 8.1% of the 5,438 scored pairs (3,288 distinct labels); available in principle for 3,968 test labels across all species (11.2% of 35,361; 47.2% of the 8,405 bound-only; uM-native constants are 52.6%). The requested 1.7% (607/35,361) divides an E. coli PAIR count by an all-species DISTINCT-label count, so it was NOT written. The Ozkat/Zueco attribution is not in the notes and was not verified; not written.
- Section 1c rewritten around the PAIRED per-split gap: -0.0427, +0.0427, +0.0139, +0.0152, -0.0073 (negative in 2 of 5 splits, two sign changes between adjacent splits, not three reversals); paired sd 0.0318 = 7.3x the mean gap 0.00438; SE of the mean 0.0142, i.e. the mean gap is 0.31 SE from zero. The seed sd 0.0169 is kept as one entry's own noise, not as the ordering evidence. EC_SA seed run stays unrun (memory).

- SECOND INSTANCE FOUND (stopped before items 2 and 3, per the standing instruction). AMPBench-MT: no code in its release (data tables only; official URL ZihengZhou06/AMPBench-MT returns 401; scanned the review copy Anoynoumous0501/AMPBench-MT-Review, whose file list matches the paper's release table, mic_regression/all.csv sha256 verified against its own checksum list). PathoMIC: code at anonymous.4open.science/r/PathoMIC-546D (62 of 63 files read): NO construction code, no unit conversion, no bound handling; it consumes pre-built train/val/test CSVs (Median_MIC) from a private path, so its labels cannot be scanned and its bound handling is undeterminable from the release.
- AMPBench-MT, measured on the table: DBAASP as sole source is CLEAN (718 coexisting pairs: n_exact_records = the DBAASP value-row count in 707, the all-rows count in 1; pure-bound pairs sole-sourced to DBAASP: 5 rows, 0 equal the bound; control on real values 98.3%). BUT 5,319 of the 5,529 rows sitting on DBAASP pure-bound pairs (96.2%; 7.2% of all 73,656 rows; null 8.4%, max 9.5%) have a target equal to the DBAASP bound, via rows that also name other sources (EC-SA collection alone: 743 rows, 98.8%). Units of those rows: 2,695 ug/ml-native, 2,617 uM-native, 7 mixed. Conditional test: at >128 ug/ml (n=92) pmic_median is exact affine in log10 MW (slope 0.99977, r=0.9999995); at >256, >250, >32 (n=30,30,19) residual ~1e-6; at uM ceilings the target is a constant (SD 0). Their 'estimated MW' reproduces our average-mass formula to ~1e-6.
- EC-SA collection (the BERT-AmPEP60 training file, EC.csv): 737 of 741 rows on DBAASP pure-bound E. coli pairs carry the bound as EC_MIC (99.5%; null 6.0%, max 9.2%); 741 of 4,042 rows = 18.3% of the file.
- OPEN, NOT DETERMINABLE FROM THE RELEASE: whether AMPBench-MT's own pipeline retains the bounds or inherits them from EC-SA/GRAMPA tables. Lower bound only: the test sees bounds only where DBAASP holds the pair, so bounds from other databases are invisible to it.
- CONSEQUENCE TO DECIDE BEFORE MORE NOTES ARE WRITTEN: section 0 says 'GRAMPA drops them' (an inference from the public notebook; grampa.csv is not in its repository) and section 30 says AMPBench-MT's exact-only rule 'drops the bounds as GRAMPA does'. Both are contradicted at the level of the released AMPBench-MT table, whose GRAMPA-named rows carry the bound (3,574 'GRAMPA;DBAASP' rows on pure-bound pairs, 98.8% matching). The QMAP-vs-GRAMPA divergence finding depends on the first.

- GRAMPA SETTLED (steps 1-4 of the 2026-12-12 block). Step 1 as framed is EMPTY: the AMPBench-MT table holds 555 GRAMPA-only rows and all 555 have no DBAASP pair, so a GRAMPA-only row cannot sit on a pure-bound pair; the dual tag 'GRAMPA;DBAASP' (n=3,574, 98.8%, within-tag null 8.5%) is GRAMPA's recorded origin. Full tag-combination breakdown written (section 1d). Step 2 answered it directly: data/grampa.csv IS in zswitten/Antimicrobial-Peptides master (7,830,941 bytes, regular blob, git blob sha verified): 4,643 of 4,653 pure-bound pairs carry the bound (99.8%; null 5.4%, max 6.4%; control 99.1%); 4,958 rows = 9.7% of the table, 12.9% of its DBAASP-origin rows (lower bound). Mechanism in the scraper (DBAASP.ipynb cell 3, re.search first number): '>128' -> 128. Raw DBAASP.data: 43,034 of 43,036 values plain numbers, 5,250 of 5,263 pure-bound pairs hold the bound (99.75%).
- NOTES CORRECTED, flagged as corrections and not silently: section 0 practice list and 'QMAP is the instance we can measure'; the divergence paragraph (bannered SUPERSEDED, text HELD, not deleted); the withdrawn-list entry; section 30 GRAMPA / AMPBench-MT / PathoMIC / Yan rows; the literature table; one sentence of mine in the harness section (16,053 'for GRAMPA's drop'). dead_ends.md records the notebook-versus-table failure mode.
- DIVERGENCE FINDING: INVERTS to convergence (QMAP and GRAMPA both turn >X into X, by different mechanisms). Held per instruction; the decision to rewrite it as convergence is the lead's.
- STILL UNSTARTED: the BenchAudit interface scan (step 5, low priority).

### Running
- (none)

### Next
1. ref-3 composition: fixed map, admitted token fixes, dbAMP toxicity removal, G-series exclusion, misspellings, b2 removal, rulings, config errata.
2. Report the corrected count, ref-2 superseded with delta, and the span across defensible parsing configurations.
3. Open checks: DRAMP33019 full text; DRAMP organism reference file; the 43 web-vs-bulk differences; DRAMP log 140 vs 1,097.

### Supporting work (ref-3 freezes when these land; the paper's spine does not wait)
- Floor validation: model-run labels for `logs/floor_validation_sheet.csv` (-> data/external/floor_labels/).
- Organism-measurement audit: one human auditor on `logs/organism_measurement_audit_sheet.csv` (120 rows).

## 2026-12-13 — leaderboard corpus, bound checkability, inter-study disagreement
- Measurement 1 (committed, stamped clean): `Antimicrobial-Peptides`' E. coli corpus, 571/3,401
  rows (16.8%) on DBAASP pure-bound pairs; DBAASP-only rows carry the bound 495/498 (99.4%), null
  7.1% (max 11.0%). Both leaderboard neural methods train on the artifact (notes §1e).
- Measurement 2a: 15,794 of 15,845 pure-bound pairs (99.7%) have no exact value anywhere in the
  snapshot; upper bound (sequence-as-written matching). First-run 14,433 denominator corrected.
- Measurement 2b renamed `inter_study_disagreement`; not bound error (selection effect). Three
  caveats closed in notes §1e: unconvertible rows are modified peptides (185/950 pairs lost),
  same-study pairs reported separately (median 0.25), no two-fold ladder visible in the data.
- `amp_corpus_bound_check` now applies and asserts the fixed organism map (the stamp had said False).
- Next: restructure §0/§1 around mechanism / four-table prevalence / QMAP as worked case /
  limitations / availability; then the BenchAudit scan (unstarted).

## 2026-12-13 (later) — ladder by unit, same-study characterisation, BenchAudit
- Two-fold ladder redone over four families and by native unit: ~86% of bounds on a family
  (baseline 10%); µg/ml bounds fall to 11.9% after MW conversion. The earlier "no ladder" reading
  (powers of two only) is corrected in notes §1e and recorded in dead_ends.md.
- Same-study pairs (2,446): MIC in 2,438; 616 pairs match on all eight recorded fields, median
  exact/bound 0.25, 88% below 1x: direction unexplained, kept as an open observation.
- §5 limitation sentence on per-label predictions written. BenchAudit read-only scan: notes §1f
  (no plug-in registry; SMILES-keyed; no qualifier or unit column).
- Manuscript still carries "two-fold assumption failed": needs the correction.

## 2026-12-13 (end) — same-study pairs resolved; gate artefacts committed
- Raw records of 20 of the 616 read; five traced to papers (32781586, 38275314, 25157458, 36835362,
  34347446). The direction is the sequence key joining variants (545 of 616 differ in structure fields) plus
  unrecorded salt in one case. `>X` not overloaded. Direction dropped. Notes §1e, dead_ends.md updated.
- Not traced: PNAS 36649429 (no MIC table in full text) and one temporin paper (table not found).

## 2026-12-13 (late) — does QMAP pool across molecules sharing a sequence?
- No, from code: build_dataset.py groups per DBAASP entry (targets[target.specie] inside the per-entry
  loop; row id = peptide.id). Closed by one limitations sentence in notes §5; nothing measured.

## 2026-12-13 (verification pass)
- Method identity settled (notes §36a): Cai = BERT-AmPEP60 = AMP_regression_EC_SA; §5.3 stands; "top entry" wording fixed.
- DBAASP API schema fetched: numeric `activity` exists (µg/ml, no relation); independent reading wrong. §36b.
- DBAASP redistribution put on HOLD: hold note, licensing gate check, local pre-push hook. Snapshot was never tracked or pushed.
- Corrections (Zueco, Schuh, DAVIS), md5-identical files, activity_parser recorded (§36d-f). Manuscript is outside this repo.

## 2026-12-13 (freeze) — ref-3, paper scope
- Floor key moved under thresholds (floor now enforced); reference_configuration ref-3 written, hash verified,
  tag config/ref-3 created locally (not pushed); src/utils/freeze_config.py written (the header named a tool that did not exist).
- 13 cited artefacts regenerated from clean e163a07; no cited value changed. Paper-scope figure_citation_gate (staleness
  check, negative control passes). 4/4 gates pass. Conflict-paper figures reported, not enforced.
- DBAASP snapshot redistribution on HOLD; gate fails if tracked/pushed without sign-off; local pre-push hook.

## 2026-12-13 (DBAASP) — hold lifted
- Hold signed off; check and pre-push hook removed; snapshot tracked (list + deterministic gzip of detail); terms re-saved
  and hashed from the live page (PDF URL empty body); acknowledgement + citation verbatim in ACKNOWLEDGEMENT.txt;
  licensing_evidence now verifies tracked + hash + acknowledgement. dead_ends.md entry added.

## 2026-12-13 (laundering check) — do bounds stored as values manufacture Type A cells?
- New producer src/validate/laundering_check.py (stamped clean at bd9b97e): rebuilds the 393 ref-3 Type A (a) cells
  (asserted equal to type_a_partition C6), token tables for DBAASP/dbAMP/DRAMP with the relation kept, step 1b/2/3.
- Result, literal definition: 36/393 = 9.2% of cells have a positive-side exact value equal (number, unit) to a >X held
  for the pair by another database; permutation null mean 6.9, p97.5 12, max 18. Between the 5% and 20% thresholds:
  reported, not decided. Strain-refined variants 2.8%-6.1% (see JSON). Direction of any substitution unresolved.
- Anchor note: inter_study_disagreement's 74,162 pairs / 15,845 pure-bound pairs include 102 / 5 keyed on an EMPTY
  sequence (records with no top-level sequence); 15,840 are joinable. Not corrected in that artefact.
- DBAASP carries 5,939 ">X"-equivalent bounds ONLY in the note field (concentration "NA", "Not active up to X unit");
  neither typed_conflicts nor QMAP reads the dose.

## 2026-12-13 (follow-ups to the laundering check) - decision, anchor fix, free-text reach
- DECISION (user): the papers stay separate. Conflict work = second paper. 6.1% strict cut does not carry a combined thesis.
- Anchor fixed: 669 multimer records have no top-level `sequence`; keyed on "" they made phantom pairs (102 of 74,162; 5 of
  15,845 pure-bound). inter_study_disagreement and ladder_and_same_study now set them aside and count them; regenerated
  under ref-3 from clean 2db9c0d (+ same_study_raw_read). Denominator 15,840; no-exact-anywhere 15,789 (99.68%); 950/765 ->
  920/745; 616/545 -> 611/540; 2,446 -> 2,441. Gates 4/4. notes §39a + paper_structure updated.
- OPEN: silent_resolution.json's 16,053 / 75,496 anchor has the same defect (joinable 16,043 / 75,361); fixing it
  invalidates nine gated artefacts (silent_resolution.py is in _SCAN). Not done; needs a decision.
- Papers read (in memory): 25494332 (MIC 128 vs MBC>128: measure mix), 10223951 (cyclic vs reduced, same sequence: molecule
  mix), 10085049 (paper MIC=64 for H744/Z61; DBAASP has >64: DBAASP bound where the paper has a value). DRAMP faithful 3/3.
  Four 2019 papers (incl. 31212183 / DRAMP21342) paywalled, unread.
- freetext_ceiling_reach.py (stamped clean b007328): 3,416 note-only DBAASP pairs, 0 in any DBAASP-derived benchmark
  (QMAP, EC-SA, Witten DBAASP.data, GRAMPA DBAASP rows): silent loss, not substitution. DRAMP relation-less doses: 392 on
  species-rank organisms, a few dozen pairs reach AMPBench/GRAMPA/Witten; where DRAMP is the origin the number IS read as a value.
- UNRESOLVED: 10 of 71 note-only pairs present in AMPBench-MT via other sources store the DBAASP ceiling as a value
  (null 1.0, p97.5 3); 7 are GRAMPA;YADAMP. Not traced to a record.
- Recorded, not measured: strain pooling as a source of species-level conflicts (notes/second_paper_strain_pooling.md).

## 2026-12-13 (round 3) - BATTLE-AMP supplement, silent_resolution anchor, reach summary
- BATTLE-AMP (Brief Bioinform 27(6):bbag649, 2026-11-24) read from the user's PDFs. No censoring language in either document;
  S8 shows unit choice changes exact-value labels as a function of mass (length bins, ~a quarter at 31-40 aa). Section 4.4 narrows
  to the censored case. Citation row corrected (notes 39e). Items 4 and 5 (does their released dataset carry substituted bounds;
  the bounds-below-32 prediction) NOT run: they need the dataset from github.com/szczurek-lab/battleamp-snakemake, a download
  awaiting permission.
- silent_resolution fixed (feae864): multimer rows (2,885) set aside; 75,496 -> 75,361 pairs, 16,053 -> 16,043 all-bound.
  Nine dependent artefacts regenerated clean at feae864 and NOT COMMITTED: the stop rule fired. Eight are value-identical
  (QMAP replay, AMPBench, EC-SA, Witten, GRAMPA, corpus, ladder, inter_study except the anchor text). silent_resolution moves
  54 leaves: coexisting pairs 3,398 -> 3,357, a count of row pairs 3,056 -> 725 (medium), 1,896 -> 1,867 (same named strain).
- reach_summary (e0bdfed): 4,769 antibacterial note-ceiling rows on 4,089 pairs; 3,623 note-only pairs (4,108 rows); 3,548 pairs
  (4,030 rows) reach no artefact; 3 DBAASP-origin pairs (1 AMPBench not equal, 2 Witten on an X-residue sequence, untestable).
- Measure mix recorded for paper two (not measured).

## 2026-12-13 (round 4) - anchor artefacts committed, BATTLE-AMP tables measured
- silent_resolution + eight dependent artefacts committed (96a00ef); notes updated in place (3,398 -> 3,357; 1,896 -> 1,867;
  75,361 / 16,043), section 39f. Neither figure is in the manuscript (user).
- BATTLE-AMP clone (shallow, no submodules, commit 8c659c0c) at E:/My-Projects/AMP-Discord-battleamp, outside the repo, read-only.
  battleamp_bound_check.py (stamped clean b936da3): 8,274 of 33,272 filtered rows are `>`; 348 below 32 ug/ml, 156 equal to 32;
  43 of 3,415 general-activity actives rest only on `>` rows; regression targets set by `>` rows only: 493/2,535 (E. coli),
  366/1,570 (S. aureus); 3,339 of 3,340 pure-bound pairs store the bound (null 7.95%). Gate: 14 of 14 paper figures, 4/4 gates.
  No inference about intent or about any model result is written (user instruction).

## 2026-12-14 - uniform re-run of the six prevalence checks (notes 39h)
- uniform_bound_match.py (producer committed first, 17b510a; artefact stamped clean): one rule - (sequence, canonical species) pair,
  any stored value vs any bound in uM, no geometric-mean candidate, windows 0.1/1/5/11%, null recomputed per source.
  Result at +-5%: rates 93.2% (AMP corpus, all rows) to 99.97% (BATTLE-AMP 3,339/3,340); null means 5.1% to 7.0%.
  AMPBench-MT does not depend on the window (96.6% at 0.1%, 96.8% at 11%). BATTLE-AMP is 77.5% at 0.1% and 99.97% from 1%: the
  stored ug/ml on molar-native rows is DBAASP's own activity field and our mass differs from the implied mass by a median 0.097%.
  AMPBench-MT: 2,488 species strings, 1,317 resolve, 991 canonical species, 314 reached by more than one string (326 strings merged).
  The six earlier artefacts and the paper_structure table are unchanged. Not pushed.

## 2026-12-21 - uniform run: section-1 labels, sibling-id query, gate
- uniform_bound_match.py revised (17eea98, then artefact 13cc9dc): rows labelled as section 1d/1e name them; GRAMPA contributes two
  rows (raw DBAASP.data and grampa.csv), the Antimicrobial-Peptides corpus two (all rows, DBAASP-only); rates never rounded to 100.0%
  when not total (BATTLE-AMP 3,339/3,340 is 99.97%).
- Sibling-id query: of the (id, species) pairs pure-bound under id keying, left the class under sequence keying: EC-SA 18 of 741
  (18 with a sibling id carrying an exact value), raw DBAASP.data 351 of 4,939 (320 exact, 351 any value kind), grampa.csv 305 of 4,662
  (279 exact, 305 any); none left without a sibling carrying a value kind.
- figure_citation_gate: 11 uniform-run figures added to PAPER_FIGURES (25 cited figures, 25 ok); prefreeze gate 4/4.

## 2026-12-23
- Root `LICENSE` (MIT) and README Licensing section pushed (00262fc).
- `src/validate/paper_plots.py` (9833196): two dependency-free SVG figures in `outputs/figures/paper/` with data and SHA-256 in `paper_plots.json`.
  qmap_test_targets.svg: 35,075 test labels (8,405 bound-derived, 26,670 value-derived; 56 below 0.01 uM counted, not drawn); group sizes and on-ceiling counts (3,435 and 3,326) asserted equal to `qmap_label_values.json`.
  uniform_window_sweep.svg: 7 panels x 4 windows read from `uniform_bound_match.json`; lowest observed rate 77.5% (BATTLE-AMP at +-0.1%), highest null 97.5th percentile 13.1%.
- figure_citation_gate: 14 plot figures added, plus a check that each SVG still hashes to the recorded value (39 cited figures, 39 ok); prefreeze 4/4.
- dbAMP licence re-fetched (identical bytes to 2026-11-18); DRAMP page blocked by Cloudflare (403) for curl and the in-app browser, not saved (notes/provenance.md).

## 2026-12-23 (later)
- Reconciliation of the histogram population against the audit denominators, asserted in `paper_plots.py` and recorded in `paper_plots.json`: 36,443 test labels, less 1,082 sequence_differs = 35,361 joined, less 286 no_mic_row = 35,075 plotted; the 56 labels below 0.01 uM are inside all three, so 35,019 are drawn in bars. Histogram title now says so. No cited number changed.
- `paper_plots_pdf.py`: PDF copies of both figures printed from the SVGs by headless Edge (one page, no raster objects, fonts embedded); hashes and the hash of the SVG each was printed from are in `paper_plots_pdf.json`; PDFs are timestamped so their hashes are those of the committed files. Gate: 47 cited figures, 47 ok; a changed PDF or SVG fails its entries (tested by corrupting one byte); prefreeze 4/4. harness_check caught the first version staging outside the repo; fixed (staging in `outputs/figures/paper/_stage_*`, removed after the run).

## 2026-12-24
- DRAMP general and clinical workbooks now tracked (hash-checked against the manifest), patent and the FASTA ignored; README Licensing section states it; `licensing_evidence.py` enforces it. Measured the dbAMP excerpts in tracked audit outputs (459 distinct accessions; see notes/provenance.md); not decided.
