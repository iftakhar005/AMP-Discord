# For the second paper (cross-database conflicts): strain pooling as a source of species-level conflicts

Recorded 2026-12-13 on the user's instruction. **Not measured.** It belongs with the conflict work, not with the
bound-substitution paper.

**Observation.** A cross-database conflict cell is keyed on (sequence, class, matched organism at species level).
Two records can name different strains of one species and report different outcomes for each (DRAMP02348: MIC=128
for strain 97-4 against MIC>128 for strain 99-1). Pooled to the species they look like a contradiction; they are two
measurements on two organisms. The laundering check first read 12 of its 36 equal-value cells as "relation dropped"
and the strain comparison showed otherwise.

**What exists.** `src/validate/laundering_check.py` has `strain_of` / `strain_rel` (digit-bearing designations in the
organism string: same / different / unknown) and applies them to the 36 literal-equal cells only. Strict cut: 24 of 393
(6.1%); strict and same article 20 (5.1%); same strain and same article 11 (2.8%).

**What does not exist.** The share of ALL 393 Type A cells (and of the other cell classes) whose two sides name
different strains, unknown strains, or the same strain; the share of species-level conflicts that vanish when the
cell is refined to strain; and how the answer depends on how a strain is parsed (a digit-token heuristic is a
heuristic: `ATCC 25923` and `25923` agree, `K799` and `Z61` do not, a bare `clinical isolate` is unknown).

**How to measure when the time comes.** One population (the ref-3 C6 cells), one denominator (393, then per class),
one join key (cell id), a strain relation for every positive/negative record pair, and a permutation null that
shuffles strain labels among cells of the same species. Report the unknown share as its own category.
