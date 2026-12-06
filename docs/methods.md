# Methods (rules 0.3.0, draft)

This page is written for people learning the process as much as for reviewers.
Every result records the rules version, reference-set version and program versions.

## Identity

Default: MycoBLAST-style adjusted identity (Stephen Russell, Mycota Lab), computed by
our own code and identical to Josh Walker's adjusted-identity 0.2.11 on our shared test
set (21 Ramaria pairs plus 300 random variants, checked for the default and four options). How each rules 0.1 difference was
found and closed: `docs/identity-parity.md`.

1. Align with edlib (unit-cost edit distance), two-pass semi-global, as adjusted-identity does.
2. Score only the overlap; terminal overhangs are not differences.
3. Same base, or an ambiguity code sharing a base with the other symbol (N included), is a match.
4. Adjacent non-matching columns form one variant range.
5. Bases that only lengthen the neighbouring repeat (homopolymer or two-base repeat) are
   peeled off and not counted. This includes a substitution between two homopolymers of
   its two bases (`CC|T` vs `C|TT`), which MycoBLAST reads as two repeat-length shifts.
   Results label these ranges `repeat_boundary` and report what the identity would be
   if they were counted (see below).
6. What remains counts: one edit per differing base plus one per length difference.
7. Identity = 1 − edits / scored positions.

Always shown beside it: raw identity (identical columns / overlap columns), coverage,
substituted bases, indel events, repeat-length differences forgiven, substitutions
between repeats forgiven with the identity they would give if counted
(`identity_boundary_counted`), and every variant range with a plain-language note on
how it was scored.

Options, off by default: `platform="sanger"` (no repeat forgiveness), `indel_cost="length"`
(every gapped base counts), `repeat_motif_max` (1 = homopolymers only), `ambiguity`,
`n_policy="ignore"`, `aligner="affine"`, `hp_max_len`, `count_boundary_substitutions`
(a substitution between two repeats counts as one difference instead of being forgiven;
added in rules 0.3.0 at Donn Bialik's request so learners can see when a match depends
on that forgiveness).

Deliberate differences from adjusted-identity (inputs it would mishandle and off-by-default
options only) are listed in `docs/identity-parity.md`.

## Reference trees

Built by `scripts/build_clitocybula_tree.py`. Each step is explained for learners in
`reference-data/clitocybula/tree/README.md`.

1. Cut out ITS1 + 5.8S + ITS2 with ITSx (fungal profiles, partial regions of at least 50 bp accepted).
2. Drop sequences that cover less than 80% of the region (the median complete ITS length) or
   have more than 1% ambiguous bases.
3. Keep one sequence per specimen: strongest provenance first, then the longest.
4. Leave out rows in `tree_exclusions.tsv`. Mark rows in `outside_clitocybula.tsv`, and
   neighbour genera from `neighbour_lineages.tsv`, as "not *Clitocybula*": they stay in the
   tree so that look-alike samples have somewhere to land, but never count as support.
5. Align with MAFFT L-INS-i, trim with trimAl `-gappyout`, and infer the tree with IQ-TREE
   (ModelFinder by BIC, 1,000 SH-aLRT and 1,000 UFBoot replicates, fixed seed).
6. Root on the named outgroup (*Clitocybula*: *Megacollybia rodmanii* holotype EU623761.1).
   A root test is built with every outgroup candidate included.

## Placement, delimitation, benchmark

To be written in Phase 2 (EPA-ng + gappa on curated per-genus trees; ASAP and mPTP;
leave-one-out benchmark).

## Software (versions pinned in docker/)

| Program | Version | Use |
| --- | --- | --- |
| IQ-TREE | 3.1.4 | reference trees, with ModelFinder (Kalyaanamoorthy et al. 2017), UFBoot2 (Hoang et al. 2018) and SH-aLRT (Guindon et al. 2010); Wong et al. 2026 |
| MAFFT | 7.526 | alignment, L-INS-i (Katoh & Standley 2013) |
| ITSx | 1.1.3 | ITS extraction (Bengtsson-Palme et al. 2013), with HMMER 3.4 |
| trimAl | 1.5.1 | alignment trimming (Capella-Gutiérrez et al. 2009) |
| edlib | 1.3.9 | identity alignment (Šošić & Šikić 2017) |
| adjusted-identity | 0.2.11 (tests only) | reference for identity parity (Walker 2025) |
| EPA-ng, gappa, ASAP, mPTP, BLAST+ | to pin | see spec |
