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

## Placement and species boundaries

Run by `scripts/place_clitocybula_queries.py`; explained for learners, with the first
results, in `reference-data/clitocybula/placement/README.md`.

1. Fit the query into the reference alignment with MAFFT `--addfragments --keeplength
   --adjustdirection`, then keep trimAl's columns (column map re-derived and checked).
2. Re-fit the tree's model (TPM2uf+I+R3) with RAxML-NG `--evaluate`, and place the query
   with EPA-ng. Report the best branch's likelihood weight ratio, how many branches hold 95%
   of the weight, EDPL (gappa), pendant length, and the smallest supported clade
   (SH-aLRT ≥ 80, UFBoot ≥ 95) holding all of them. Pendant length > 0.2 is flagged as
   "fits nowhere well" (provisional).
3. Graft the best placement onto the tree (gappa `examine graft`) and run mPTP (ML,
   multi-rate, minimum branch length from `--minbr_auto`) on the *Clitocybula* part of the
   tree. Neighbours are removed for this step, because one tip per species breaks mPTP's
   model; *Clitocybula* groups are the same with or without them.
4. ASAP (Jukes-Cantor distances, default settings) on the *Clitocybula* sequences plus the
   query. The best-scoring grouping decides; the second best is shown.
5. Adjusted identity to every reference, shown with provenance; not used to decide until
   the benchmark calibrates the genus's range.
6. Leaning, following the spec's verdict table: Same as a species (both methods group it
   with exactly one documented species), Same as provisional, Sister but distinct (both keep
   it alone), Not *Clitocybula*, or Unresolved with the reason.

Leave-one-out (benchmark) so far: 23 hand-picked references hidden and placed back, all
returned to their own group with both methods. The full benchmark is still to be built.

## Software (versions pinned in docker/)

| Program | Version | Use |
| --- | --- | --- |
| IQ-TREE | 3.1.4 | reference trees, with ModelFinder (Kalyaanamoorthy et al. 2017), UFBoot2 (Hoang et al. 2018) and SH-aLRT (Guindon et al. 2010); Wong et al. 2026 |
| MAFFT | 7.526 | alignment, L-INS-i (Katoh & Standley 2013) |
| ITSx | 1.1.3 | ITS extraction (Bengtsson-Palme et al. 2013), with HMMER 3.4 |
| trimAl | 1.5.1 | alignment trimming (Capella-Gutiérrez et al. 2009) |
| edlib | 1.3.9 | identity alignment (Šošić & Šikić 2017) |
| adjusted-identity | 0.2.11 (tests only) | reference for identity parity (Walker 2025) |
| RAxML-NG | 2.0.4 | model parameters for placement (Kozlov et al. 2019) |
| EPA-ng | 0.3.8 | placement (Barbera et al. 2019) |
| gappa | 0.9.0 | grafting, EDPL (Czech et al. 2020) |
| mPTP | 0.2.4 | species boundaries from the tree (Kapli et al. 2017); placement + PTP as in EPA-PTP (Zhang et al. 2013) |
| ASAP | command-line C source, iTaxoTools ASAPy commit 7cd38ba | species boundaries from distances (Puillandre et al. 2021); includes BIONJ (Gascuel 1997) |
| BLAST+ | to pin | see spec |
