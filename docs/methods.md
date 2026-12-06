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

## Placement, delimitation, benchmark

To be written in Phase 2 (EPA-ng + gappa on curated per-genus trees; ASAP and mPTP;
leave-one-out benchmark).

## Software (versions pinned in docker/)

| Program | Version | Use |
| --- | --- | --- |
| IQ-TREE | 3.1.4 | reference trees |
| MAFFT | to pin | alignment |
| edlib | 1.3.9 | identity alignment (Šošić & Šikić 2017) |
| adjusted-identity | 0.2.11 (tests only) | reference for identity parity (Walker 2025) |
| ITSx, trimAl, EPA-ng, gappa, ASAP, mPTP, BLAST+ | to pin | see spec |
