# Methods (rules 0.1.0, draft)

This page is written for people learning the process as much as for reviewers.
Every result records the rules version, reference-set version and program versions.

## Identity

Default: MycoBLAST-style adjusted identity (Stephen Russell, Mycota Lab), checked
against Josh Walker's adjusted-identity package on a shared set of sequence pairs.

- Homopolymer length differences are not counted.
- Ambiguity codes that share a base count as a match; N is left out.
- A run of gaps counts as one difference.
- Only the overlap is scored.

Always shown beside it: raw identity (identical columns / overlap columns),
coverage, and counts of substitutions, homopolymer indels and other indels.

Options, off by default: `platform="sanger"` (no homopolymer forgiveness),
`indel_cost="length"` (every gapped base counts), `hp_max_len`.

**Known gap (0.1.0):** default output does not yet match adjusted-identity on most
test pairs (see `tests/test_identity_compat.py`). Until it does, the adjusted figure
is labeled "draft".

## Placement, delimitation, benchmark

To be written in Phase 2 (EPA-ng + gappa on curated per-genus trees; ASAP and mPTP;
leave-one-out benchmark).

## Software (versions pinned in docker/)

| Program | Version | Use |
| --- | --- | --- |
| IQ-TREE | 3.1.4 | reference trees |
| MAFFT | to pin | alignment |
| ITSx, trimAl, EPA-ng, gappa, ASAP, mPTP, BLAST+ | to pin | see spec |
