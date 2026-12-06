# Identity parity with adjusted-identity (rules 0.2.0)

**Result:** with default settings, `mycoview_placement.identity` now gives exactly the
same edits, scored positions and identity as Josh Walker's
[adjusted-identity](https://github.com/joshuaowalker/adjusted-identity) 0.2.11 on all
21 Ramaria test pairs (rules 0.1 agreed on 2). It also agrees on 300 seeded random
variants of those sequences, for the default and for each of the four options that
have an adjusted-identity equivalent (1,500 comparisons, `tests/test_identity_compat.py`).

We did this by implementing the same published method ourselves, not by calling the
package, so every step can be shown and explained to learners.

## What caused each difference

Rules 0.1 scored 0.15 to 1.35 points **lower** than adjusted-identity on 19 pairs.
`scripts/identity_parity_causes.py` splits each pair's gap into the alignment and
each scoring rule (applied one after another in the order below, so a cause's size
depends a little on the order; the counts in brackets are the variant ranges it
changed). The analysis was first run and recorded with the Claude Science tools; the
full numbers are in `identity_parity_causes.tsv`.

| Cause | What adjusted-identity does that rules 0.1 did not | Mean effect (range), points | Ranges |
| --- | --- | --- | --- |
| Boundary substitutions forgiven | A substitution sitting between two homopolymers of its two bases (`CC|T` vs `C|TT`) is read as two homopolymer length shifts and not counted at all, in the numerator or the denominator. | +0.36 (0 to +0.75) | 46 |
| Substitution runs peeled | In a run of adjacent substitutions, bases that extend the repeat next to the run are peeled off first, so fewer substitutions count and the run contributes fewer positions. | +0.14 (0 to +0.63) | 18 |
| Substitution + gap scored once | A substitution touching a gap forms one "variant range"; the two sides' remaining bases are compared once (substitutions plus one indel event) instead of column by column. | +0.06 (−0.14 to +0.28) | 37 |
| Dinucleotide repeats forgiven | Length differences in two-base repeats (`ATAT` vs `ATATAT`) are forgiven like homopolymers. Rules 0.1 only handled homopolymers. | +0.02 (0 to +0.14) | 3 |
| N counts as a match | N overlaps every base, so a column with N counts as a match and stays in the denominator. Rules 0.1 left N columns out. | +0.003 (0 to +0.013) | 6 |
| Alignment | Unit-cost edit-distance alignment (edlib, two-pass semi-global) instead of our affine-gap Biopython alignment. Unit cost does not prefer one long gap over several short ones, so the two place some gaps differently. | −0.06 (−0.27 to +0.28) | |

The homopolymer-gap rule itself (rules 0.1 forgave a gap whose base matched a flanking
base in either sequence; adjusted-identity reads context from matching columns only)
made no difference on these pairs.

### Per pair

| Pair | Rules 0.1 | adjusted-identity | Gap | Main causes (points) |
| --- | ---: | ---: | ---: | --- |
| PNW09-CO01 | 94.18% | 95.27% | +1.08 | substitution runs peeled +0.63 (3); boundary substitutions forgiven +0.46 (3); substitution+gap ranges scored once +0.15 (1); alignment -0.15 |
| PNW09-QUE08 | 91.64% | 92.98% | +1.34 | boundary substitutions forgiven +0.75 (4); alignment +0.28; substitution runs peeled +0.15 (1); substitution+gap ranges scored once +0.15 (1); N as match +0.01 (1) |
| PNW09-AZ02 | 93.52% | 93.96% | +0.45 | substitution runs peeled +0.15 (1); substitution+gap ranges scored once +0.15 (1); boundary substitutions forgiven +0.15 (1); alignment -0.01 |
| PNW09-PNW10 | 92.93% | 93.52% | +0.59 | boundary substitutions forgiven +0.45 (3); alignment -0.16; substitution runs peeled +0.15 (1); substitution+gap ranges scored once +0.15 (3) |
| PNW09-QUERY | 92.88% | 93.49% | +0.61 | boundary substitutions forgiven +0.46 (3); alignment -0.17; substitution runs peeled +0.16 (1); substitution+gap ranges scored once +0.15 (3) |
| PNW09-Ramaria | 100.00% | 100.00% | +0.00 | none (already equal) |
| CO01-QUE08 | 93.31% | 93.90% | +0.58 | substitution+gap ranges scored once +0.28 (2); boundary substitutions forgiven +0.28 (1); substitution runs peeled +0.14 (1); alignment -0.12; N as match +0.01 (1) |
| CO01-AZ02 | 94.61% | 94.91% | +0.30 | substitution runs peeled +0.28 (2); dinucleotide repeats forgiven +0.14 (1); substitution+gap ranges scored once -0.14 (3); boundary substitutions forgiven +0.14 (1); alignment -0.12 |
| CO01-PNW10 | 93.50% | 93.79% | +0.29 | boundary substitutions forgiven +0.28 (2); dinucleotide repeats forgiven +0.14 (1); alignment -0.13 |
| CO01-QUERY | 93.63% | 93.92% | +0.29 | boundary substitutions forgiven +0.28 (2); dinucleotide repeats forgiven +0.14 (1); alignment -0.13 |
| CO01-Ramaria | 94.45% | 95.32% | +0.86 | substitution runs peeled +0.58 (3); boundary substitutions forgiven +0.43 (3); substitution+gap ranges scored once -0.14 (1) |
| QUE08-AZ02 | 95.56% | 96.27% | +0.72 | boundary substitutions forgiven +0.43 (2); substitution runs peeled +0.14 (1); substitution+gap ranges scored once +0.14 (1); N as match +0.01 (1) |
| QUE08-PNW10 | 94.84% | 95.55% | +0.71 | boundary substitutions forgiven +0.56 (3); substitution+gap ranges scored once +0.14 (1); N as match +0.01 (1) |
| QUE08-QUERY | 94.88% | 95.61% | +0.73 | boundary substitutions forgiven +0.57 (3); substitution+gap ranges scored once +0.14 (1); N as match +0.01 (1) |
| QUE08-Ramaria | 91.65% | 92.78% | +1.13 | boundary substitutions forgiven +0.69 (4); alignment +0.15; substitution runs peeled +0.14 (1); substitution+gap ranges scored once +0.14 (1); N as match +0.01 (1) |
| AZ02-PNW10 | 98.66% | 98.95% | +0.29 | boundary substitutions forgiven +0.29 (2) |
| AZ02-QUERY | 98.79% | 99.09% | +0.30 | boundary substitutions forgiven +0.30 (2) |
| AZ02-Ramaria | 93.06% | 93.21% | +0.15 | substitution runs peeled +0.14 (1); boundary substitutions forgiven +0.14 (1); alignment -0.13 |
| PNW10-QUERY | 99.85% | 99.85% | +0.00 | none (already equal) |
| PNW10-Ramaria | 92.75% | 93.03% | +0.28 | boundary substitutions forgiven +0.40 (3); alignment -0.26; substitution runs peeled +0.14 (1) |
| QUERY-Ramaria | 92.48% | 92.78% | +0.30 | boundary substitutions forgiven +0.42 (3); alignment -0.27; substitution runs peeled +0.14 (1) |

## What we do deliberately differently

Default output must match adjusted-identity, so these touch only inputs adjusted-identity
would mishandle, or options that are off by default.

1. **Input clean-up.** We upper-case, remove whitespace and read U as T before aligning.
   adjusted-identity aligns case-sensitively, so a lower-case copy of the same sequence
   scores 0%. Upper-case DNA input (all of our data) gives identical results.
2. **Repeat forgiveness off (`platform="sanger"` or `homopolymer=False`).** We still
   compare the two sides of a variant range base by base. adjusted-identity with
   `normalize_homopolymers=False` counts any non-empty range as one edit, so two
   adjacent substitutions would count once.
3. **Options with no adjusted-identity equivalent:** `n_policy="ignore"` (rules 0.1's
   treatment of N), `aligner="affine"` (rules 0.1's alignment, which keeps an insertion as
   one gap), `hp_max_len` (forgive homopolymer differences only in runs up to a length).
   adjusted-identity's `hp_normalize_min_length` and `end_skip_distance` are not yet
   offered.

## Worth a curator's attention

The largest cause, forgiving boundary substitutions, is a real methodological choice
in adjusted-identity, not a bug: when a C↔T change sits between a C run and a T run,
the two sequences can be explained either by one substitution or by two homopolymer
length shifts, and adjusted-identity picks the explanation with zero edits. For
Nanopore reads, where homopolymer lengths are unreliable, that is defensible; for
Sanger data it can hide real substitutions.

Since rules 0.3.0 every result labels these ranges `repeat_boundary`, counts them in
`boundary_substitutions_forgiven`, and gives `identity_boundary_counted`, the identity if
they were counted. The option `count_boundary_substitutions=True` counts them outright.
It is off by default, so the default still matches adjusted-identity. On the 21 Ramaria
pairs, counting them lowers identity by 0.36 points on average (at most 0.75), from the
same 46 ranges as in the cause table above.

## Credits

- Method: MycoBLAST adjusted identity, Stephen Russell and Mycota Lab.
- Reference implementation: adjusted-identity 0.2.11, Josh Walker (BSD 2-Clause).
- Alignment: edlib 1.3.9 (Šošić M, Šikić M. 2017. Edlib: a C/C++ library for fast,
  exact sequence alignment using edit distance. *Bioinformatics* 33:1394–1395).
