# Megacollybia reference set (genus 2)

Megacollybia is the second genus, chosen by Donn Bialik on 2026-12-06. It is the first genus
built entirely by the general command, with no Megacollybia-specific code:

    PATH=/opt/mm/envs/phylo/bin:$PATH python scripts/add_genus.py --genus megacollybia \
        --asap /opt/asap-src/asap --threads 4

`add_genus.py` runs, in order: pack the raw downloads, build the reference set, set provenance
by rule, choose neighbours, build the tree, and run the benchmark twice (first without
calibration, then with the calibration the first pass produced). Settings live in
`genus.json`; every key is explained in `src/mycoview_placement/genus.py`.

## Decisions made by Claude, reviewed by Donn

| Decision | What was chosen | Why |
| --- | --- | --- |
| Outgroup (root) | *Clitocybula lacerata* neotype MK713541.1 (approved by Donn, 2026-12-08) | In the Clitocybula tree, Megacollybia sits next to Clitocybula, so the type of the neighbouring genus is a natural root. |
| Neighbours | 22 (approved by Donn, 2026-12-08): one documented sequence for each of 8 *Clitocybula* species, plus the 14 *Gerronema*/*Trogia* sequences already used for Clitocybula | Chosen by rule (`scripts/make_neighbours.py`): type first, then published, then vouchered expert, then unvouchered expert; longest ITS breaks ties. They are kept in the tree as labelled "not Megacollybia" and never count as support. |
| Experts | Donn confirmed all 7 new people on 2026-12-08: N. Psurtseva (5 records), Alan Rockefeller, Alden Dirks, Keith N. Egger, M. Ghobad-Nejhad, L. Jaegers, Jessica Williams (the identifier registry (`reference-data/identifiers/people.tsv`)) | Their records were already counted as expert by rule; confirming them changed only the note on each record, not the results. Two records name a society or an anonymous iNat user (OR785905.1, MW448576.1, both *M. rodmanii*); since 2026-12-08 they are "unknown" until Donn confirms them. |

## What went in

| Source | Records |
| --- | --- |
| GenBank (`Megacollybia[Organism]` + ITS) | 296, of which 6 are RefSeq copies folded into their GenBank twins |
| iNaturalist (taxon 63285, DNA Barcode ITS field) | 164; 37 were the same specimen as a GenBank record and were folded in |
| UNITE 10.2 species hypotheses | 11 groups; 30 members not already in GenBank |

Result: `refset.tsv`, 460 rows. Provenance by rule: 171 published, 78 name taken from the
sequence (`sequence_derived`), 15 named expert without a voucher, 7 named expert with a
voucher, 6 type material, 183 unknown. Two UNITE records carry names from outside the genus
("Steccherinum murashkinskyi", "Fungi") and stay "unknown".

The fetch time in `raw/sources_2026-12-06.json.gz` is approximate (15:30 UTC). The fetch
script is `scripts/fetch/fetch_sources.js`; it reproduces this download exactly.

## Tree

`tree/`: 376 sequences after the same filters as Clitocybula (34 dropped as partial or with
too many unreadable bases, 73 collapsed as the same specimen). Rebuilt overnight on 2026-12-08
(pending Donn's review) after the builder learned to match a voucher written two ways
("TENN59432" and "TFB11487/TENN59432", "A.Voltic 1" and "Avoltic1"): 4 more duplicates merged,
including DQ249275.1 into EU623788.1. Records that share one voucher part but disagree on
another (EU623763.1 and EU623786.1: different collector numbers, same FCME number) are left apart. Best model HKY+F+G4.
**The ultrafast bootstrap did not settle within 1,000 rounds** (`ufboot_converged: false` in
`tree/build_info.json`). A longer run was tried and stopped after 1,030 rounds because the
settling measure was getting worse, not better (0.98 down to 0.94). The likely reason is
many near-identical *M. rodmanii* sequences, which can be arranged in many equally good ways.
Support values inside a species should not be trusted; support for the species groups
themselves is what the verdicts use. `build_tree.py --ufboot-max N` allows a longer run.

## Benchmark (leave one out, calibrated pass)

145 tests: 124 documented Megacollybia sequences and 21 neighbours.

| Verdict | Count | Right | Wrong |
| --- | --- | --- | --- |
| Same as a described species | 73 | 73 | 0 |
| Same as *M. rodmanii* or *M. subfurfuracea* (a pair ITS can't split) | 39 | 39 | 0 |
| Not Megacollybia | 13 | 13 | 0 |
| Unresolved | 20 | (no call) | |

A pair verdict counts as right when the pair includes the true species: 34 *rodmanii* and
5 *subfurfuracea*.

Since 2026-12-08 a person named as identifier counts as expert only after Donn confirms them
("I would not automatically assume they are experts"). Two *rodmanii* records name a society
(OR785905.1) and an anonymous iNat user (MW448576.1) as identifier, so they are now "unknown"
and left out of the test set (150 tests before, 148 after). The tree rebuild that merged 4
duplicate specimens took the test set to 145; results otherwise held (one neighbour,
*C. fuscostriata*, moved from "Not Megacollybia" to unresolved; one *marginata* duplicate left).

Calibration (`benchmark/calibration.json`): identity range >= 99.53%, pendant cut-off 0.35.

Compared with Clitocybula (range >= 98.6%), Megacollybia species are much closer in ITS.
The lowest identity within a species (96.9%) is below the highest between species (99.4%),
so no single number separates them perfectly; 99.53% was the best single cut-off (98.1% of
pairs sorted correctly).

### Rodmanii and subfurfuracea: a pair ITS can't split

The first calibrated run had 63 unresolved, 43 of them *M. rodmanii* or *M. subfurfuracea*.
The two species are barely separable by ITS: on the trimmed ITS region, documented records
of the two are at most 99.4% identical, just under the range, and on the full sequences the
published *subfurfuracea* vouchers (TFB12095, NY REH8897) reach 99.8% to a documented
*rodmanii*. Sixteen records filed as *subfurfuracea* with no independent evidence are
99.8–100% identical to *rodmanii*.

**Donn decided (2026-12-07): treat them as a pair ITS can't split.** `genus.json` lists the
pair under `inseparable_pairs`. When every species inside the range belongs to the pair and
one of them is documented there, the verdict is "Same as *M. rodmanii* or *M.
subfurfuracea*" with the evidence, instead of Unresolved. Nothing is renamed.

That alone resolved only the 5 *subfurfuracea*. The 38 *rodmanii* were still blocked by one
record filed as *M. platyphylla*, DQ249275.1. It is the same specimen (TENN 59432) as
EU623788.1, which Hughes et al. 2007 (*Megacollybia* (Agaricales), Reports of the Tottori
Mycological Institute 45: 1–57) published as *M. rodmanii*; *M. platyphylla* is European.
**Claude corrected its name to *M. rodmanii*** in `name_corrections.tsv`; Donn confirmed it on 2026-12-08.
(The tree keeps both copies of that specimen because the two voucher strings are written
differently; the next tree build should merge them.)

### Why 20 are still unresolved

| Species | Unresolved | Main reason |
| --- | --- | --- |
| *M. marginata* | 7 of 17 | A Chinese record filed as "*M. platyphylla*" (QB287293.1) is 100% identical to documented *M. marginata*; one is below the range. |
| *M. platyphylla* | 3 of 30 | Two below the range, one with no documented reference left after leaving it out. |
| *M. fusca* | 2 of 2 | Only 2 sequences exist; with one left out, its group is *M. texensis* at 97.7%. |
| Neighbours | 8 of 21 | Each *Clitocybula* species has one neighbour sequence, so leaving it out leaves nothing of that species; it lands between Megacollybia and the neighbours, which is the honest answer. |

## Genus-finding test

`examples/find_genus_demo/`: 10 sequences that are not in either tree (5 Clitocybula,
4 Megacollybia, 1 Gerronema) went through `scripts/find_genus.py`. The screen sent each to
the right tree. The Porotheleaceae sequence filed as Clitocybula (iNat 101267044, 66%
to everything) was correctly reported as "no tree for this group yet". Final verdicts:
Same as for fusca, clitocyboidea, texensis, lacerata and flavoaurantia; "Not Megacollybia"
for the Gerronema; "*M. rodmanii* or *M. subfurfuracea*" for the rodmanii-like *Megacollybia* sp.;
unresolved for the short abundans ITS2 read and a partial lacerata.

## Programs

Same as Clitocybula (see `tree/build_info.json`, `benchmark/run_info.json`): ITSx 1.1.3,
HMMER, MAFFT 7.526 (L-INS-i, now with one-thread refinement so the alignment is repeatable),
trimAl 1.5.1, IQ-TREE 3.1.4 (ModelFinder, UFBoot, SH-aLRT), RAxML-NG 2.0.4, EPA-ng 0.3.8,
gappa 0.9.0, mPTP 0.2.4, ASAP; identity by this project's adjusted-identity rules 0.3.0.
