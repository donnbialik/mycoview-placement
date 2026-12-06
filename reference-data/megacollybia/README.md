# Megacollybia reference set (genus 2)

Megacollybia is the second genus, chosen by Donn Bialik on 2026-12-06. It is the first genus
built entirely by the general command, with no Megacollybia-specific code:

    PATH=/opt/mm/envs/phylo/bin:$PATH python scripts/add_genus.py --genus megacollybia \
        --asap /opt/asap-src/asap --threads 4

`add_genus.py` runs, in order: pack the raw downloads, build the reference set, set provenance
by rule, choose neighbours, build the tree, and run the benchmark twice (first without
calibration, then with the calibration the first pass produced). Settings live in
`genus.json`; every key is explained in `src/mycoview_placement/genus.py`.

## Decisions made by Claude, waiting for Donn's review

| Decision | What was chosen | Why |
| --- | --- | --- |
| Outgroup (root) | *Clitocybula lacerata* neotype MK713541.1 | In the Clitocybula tree, Megacollybia sits next to Clitocybula, so the type of the neighbouring genus is a natural root. |
| Neighbours | 22: one documented sequence for each of 8 *Clitocybula* species, plus the 14 *Gerronema*/*Trogia* sequences already used for Clitocybula | Chosen by rule (`scripts/make_neighbours.py`): type first, then published, then vouchered expert, then unvouchered expert; longest ITS breaks ties. They are kept in the tree as labelled "not Megacollybia" and never count as support. |
| Experts | Identifiers not on the confirmed list count as "not yet confirmed" | Donn confirmed 8 experts for Clitocybula (`reference-data/confirmed_experts.tsv`). New names here: N. Psurtseva (5 records), Alan Rockefeller, Alden Dirks, Keith N. Egger, M. Ghobad-Nejhad, L. Jaegers, Jessica Williams, Madison Mycological Society, one iNat user. Their records stay "unknown" until Donn adds them. |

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

`tree/`: 380 sequences after the same filters as Clitocybula (34 dropped as partial or with
too many unreadable bases, 69 collapsed as the same specimen). Best model HKY+F+G4.
**The ultrafast bootstrap did not settle within 1,000 rounds** (`ufboot_converged: false` in
`tree/build_info.json`). A longer run was tried and stopped after 1,030 rounds because the
settling measure was getting worse, not better (0.98 down to 0.94). The likely reason is
many near-identical *M. rodmanii* sequences, which can be arranged in many equally good ways.
Support values inside a species should not be trusted; support for the species groups
themselves is what the verdicts use. `build_tree.py --ufboot-max N` allows a longer run.

## Benchmark (leave one out, calibrated pass)

150 tests: 129 documented Megacollybia sequences and 21 neighbours.

| Verdict | Count | Right | Wrong |
| --- | --- | --- | --- |
| Same as a described species | 73 | 73 | 0 |
| Not Megacollybia | 14 | 14 | 0 |
| Unresolved | 63 | (no call) | |

Calibration (`benchmark/calibration.json`): identity range >= 99.53%, pendant cut-off 0.34.

Compared with Clitocybula (range >= 98.6%), Megacollybia species are much closer in ITS.
The lowest identity within a species (96.9%) is below the highest between species (99.4%),
so no single number separates them perfectly; 99.53% was the best single cut-off (98.1% of
pairs sorted correctly).

### Why 63 came back unresolved

| Species | Unresolved | Main reason |
| --- | --- | --- |
| *M. rodmanii* | 38 of 38 | Records filed as *M. subfurfuracea* (16 with no independent evidence, from GenBank and iNat) and one TENN record filed as *M. platyphylla* (DQ249275.1) are 99.8–100% identical to documented *M. rodmanii*. The tool will not say "Same as" while another species name sits inside the range. |
| *M. marginata* | 8 of 18 | A Chinese record filed as "*M. platyphylla*" (QB287293.1) is 100% identical to documented *M. marginata*; one is below the range. |
| *M. subfurfuracea* | 5 of 5 | Undocumented "*M. rodmanii*" records are 100% identical. Documented *rodmanii* vs documented *subfurfuracea* is at most 99.4%, just under the range. |
| *M. platyphylla* | 3 of 30 | Two below the range, one with no documented reference left after leaving it out. |
| *M. fusca* | 2 of 2 | Only 2 sequences exist; with one left out, its group is *M. texensis* at 97.7%. |
| Neighbours | 7 of 21 | Each *Clitocybula* species has one neighbour sequence, so leaving it out leaves nothing of that species; it lands between Megacollybia and the neighbours, which is the honest answer. |

The rodmanii result is the big one, and the cause is mostly *M. subfurfuracea*, not
*M. platyphylla*. The two species are barely separable by ITS: on the trimmed ITS region,
documented records of the two are at most 99.4% identical, just under the range, and on the
full sequences the published *subfurfuracea* vouchers (TFB12095, NY REH8897) reach 99.8%
to a documented *rodmanii*. Whether the undocumented "*subfurfuracea*" records are really
*rodmanii*, or whether ITS simply can't tell these two apart, is a curator question for
Donn. Only one North American "*platyphylla*" record (DQ249275.1) is involved; *M.
platyphylla* is European (Hughes et al. 2007, *Megacollybia* (Agaricales), Reports of the
Tottori Mycological Institute 45: 1–57).

## Genus-finding test

`examples/find_genus_demo/`: 10 sequences that are not in either tree (5 Clitocybula,
4 Megacollybia, 1 Gerronema) went through `scripts/find_genus.py`. The screen sent each to
the right tree. The Porotheleaceae sequence filed as Clitocybula (iNat 101267044, 66%
to everything) was correctly reported as "no tree for this group yet". Final verdicts:
Same as for fusca, clitocyboidea, texensis, lacerata and flavoaurantia; "Not Megacollybia"
for the Gerronema; unresolved for the short abundans ITS2 read, a partial lacerata, and the
rodmanii-like *Megacollybia* sp. (same subfurfuracea problem as above).

## Programs

Same as Clitocybula (see `tree/build_info.json`, `benchmark/run_info.json`): ITSx 1.1.3,
HMMER, MAFFT 7.526 (L-INS-i, now with one-thread refinement so the alignment is repeatable),
trimAl 1.5.1, IQ-TREE 3.1.4 (ModelFinder, UFBoot, SH-aLRT), RAxML-NG 2.0.4, EPA-ng 0.3.8,
gappa 0.9.0, mPTP 0.2.4, ASAP; identity by this project's adjusted-identity rules 0.3.0.
