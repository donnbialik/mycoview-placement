# Antonín et al. 2019 — tree rebuilt from the paper's data

**This is not the authors' tree.** It is reference only: placement verdicts may use it only after the full bootstrap and Bayesian runs agree with the published figure on the groups a verdict relies on (Donn, 2026-12-08). It is our rebuild, made from the specimens and GenBank numbers in the paper's Table 1, following the methods the paper describes (section 2.2) as closely as we could. Every place we could not copy the methods exactly is listed under *Deviations*. Every place our tree differs from the paper's Figure 1 is listed under *Comparison with Figure 1*, with its likely cause. Citation and licence: `sources.md`.

Why: most papers publish only a picture of the tree. If we use the same sequences and the same methods, we should get nearly the same tree. Where ours differs, either we made a mistake (fix it) or the published tree has a problem (note it).

## What the paper says it did, and what we did

| Step | Paper | Our rebuild | Same? |
|---|---|---|---|
| Sequences | ITS (ITS1F/ITS4B) and LSU (NL1/NL4); "49 pairs + 42 ITS + 12 LSU" | Every GenBank number in Table 1: 103 specimens = 45 with both, 40 ITS only, 18 LSU only | Same 103 specimens as Figure 1; counts see deviation 1 |
| Splitting ITS from LSU | not stated | ITSx 1.1.3 finds the ITS1–5.8S–ITS2 span; anything after it ≥100 bases is LSU. Where ITSx misses the LSU start, we cut at the conserved LSU start motif (see *Our errors found*) | Added step |
| Alignment | MAFFT 6 (online server) | MAFFT 7.221 `--auto` (picked L-INS-i), each gene separately | Close |
| Removing badly aligned parts | Gblocks 0.91b, less stringent (smaller final blocks, gaps allowed) | Gblocks 0.91b `-b4=5 -b5=h` | Yes |
| Combined matrix | two partitions, ITS and LSU | ITS 438 + LSU 577 = 1,015 columns, two partitions | Yes |
| Model choice (ML) | IQ-TREE `-m TEST` with FreeRate (+R) | IQ-TREE `-m TESTNEW` (includes +R): chose TPM2+I+G4 (ITS), TIM3e+I+G4 (LSU) | Close |
| ML tree | IQ-TREE 1.4.1 | IQ-TREE 1.5.3 | See deviation 3 |
| ML support | standard bootstrap, 1,000 replicates (`-b 1000`) | SH-aLRT, 1,000 replicates (cloud); standard bootstrap `-b 1000` done on the Mac Studio 2026-12-09 (`rebuild/full_run_mac/`), not yet compared with Figure 1 | Bootstrap done, comparison pending |
| Bayesian tree | MrBayes 3.0, models from jModelTest 0.1.1, 80 million generations, checked in Tracer 1.5 | MrBayes 3.2.6, GTR+I+G (LSU equal base frequencies), 80 million generations on the Mac Studio | Running (6.8 million of 80 million generations on 2026-12-10) |
| Root | Gamundia + Myxomphalia | same two; rerooted after the run | Yes (method differs, deviation 4) |

## Deviations (things we could not copy exactly)

1. **Specimen counts don't match the paper's own text.** The methods say 49 specimens have both genes, 42 ITS only and 12 LSU only. Table 1 lists 44 / 42 / 17. Several Table 1 rows put an LSU number in the ITS column or the other way round (e.g. LT854030 is listed as ITS but is an LSU sequence), and "GSU66434" must mean U66434. We sorted each sequence by what it actually contains, not by its column, and get 45 / 40 / 18. The 103 specimens are exactly the 103 tips in Figure 1.
2. **MAFFT 7.221 instead of MAFFT 6 online.** The old online server is gone. `--auto` is what the online server does by default.
3. **IQ-TREE 1.5.3 (cloud run) and 1.6.7.2 (Mac Studio full run) instead of 1.4.1.** 1.4.1 is not available as a ready package (bioconda starts at 1.5.x), and the 1.5.x builds will not start on current macOS (they need a system C++ library macOS no longer ships), so the Mac uses the oldest 1.x build that runs. Model names are the same; small differences in the search are possible. MAFFT 7.221, Gblocks 0.91b, MrBayes 3.2.6 and ITSx 1.1.3 on the Mac are the same versions as the cloud run.
4. **Root set after the run.** IQ-TREE 1.5.3 crashes when given two outgroup names (`-o`), so the tree was built unrooted and rooted on Gamundia + Myxomphalia afterwards (DendroPy). Rooting does not change which groups are found.
5. **Support numbers.** Only SH-aLRT (a fast test) so far. These are not on the same scale as the paper's bootstrap numbers; the matching bootstrap run is planned for the Mac Studio.
6. **MrBayes 3.2.6 instead of 3.0, and no jModelTest.** We used GTR+I+G for both genes. The paper text we have does not say which models jModelTest picked.

## Our errors found (and fixed) by comparing with Figure 1

- **Gerronema sp. TU 112037 (JQ657793):** ITSx did not find where the LSU starts in this record, so about 620 bases of LSU were put into the ITS alignment. Fixed in `scripts/published/antonin2019_build_matrix.py`: when ITSx finds no LSU, we cut at the conserved LSU start motif GACCTCAAATC (LSU begins 3 bases before it, matching where ITSx puts it in EU883594 and U66434). After the fix this specimen counts as "both genes", and the tree was re-run (the files here are the corrected run). The fix moved one group into agreement with the figure (H. trichoderma + H. cf. scabripes + G. viridilucens); the Gerronema differences below remained.

## Comparison with Figure 1

`rebuild/figure1_comparison.json` lists all 46 groups drawn in Figure 1 (read by eye from the figure, with its posterior probability / bootstrap labels) and whether each is in our tree. The check was recorded in a Claude Science kernel run (`scripts/published/antonin2019_compare_figure1.py`). **30 of 46 groups match.**

**Everything the paper's conclusions rest on is reproduced:** Clitocybula in the narrow sense (SH-aLRT 96), Hydropus marginellus/fuliginarius as its sister (85.5), Leucoinocybe (87.5, with taniae + flavoaurantia at 98.4), Lignomphalia (100), Trogia (99.6), Megacollybia (99.5) with the same internal groups, Porotheleum (100), C. atrialba among Gerronema/Trogia, and the three subgroups inside the C. lacerata aggregate (91–94).

The 16 differences, grouped, with the likely cause:

| # | Figure 1 shows | Our tree shows | Likely cause |
|---|---|---|---|
| 1 | M. olida and Lignomphalia inside the "hydropoid clade" (unlabelled), next to a H. trichoderma group (0.71/87) | M. olida pairs with Hemimycena gracilis (87); Lignomphalia sits just outside the hydropoid core (weak, 31–49) | **Method sensitivity, not clearly anyone's error.** These are distant, long-branch taxa; M. olida and Lignomphalia have ITS only, and ITS can't be aligned well between such different genera. Figure support is moderate (BS 87) or missing. Bayesian and bootstrap runs will tell whether this holds. |
| 2 | C. sulcata, then C. sp. KA12-0435 + C. lenta (0.76/76) | C. sulcata + C. lenta (90), KA12-0435 just outside them (87.5) | **Unclear.** C. sulcata is a very long branch; both arrangements have moderate support. Doesn't change the genus. |
| 3 | C. sp. Halling 4598 + C. sp. CORT 5690 together at the base of Clitocybula s.s.; the rest of Clitocybula s.s. at 0.73/95 | Halling 4598 inside the C. lacerata aggregate (78.8), CORT 5690 next to it | **Likely the figure.** Both have LSU only. Halling 4598's LSU differs from the lacerata LSUs by 4–6 of ~610 bases but from CORT 5690 by 7, so the data put Halling 4598 nearer lacerata. (Breaks 4 figure groups: this one, "lacerata agg." as a group, "rest of Clitocybula s.s." and the -/83 group.) |
| 4 | C. sp. TENN 60306 + C. aff. lacerata GRSM 77072 (North American, ITS only) with the lacerata aggregate (-/83) | With the C. oculus group (81.2) | **Unclear; conflicting support on both sides.** Raw ITS differences slightly favour ours (68 vs 72–77 differences to oculus vs lacerata). The bootstrap run will show which is stronger. (Also breaks the figure's familia + oculus group, 0.86/-.) |
| 5 | Gerronema (incl. C. atrialba) as one group (0.87/88), sister to Megacollybia (0.85/85); Trogia outside | Trogia nested in Gerronema next to G. nemorale + G. subclavatum (88.1); Megacollybia next to G. strombodes + G. sp. TU 112037 (94.7) | **Unclear; conflicting support on both sides.** Most of these have ITS only, and Gblocks keeps only 438 ITS columns across these genera. The figure may show the Bayesian tree, while ours is ML. J. Cooper's unpublished 2026 tree also puts Megacollybia and Trogia inside Gerronema. Main question for the full runs. (Breaks 6 figure groups.) |
| 6 | Porotheleum sister to Trogia + Gerronema + Megacollybia (0.77/65) | Position unresolved (support 0) | **Weak in both.** No conflict worth acting on. |

Two figure groups show as "found, support 0" in ours: C. familia BRNM 736053 + PRM 921866 (figure 0.84/84) and M. marginata + M. sp. BRNM 747514 (figure -/94). Their sequences are identical or nearly so, and SH-aLRT gives 0 to zero-length branches. That isn't a disagreement.

Other things that look odd but **agree with the paper's text**: C. lacerata and European "C. abundans" are intermixed (the paper treats them as one aggregate); M. rodmanii doesn't separate from M. subfurfuracea (support 34.9; ITS can't split them); M. platyphylla isn't one group because M. marginata and PRM 920937 (LSU only) sit next to it.

## Programs used (please credit)

- ITSx 1.1.3 (Bengtsson-Palme et al. 2013) with HMMER 3
- MAFFT 7.221 (Katoh & Standley 2013)
- Gblocks 0.91b (Castresana 2000; Talavera & Castresana 2007)
- IQ-TREE 1.5.3 (Nguyen et al. 2015), ModelFinder (Kalyaanamoorthy et al. 2017), SH-aLRT (Guindon et al. 2010)
- MrBayes 3.2.6 (Ronquist et al. 2012), for the Mac Studio run
- DendroPy (Sukumaran & Holder 2010), Biopython (Cock et al. 2009)
- GenBank / NCBI E-utilities for the sequences

## Files

`rebuild/`: `rows_used.tsv` (which sequence went where), `its/lsu .fasta/.aln/.aln.gb`, `concat.phy`, `partitions.nex`, `ml.*` (ML search), `support_shalrt.treefile` (ML tree with SH-aLRT; `.rooted.nwk` rooted), `group_check.json`, `figure1_comparison.json`, `mrbayes_input.nex`.

`rebuild/full_run_mac/`: the Mac Studio full run, copied from `~/tmp/antonin2019-full` on 2026-12-10 so it is not kept only on one computer. `ml.*` (ML search, IQ-TREE 1.6.7.2), `boot.contree` (consensus of 1,000 standard bootstraps; the tree to compare with Figure 1), `boot.treefile`, `boot.iqtree`, `boot.boottrees.gz` (all 1,000 bootstrap trees), `boot.log.gz`, `versions.txt` (every program version and why), `launch.sh` (the command). MrBayes output will be added here when its run ends.

## Re-running

`scripts/published/run_antonin2019.sh <workdir> fast` (ML + SH-aLRT, about 1 hour on 4 cores) or `... full` (1,000 standard bootstraps + MrBayes 80 million generations; many hours, for the Mac Studio).
