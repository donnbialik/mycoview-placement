# Antonín et al. 2019 — tree rebuilt from the paper's data

**This is not the authors' tree.** It is our rebuild, made from the specimens and GenBank numbers in the paper's Table 1, following the methods the paper describes (section 2.2) as closely as we could. Every place we could not copy the methods exactly is listed under *Deviations*. Citation and licence: `sources.md`.

Why: most papers publish only a picture of the tree. If we use the same sequences and the same methods, we should get nearly the same tree. Where ours differs, either we made a mistake (fix it) or the published tree has a problem (note it).

## What the paper says it did, and what we did

| Step | Paper | Our rebuild | Same? |
|---|---|---|---|
| Sequences | ITS (ITS1F/ITS4B) and LSU (NL1/NL4); "49 pairs + 42 ITS + 12 LSU" | Every GenBank number in Table 1: 103 specimens = 44 with both, 41 ITS only, 18 LSU only | See deviation 1 |
| Splitting ITS from LSU | not stated | ITSx 1.1.3 finds the ITS1–5.8S–ITS2 span; anything after it ≥100 bases is LSU | Added step |
| Alignment | MAFFT 6 (online server) | MAFFT 7.221 `--auto` (picked L-INS-i), each gene separately | Close |
| Removing badly aligned parts | Gblocks 0.91b, less stringent (smaller final blocks, gaps allowed) | Gblocks 0.91b `-b4=5 -b5=h` | Yes |
| Combined matrix | two partitions, ITS and LSU | ITS 432 + LSU 577 = 1,009 columns, two partitions | Yes |
| Model choice (ML) | IQ-TREE `-m TEST` with FreeRate (+R) | IQ-TREE `-m TESTNEW` (includes +R): chose TPM2u+I+G4 (ITS), TIM3e+I+G4 (LSU) | Close |
| ML tree | IQ-TREE 1.4.1 | IQ-TREE 1.5.3 | See deviation 3 |
| ML support | standard bootstrap, 1,000 replicates (`-b 1000`) | so far SH-aLRT, 1,000 replicates; full `-b 1000` running on the Mac Studio | Pending |
| Bayesian tree | MrBayes 3.0, models from jModelTest 0.1.1, 80 million generations, checked in Tracer 1.5 | MrBayes 3.2.6, GTR+I+G (LSU equal base frequencies), 80 million generations on the Mac Studio | Pending |
| Root | Gamundia + Myxomphalia | same two; rerooted after the run | Yes (method differs, deviation 4) |

## Deviations (things we could not copy exactly)

1. **Specimen counts don't match the paper's own text.** The methods say 49 specimens have both genes, 42 ITS only and 12 LSU only. Table 1 lists 44 / 42 / 17. Several Table 1 rows put an LSU number in the ITS column or the other way round (e.g. LT854030 is listed as ITS but is an LSU sequence), and "GSU66434" must mean U66434. We sorted each sequence by what it actually contains, not by its column. With that sorting we get 44 / 41 / 18.
2. **MAFFT 7.221 instead of MAFFT 6 online.** The old online server is gone. `--auto` is what the online server does by default.
3. **IQ-TREE 1.5.3 instead of 1.4.1.** 1.4.1 is not available as a ready package (bioconda starts at 1.5.x). Model names are the same; small differences in the search are possible.
4. **Root set after the run.** IQ-TREE 1.5.3 crashes when given two outgroup names (`-o`), so the tree was built unrooted and rooted on Gamundia + Myxomphalia afterwards (dendropy). Rooting does not change which groups are found.
5. **Support numbers.** Only SH-aLRT (a fast test) so far. These are not the same scale as the paper's bootstrap numbers; the matching bootstrap run is on the Mac Studio.
6. **MrBayes 3.2.6 instead of 3.0, and no jModelTest.** We used the general GTR+I+G model for both genes, the most common jModelTest result for ITS/LSU. Exact models picked by the authors are not stated in the paper text we have.

## Results so far (ML tree with SH-aLRT support)

Files: `rebuild/support_shalrt.treefile` (unrooted), `rebuild/support_shalrt.rooted.nwk` (rooted), `rebuild/group_check.json`. The group check was recorded in a Claude Science kernel run.

| Group the paper names | Found in our tree? | Support (SH-aLRT) |
|---|---|---|
| Clitocybula in the narrow sense (lacerata, abundans, familia, oculus and the unnamed Clitocybula sp.) | Yes, 27 specimens | 92.2 |
| Megacollybia | Yes, 33 specimens | 98.6 |
| Leucoinocybe (lenta, taniae, flavoaurantia, sulcata) | Yes, 7 | 95.7 |
| Lignomphalia (C. lignicola) | Yes, 2 | 99.6 |
| C. taniae inside C. flavoaurantia | Yes, 5 | 98.5 |
| Trogia | Yes, 7 | 99.7 |
| C. atrialba with Gerronema/Trogia, not Clitocybula | Yes | — |

Places where our tree is unclear or looks different from what the paper's text says:

- **C. lacerata and European "C. abundans" are mixed together**, not two separate groups. The paper treats them as one aggregate, so this agrees with its text.
- **M. rodmanii vs M. subfurfuracea:** M. rodmanii forms a group only with support 6.7 (essentially none). This matches our earlier finding that ITS cannot separate them.
- **M. platyphylla is not one group:** M. marginata sits inside it.
- **Hydropus falls in two places** (H. marginellus + H. fuliginarius near Clitocybula; H. scabripes/trichoderma near the root).
- **Gerronema is split up;** G. strombodes sits next to Megacollybia.

Clade-by-clade comparison with the paper's Figure 1 is still to do (we need an image of the figure). Each difference will be listed with its likely cause.

## Programs used (please credit)

- ITSx 1.1.3 (Bengtsson-Palme et al. 2013) with HMMER 3
- MAFFT 7.221 (Katoh & Standley 2013)
- Gblocks 0.91b (Castresana 2000; Talavera & Castresana 2007)
- IQ-TREE 1.5.3 (Nguyen et al. 2015), ModelFinder (Kalyaanamoorthy et al. 2017), SH-aLRT (Guindon et al. 2010)
- MrBayes 3.2.6 (Ronquist et al. 2012)
- DendroPy (Sukumaran & Holder 2010), Biopython (Cock et al. 2009)
- GenBank / NCBI E-utilities for the sequences

## Re-running

`scripts/published/run_antonin2019.sh <workdir> fast` (SH-aLRT/UFBoot, minutes to an hour) or `... full` (1,000 standard bootstraps + MrBayes 80 million generations; many hours, run on the Mac Studio).
