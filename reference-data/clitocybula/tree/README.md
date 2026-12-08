# Clitocybula reference tree (pilot, 2026-12-06)

This is the tree that new sequences will be placed on. It is built from `../refset.tsv`
by `scripts/build_tree.py --genus clitocybula`. This page explains each step in plain language,
so that someone learning the process can follow it and check it.

**In one line:** 303 ITS sequences, aligned with MAFFT, trimmed with trimAl, tree built
with IQ-TREE. The tree is rooted on the *Megacollybia rodmanii* holotype (EU623761.1).
Everything we call *Clitocybula* or *Hydropus* forms one group in it, with strong support
(SH-aLRT 99.9, UFBoot 100).

## What is in the tree

| Role (in `tips.tsv`) | Tips | What it means |
| --- | --- | --- |
| `ingroup` | 270 | *Clitocybula* rows from the reference set. These can count as *Clitocybula* evidence (only if their provenance allows; see `../README.md`). |
| `neighbour_not_clitocybula` | 32 | Kept in the tree as neighbours, but **never** counted as *Clitocybula*. See below. |
| `outgroup` | 1 | *Megacollybia rodmanii* holotype EU623761.1, the root. |

Why keep neighbours at all? A placement tool can only put a new sequence on a branch
that exists. If the tree held only *Clitocybula*, a *Gerronema* or *Hydropus* sample
would be pushed onto the nearest *Clitocybula* branch, and might be wrongly called
*Clitocybula*. With neighbours in the tree, it lands with its real relatives.

The 32 neighbours:

- **13 *Gerronema* and *Trogia* sequences** (`../neighbour_lineages.tsv`), chosen from
  Table 1 of Na et al. 2024, one or two per species. There were 14, but *G. strombodes*
  EU623639.1 was dropped because 2.1% of its bases are ambiguous. Donn Bialik decided on
  2026-12-06 to keep these in the tree.
- **6 *C. dusenii*-group sequences** (KY559325, KY559333, MT259791, KY242508, KY462642,
  UDB03869121). Donn Bialik decided they are not *Clitocybula* but belong in the
  *Gerronema*/*Trogia* clade. The tree agrees: they sit among *Gerronema* species (SH-aLRT 90.6, UFBoot 93).
- **4 Asian "Clitocybula sp." sequences** (OQ147048, PP789880, UDB024521, MN102433;
  UNITE SH0934649). These land on the *Gerronema* side. Donn Bialik confirmed it.
- **9 *Clitocybula* sp. 'FL01' and 'GA01' sequences.** They group with *Hydropus fuliginarius*,
  the type species of *Hydropus* (root test: SH-aLRT 94.8, UFBoot 97), so they are *Hydropus*.
  Donn Bialik confirmed it.

Each decision and its reason is in `../outside_clitocybula.tsv`. The one row left out
entirely is in `../tree_exclusions.tsv`: iNat 101267044. It is only about 63% identical
to everything else, and the GenBank record it cites calls it *Porotheleaceae* sp.

## How it was built, step by step

### 1. Cut out the same stretch of DNA from every sequence (ITSx)

Sequences in GenBank start and stop in different places. Some include a little of the
genes on either side of ITS (SSU and LSU), some stop short. ITSx finds where ITS1, 5.8S
and ITS2 begin and end, so we compare like with like.

*Settings:* fungi profiles (`-t F`), and partial regions accepted if at least 50 bp long
(`--partial 50`). We keep the stretch from the start of ITS1 to the end of ITS2.

### 2. Drop sequences that are too short or too uncertain

The spec says: drop a sequence if it covers less than 80% of the region, or if more than
1% of its bases are ambiguous (N, R, Y and so on). The region's length is the median
length of the complete ITS sequences, which is 606 bases.

27 rows were dropped:
- 18 where ITSx could not find both ITS1 and ITS2. These are mostly short Nanopore or Sanger reads that cover only one spacer.
- 5 that cover 66–80% of the region.
- 4 with too many ambiguous bases (1.2–13.4%).

`tree_input_log.tsv` lists every row with what happened to it and why.

### 3. One sequence per specimen

Some specimens were sequenced more than once (clones, Nanopore variants A/B, a GenBank
and an iNat copy). Counting them twice would make one collection look like two. We keep
the one with the strongest provenance, then the longest. 10 rows were collapsed this way.
Identical sequences from *different* specimens are all kept: they are separate evidence.

### 4. Line up the sequences (MAFFT)

An alignment puts the bases that share an origin in the same column, adding gaps where one
sequence has extra bases. We use MAFFT's L-INS-i method (`--localpair --maxiterate 1000`).
It is slower than the default but more accurate for a few hundred sequences of a variable
region like ITS. Result: 966 columns.

### 5. Remove columns that are mostly gaps (trimAl)

ITS has stretches where sequences differ so much in length that the alignment is
guesswork. trimAl's `-gappyout` setting removes columns that are mostly gaps. It decides
from the gap pattern of this alignment, not from a fixed cut-off. Result: 584 of 966
columns kept. Of those, 336 vary in a way that helps group sequences
("parsimony-informative").

*How this can mislead:* trimming throws away some real differences between close
species, so very recent splits may look less certain than they are.

### 6. Build the tree (IQ-TREE)

IQ-TREE finds the tree under which the observed alignment is most probable (maximum likelihood).

- **Model of DNA change:** ModelFinder compared models and chose **TPM2u+F+I+R3** by BIC.
  In plain terms: some kinds of base change happen more often than others, about 29% of
  sites never change, and the rest change at three different speeds.
- **Support on each branch,** 1,000 replicates each:
  - **SH-aLRT** is a quick test of whether the branch is better than the alternatives next to it.
  - **UFBoot** is the share of resampled alignments that recover the branch.
  - The spec treats a branch as supported at **SH-aLRT ≥ 80 and UFBoot ≥ 95**. 54 of the
    300 branches pass. Most unsupported branches are inside species, where ITS barely varies.
    That is expected and is why placement weight and species delimitation are also used.
- **Seed** 20261206, so the run can be repeated.

### 7. Root it

A tree from IQ-TREE has no top or bottom until you say which branch is the oldest.
We put the root on the branch to *Megacollybia rodmanii* holotype EU623761.1, as Donn Bialik decided
on 2026-12-05. This matches the literature: *Megacollybia*, *Gerronema* and *Trogia* form one lineage,
and *Clitocybula*, *Hydropus* and *Leucoinocybe* form another (Na et al. 2024; Vizzini et al. 2022).

## Root test (`../tree-roottest/`)

The same build was run with all three outgroup candidates included: *M. rodmanii*,
*M. platyphylla* and *Hydropus fuliginarius*.

- Rooting on either *Megacollybia* gives the same *Clitocybula* + *Hydropus* group:
  280 tips, SH-aLRT 99.5, UFBoot 100. So the root choice within *Megacollybia* does not change the ingroup.
- *H. fuliginarius* falls *inside* that group, next to 'FL01'/'GA01'. It cannot serve as
  the outgroup for *Clitocybula*. This is also how we learned that 'FL01'/'GA01' are *Hydropus*.
- **Without** the *Gerronema*/*Trogia* neighbours, the base of the tree changed between
  runs. The *C. dusenii* group sat next to *Megacollybia* in one run and next to
  *Clitocybula* in another, with weak support either way. Adding the neighbours fixed this.

## What is still weak

- The split right at the root, between the *Gerronema*/*Trogia* side and the
  *Clitocybula*/*Hydropus* side, is poorly measured (42.4/53). With a single outgroup tip
  this is expected. It does not affect the *Clitocybula* + *Hydropus* group (99.9/100).
- Three UNITE-only sequences (UDB03869418, UDB03869426, UDB03869428) are the first branch
  inside the *Clitocybula* + *Hydropus* group, outside both the main *Clitocybula* clade and
  *Hydropus* (100/100 among themselves). They are still labelled `ingroup`. A curator should look at them.
- "*C. flavoaurantia*" (= *Leucoinocybe taniae*, Antonín et al. 2019) is still labelled
  `ingroup`. It forms a group with three UNITE sequences and *Clitocybula* sp. KA12-0435
  (69.8/92). Curator item 1 in `../README.md`.
- This is an ITS-only tree. The spec's multi-locus backbone (LSU, RPB2, TEF1) is not built yet.

## Files

| File | What it is |
| --- | --- |
| `tree.treefile` | The tree (Newick), tips named by accession, support as `SH-aLRT/UFBoot` |
| `tree.named.treefile` | The same tree with readable tips: `name|accession|provenance`, prefixed `OUTGROUP_` or `NOT_CLITOCYBULA_`. Open it in FigTree or iTOL. |
| `tree.contree` | UFBoot consensus tree |
| `tree.iqtree`, `tree.log` | IQ-TREE's full report and log (model comparison, parameters) |
| `tips.tsv` | Every tip: accession, name, provenance, specimen, role and why |
| `tree_input_log.tsv` | Every input row: kept, dropped, excluded or collapsed, and why |
| `its.fasta` | ITS regions cut out by ITSx (input to MAFFT) |
| `alignment.fasta`, `alignment.trimmed.fasta` | Before and after trimming |
| `build_info.json` | Counts, model, seed and program versions |
| `build.log` | Every command that was run, with its output |

Rebuild (needs ITSx, MAFFT, trimAl and IQ-TREE on PATH, e.g. from bioconda):

    python scripts/build_tree.py --genus clitocybula --threads 4
    python scripts/build_tree.py --genus clitocybula --threads 4 --out reference-data/clitocybula/tree-roottest \
        --outgroup genbank:EU623761.1 --outgroup genbank:EU623712.1 --outgroup genbank:OP643427.1

MAFFT run on several threads may not give a byte-identical alignment every time. The
groups described here held across the runs we made.

The checks quoted on this page were recorded in Claude Science (run `run_bvk01xk910pp897pnnwn5g659g`).

## Credits

| Program | Version | Used for | Cite |
| --- | --- | --- | --- |
| ITSx | 1.1.3 | cutting out ITS1/5.8S/ITS2 | Bengtsson-Palme J. et al. 2013, *Methods Ecol. Evol.* 4:914–919 |
| HMMER | 3.4 | used inside ITSx | Eddy S.R. 2011, *PLoS Comput. Biol.* 7:e1002195 |
| MAFFT | 7.526 | alignment (L-INS-i) | Katoh K. & Standley D.M. 2013, *Mol. Biol. Evol.* 30:772–780; Katoh K. et al. 2005, *Nucleic Acids Res.* 33:511–518 |
| trimAl | 1.5.1 | trimming (`-gappyout`) | Capella-Gutiérrez S., Silla-Martínez J.M., Gabaldón T. 2009, *Bioinformatics* 25:1972–1973 |
| IQ-TREE | 3.1.4 | tree inference | Wong T.K.F. et al. 2026, IQ-TREE 3, *Mol. Biol. Evol.* msag117, [doi:10.1093/molbev/msag117](https://doi.org/10.1093/molbev/msag117) |
| ModelFinder | in IQ-TREE | model choice | Kalyaanamoorthy S. et al. 2017, *Nat. Methods* 14:587–589 |
| UFBoot2 | in IQ-TREE | branch support | Hoang D.T. et al. 2018, *Mol. Biol. Evol.* 35:518–522 |
| SH-aLRT | in IQ-TREE | branch support | Guindon S. et al. 2010, *Syst. Biol.* 59:307–321 |
| Bioconda | — | program packages | Grüning B. et al. 2018, *Nat. Methods* 15:475–476 |

Taxonomy and neighbour choice:
- Na Q., Zeng H., Hu Y., Ding H., Ke B., Zeng Z., Liu C., Cheng X., Ge Y. 2024.
  Morphological and phylogenetic analyses reveal five new species of Porotheleaceae
  (Agaricales, Basidiomycota) from China. *MycoKeys* 105,
  [doi:10.3897/mycokeys.105.118826](https://doi.org/10.3897/mycokeys.105.118826).
  This is the source of the *Gerronema*/*Trogia* accessions, and of the finding that
  *Gerronema* sits beside *Megacollybia* and *Trogia*.
- Antonín V. et al. 2019, *Fungal Biology* 123:431–447. Vizzini A. et al. 2022, *Mycological Progress*.
  Hughes K.W. et al. 2007 (*Megacollybia*). Full references are in `../README.md`.

Data: GenBank sequences from NCBI E-utilities (Sayers et al., *Nucleic Acids Res.*), fetched
2026-12-06, with a SHA-256 check of each sequence. iNaturalist and UNITE as credited in `../README.md`.
