# Panaeolus reference set (genus 4, first multi-locus genus)

Started 2026-12-14 at Donn Bialik's request: "look for all available loci, not just ITS". Scott
Ostuni will validate the tree. Two trees are kept:

- `tree/`: the **ITS reference tree** that the placement tool uses for verdicts (same pipeline as
  the other genera).
- `multilocus/`: a **six-locus tree** (ITS, LSU, SSU, tef1, rpb1, rpb2), with specimens joined across
  loci by voucher. It is for curators and reviewers: it shows where ITS alone may mislead, and
  tests the root and the genus limits. Verdicts do not use it.

    python scripts/add_genus.py --genus panaeolus --from refset --provenance-date 2026-12-14
    python scripts/build_tree.py --genus panaeolus --threads 1
    python scripts/build_multilocus.py --genus panaeolus --step all --threads 4

## Standing rule: follow Pietro Voto's names

Donn Bialik chose this on 2026-12-14 (by card): "Voto's names (with Scott's 2025 paper)".
Names follow Voto & Angelini 2024 (Table 1 maps every GenBank name the authors checked to its
current name) and Ostuni, Voto et al. 2025. Subgenera follow He et al. 2026. This works like the
Justo rule for *Pluteus*.

| Choice | What was done | Follows |
| --- | --- | --- |
| Names, record by record | `name_corrections.tsv` (280 rows): every record in Voto & Angelini 2024 Table 1 gets the paper's name (`reference-data/published_tables/voto2024_panaeolus.tsv`, all 197 rows) | Voto & Angelini 2024 |
| Names, by rule | `name_rules.tsv`: *P. campanulatus* and *P. sphinctrinus* become *P. papilionaceus*; *P. subbalteatus* and *P. pumilus* become *P. cinctulus*; *Panaeolina foenisecii* becomes *P. foenisecii*; *Crucispora rhombisperma* becomes *P. rhombispermus*; *Galeropsis desertorum* and *Gastrocybe iberica* become *P. desertorum*; *Galeropsis bispora* becomes *P. plantaginiformis* | Voto & Angelini 2024; Ostuni et al. 2025; Malysheva et al. 2019 |
| Names for records GenBank still files as "sp." | Taken from the sequence tables of He et al. 2026 and Cheng & Bau 2026 (`published_tables/he2026_panaeolus.tsv`, `chengbau2026_panaeolus.tsv`), **only** for records filed under a placeholder name, and **not** when the name is one Voto never keeps. Example: Cheng & Bau's Chinese "*P. rickenii*" has the same ITS as *P. subfirmus*, and Voto renames every GenBank "rickenii". Those records stay "Panaeolus sp." and are listed in `curator_questions.tsv` | Voto first; newer papers fill gaps |
| Names not decided | *P. retirugis*, *P. rickenii*, *P. bisporus*, *P. cambodginiensis* and *P. castaneifolius* are sunk record by record or in more than one direction, so there is no blanket rule. Records Voto did not list keep their filed name | Voto & Angelini 2024 |
| Root (ITS tree) | *Staktophyllus guttulatus* (= *P. guttulatus*): KU725993, KU725994 (holotype of var. *merrisianoi*), LC458688, PP447495, plus the 18 records in `outside_panaeolus.tsv` marked `root=yes` | *Staktophyllus* is the sister genus in Galeropsidaceae (He et al. 2026); Voto & Angelini 2024 rooted on *P. guttulatus* |
| Root (multi-locus tree) | *Bolbitius* and *Conocybe* (Bolbitiaceae), the outgroups of Cheng & Bau 2026; *Staktophyllus* stays in as a test of the genus limits | Cheng & Bau 2026 |
| Identical copies | Records with the same name and identical ITS share one tip | Donn's Pluteus rule (2026-12-08), for genera with more than 1,000 records |
| Experts | Scott Ostuni, Pietro Voto and Ewald Gerhardt (the 1996 monograph) were added to the identifier registry as experts and genus specialists for *Panaeolus*, status "pending review" | Their Panaeolus papers |

## What went in

| Source | Records |
| --- | --- |
| GenBank, all loci up to 12 kb: `(Panaeolus OR Galeropsis OR Crucispora)[Organism]` plus *Panaeolopsis*, *Staktophyllus* and *Anellaria*, fetched 2026-12-14 03:55 UTC | About 3,300 records; 885 hold ITS. 1,802 are genome scaffolds of one *P. cyanescens* strain and are not used. NCBI "*Galeropsis monodonta*" is a sea slug with the same genus name, so it is excluded |
| Bolbitiaceae outgroups (multi-locus only) | 22 records (*Bolbitius*, *Conocybe*) |
| iNaturalist, taxa 118262 (*Panaeolus*) and 374641 (*Crucispora*), DNA Barcode fields | ITS 571, LSU 17, TEF1 6, RPB2 2, RPB1 1, SSU 1. 269 ITS records were the same specimen as a GenBank record and were merged into it |
| UNITE 10.2 species hypotheses (taxon 126796) | 29 groups; 160 members not already in GenBank |

The result is `refset.tsv`, 1,368 rows. Provenance by rule: 27 type material, 244 published,
30 named by an expert with a voucher, 17 named by an expert without one, 24 named by a genus
specialist without a voucher, 345 name taken from the sequence, and 681 unknown. iNaturalist
logins and coordinates are left out of the committed data.

## ITS reference tree (`tree/`)

Built on Donn's Mac Studio, finished 2026-12-14 08:54 UTC. That took 4.5 h on one core, because
the Mac was busy with the *Pluteus* benchmark.

- 1,368 records went in:
  - 129 were dropped by the filters (shorter than 80% of the median ITS length of 567 bases, or more than 1% ambiguous bases).
  - 2 were excluded (`tree_exclusions.tsv`: UNITE copies of *Staktophyllus* records already in).
  - 332 identical copies of the same name share a tip (`tree/identical_copies.tsv`).
  - The result is **866 tips**.
- Alignment: MAFFT L-INS-i, 1,612 columns. trimAl gappyout kept 689.
- Tree: IQ-TREE 3.1.4, with TIM2+F+R4 chosen by ModelFinder (BIC), plus 1,000 UFBoot and 1,000 SH-aLRT.
  - UFBoot **did not converge** within 1,000 iterations (the same happened with Clitocybula's root test). Treat the support values as estimates.
  - Of 818 internal branches, 134 have UFBoot >= 95, and 94 have both UFBoot >= 95 and SH-aLRT >= 80.
  - ITS varies little inside *Panaeolus*, so most branches are short.
- Root: the *Staktophyllus* records separate cleanly from *Panaeolus*. The ingroup has 844 tips and UFBoot 99.
- Inside *Panaeolus*, the first split puts 27 tips apart from the other 817:
  - the *Galeropsis polytrichoides* group (California and Idaho FUNDIS records, 'polytrichoides-CA01/CA02');
  - *Panaeolopsis* sp. MW183929;
  - two "*P. fimbriatus*" records;
  - two long-branch "*P. antillarum*" records.
  The multi-locus tree (below) suggests this group is not *Panaeolus* at all.
- Long terminal branches (substitutions per site), probably poor reads, contamination or a different genus. They are left in and flagged for curators:
  - MZ781515 "*Panaeolus* sp." 0.91
  - iNat 4402713 "*Crucispora naucorioides*" 0.65
  - PV491905 "*P. antillarum*" 0.35
  - PV299260 0.29
  - AY194534 "*P. desertorum*" 0.29
  - PV299258 0.20
  - PV595915 "*P. antillarum*" 0.18

## Multi-locus tree (`multilocus/`)

`scripts/build_multilocus.py` (new for this genus) works in these steps:

1. **Split loci.** ITSx splits the ribosomal records into ITS, SSU and LSU. tef1, rpb1 and rpb2 are used whole.
2. **Join specimens.** Records are joined into specimens by voucher or culture number, or when they share a row in a published sequence table (Voto 2024, He 2026, Cheng & Bau 2026).
3. **Keep** the specimens that have at least two loci.
4. **Align** each locus: MAFFT L-INS-i, then trimAl gappyout.
5. **Drop bad pieces.** A piece is dropped if its median p-distance to the rest of its locus is above 0.4, which means it is not aligned to homologous sites. Example: two LSU D7-D8 pieces (DQ071763, DQ071765) from a part of LSU that no other record covers.
6. **Build trees.**
   - IQ-TREE per locus.
   - One partitioned concatenated tree (ModelFinder with MERGE; 1,000 UFBoot and 1,000 SH-aLRT).
   - Gene and site concordance factors (gCF, sCF) on every branch.

   High bootstrap with low gCF means only some loci support a branch.

Built 2026-12-14 10:46 UTC in the Claude Code cloud sandbox (4 threads, 1 h for the
concatenated tree). The Mac Studio was saturated, and this build replaces the first Mac build, which
ran before the p-distance filter (see `build_info.json`).

- 1,222 specimens were found across all loci. **247** have at least two loci, or are outgroups:
  - 237 have ITS, 227 LSU, 65 SSU, 92 tef1, 46 rpb1 and 66 rpb2;
  - by number of loci: 143 have two, 21 three, 32 four, 20 five and 25 all six;
  - 101 ingroup specimens have at least one protein-coding locus;
  - 58 names; 273 joins come from published tables.
- Trimmed alignment lengths: ITS 670, LSU 1,341, SSU 1,733, tef1 990, rpb1 1,052 and rpb2 775 (6,561 sites).
  ModelFinder kept all six partitions separate: GTR+F+I+G4 (ITS), HKY+F+I+R2 (LSU), TN+F+R3 (SSU),
  GTR+I+R3 (tef1), TNe+G4 (rpb1) and TIM2+R3 (rpb2).
- UFBoot did **not** converge in 1,000 iterations, so read the support values as estimates. Support below is written as
  SH-aLRT / UFBoot / gCF, then sCF.
- **Root and genus limits.** Rooted on *Bolbitius* + *Conocybe*:
  - *Staktophyllus* + *Panaeolus* together form one clade (100 / 100 / gCF 33). This agrees with He et al. 2026.
  - *Staktophyllus* (14 specimens) includes the "*Panaeolus* sp. 'IN01'" and TENN 071849 records
    (98.5 / 100 / 100). That supports `outside_panaeolus.tsv`.
  - *Panaeolus* without *Staktophyllus* has 219 specimens (96.4 / 93 / gCF 0). Its two main branches are:
    - the *P. papilionaceus* group with *P. desertorum* (74 specimens, 99.7 / 100, sCF 63);
    - the rest (145 specimens), which is weakly supported as one group (34.9 / 62).
- **The *Galeropsis polytrichoides* group is outside both genera.** The group is *G. polytrichoides*,
  'polytrichoides-CA02', iNat 27207063, *Panaeolopsis* sp. MW183929, and AY194534 "*P. desertorum*".
  It is sister to *Staktophyllus* + *Panaeolus*:
  - with AY194534: 84.6 / 99, gCF 50, sCF 38;
  - without AY194534: 98 / 100, sCF 68;
  - the *G. polytrichoides* core: 98.8 / 100 / gCF 100, sCF 97.
  These specimens have only ITS and LSU, plus tef1 or rpb2 for two of them. Their gene trees are few and the gCF on the branch that places them is low,
  so this is a strong lead, not a settled result. If it holds, these records are a separate genus next to
  Galeropsidaceae, not *Panaeolus*. It is the first question for Scott Ostuni (`curator_questions.tsv`). In the ITS
  reference tree they are still tips inside the genus, as the first group to split off.
- **Concordance.** Median gCF over all branches is 17 and median sCF is 30. Most branches inside *Panaeolus* are
  supported by the concatenation but by few single-locus trees. That is expected when most specimens have two or three
  loci; tef1 and rpb2 carry most of the signal. The per-locus trees are in `loci/`.

## Benchmark (`benchmark/`)

Leave-one-out over the ITS reference tree, run 5 on the Mac Studio on 2026-12-14 (7 jobs, rules 0.12.0,
commit 2dad37f, tree sha 3d681e3b). There were 237 tests: 219 documented *Panaeolus* records and 18
neighbours. Calibrated pass: **198 right, 2 wrong, 37 unresolved**.

- "Same as" a described species: 114 of 114 right (95% CI 96.7-100%).
- "Same as" from the six-locus tree (rules 0.12.0, below): 17 of 17 right (95% CI 81.6-100%). All 17 were
  "Unresolved" in run 4: *P. acuminatus* 6, *cinctulus* 6, *semiovatus* 3, *fraxinophilus* 2.
- "Same as a group ITS can't split": 50 of 52 right.
- "Not *Panaeolus*": 17 of 17 right.
- Learned cut-offs: pendant length 0.33 and identity range >= 99.65% (99.66% in runs 1-3).
- **The 2 wrong answers are both held-out types of species with a single documented record**: the
  *P. axfordii* type MN482689 and the *P. texensis* type PZ617386. With the type held out no documented
  record of the species is left, so the benchmark expects "Unresolved", but the group answer still names
  the species because the curator group lists it. That is knowledge from the held-out record leaking into
  the test, not a wrong name: the answer contains the true species. A user's query never meets this case,
  because every group member has a documented record in the tree. They are counted as wrong anyway.

| run | rules | tests | right | wrong | unresolved | what changed |
|---|---|---|---|---|---|---|
| 1 | 0.9.0 | 239 | 106 | 0 | 133 | first run |
| 3 | 0.10.0 | 238 | 141 | 0 | 97 | 3 look-alike groups ("A or B"); OQ846030 provenance unknown; JF908515 renamed |
| 4 | 0.11.0* | 237 | 181 | 2 | 54 | 18 records in `doubtful_names.tsv`; *P. cyanescens* joins the bisporus group; JF908514 provenance unknown; group wording |
| 5 | 0.12.0 | 237 | 198 | 2 | 37 | six-locus tree names Unresolved queries in the 8 species it separates; no test got worse |

\* Run 4 was labelled 0.11.0 on this branch before main's PR 43 took that number; its changes are part of 0.12.0.

Run 2 (an intermediate check) is not kept.

### Why 54 were still unresolved after run 4 (37 after run 5)

The 97 left after run 3 were sorted by cause:
- **Misnamed reference records** (fixable): 18 records whose ITS sits inside the range of documented
  records of another species and of no documented record of their own name. Most are undocumented GenBank,
  UNITE or iNat records. They are listed in `doubtful_names.tsv` (rule in `scripts/find_doubtful_names.py`),
  keep their names, but are no longer counted as rivals. A verdict that skips one names it. The list was made
  with run 3's identity range (99.66%). Run 4 moved the range to 99.65%; at that range two borderline records
  swap (MN894012 would join, inat:237300137 would leave). The list is kept as the benchmark used it, until
  Scott has reviewed it.
- **Species with too few references**: names with only sequence-derived records (P. variabilicolor,
  P. pallidus, P. nigrescens, P. grandis, P. cylindrosporus) or a single documented record.
- **Identical ITS between documented species**: the look-alike groups below, plus pairs a curator has to
  judge, such as the Italian *P. acuminatus* / *P. fimicola* / *P. foenisecii* records and ON129348
  "*P. rickenii*". These stay "Unresolved" or "A or B". The tool does not force a single name.

### Look-alike groups (`genus.json` `inseparable_pairs`)

When mPTP and ASAP group a query with documented records and every species within the identity range
belongs to one curator group, the tool answers "Same as A or B or C (a group ITS can't split)". No
species is merged: each record keeps its own name. The groups come from pairwise adjusted identity among
the documented records (both species of a pair reach >= 99.66% of each other in both directions):

- *P. papilionaceus*, *P. parvisporus*, *P. retirugis*, *P. xiaolanii*
- *P. axfordii*, *P. bisporus*, *P. chlorocystis*, *P. cyanescens* (cyanescens added in run 4)
- *P. alcis*, *P. ranwuensis*, *P. texensis*

In run 3 the last two groups changed no answer. Two things blocked them: the held-out records are also 100%
identical to one *P. cyanescens* record, or within range of undocumented records filed under other names.
Run 4 adds *P. cyanescens* to the bisporus group. Only 2 of its 8 documented records reach that group, so
most *P. cyanescens* queries still get a single name. The undocumented records are in `doubtful_names.tsv`.
All three groups are pending Scott Ostuni's review.

Two mislabelled records were fixed while measuring this, both with ITS identical to *P. semiovatus*:
JF908515 (filed *P. antillarum*; Cheng & Bau 2026 treat it as *P. semiovatus*, `name_corrections.tsv`)
and OQ846030 (filed *P. papilionaceus*; provenance set to unknown, `provenance_corrections.tsv`).
JF908514 (*P. fimicola*, kept by Voto) has the same problem. Its provenance was set to unknown in run 4,
pending Scott's answer to the curator question.

## Six-locus reading (`multilocus/benchmark/`, exploratory)

`scripts/place_multilocus.py` places a specimen that has loci besides ITS on the six-locus tree:
- Each locus is added to its alignment with MAFFT `--add --keeplength`.
- IQ-TREE 3 searches for the specimen's position with the reference tree as a constraint, under the tree's
  partition models.
- The reading is the smallest clade with SH-aLRT >= 80 that holds a documented specimen.

`scripts/benchmark_multilocus.py` tests the reading leave-one-out on the 154 documented specimens that have
at least one locus besides ITS. The run was on the Mac Studio on 2026-12-14, at commit df6b7ba.

| specimens | right | group | wrong |
|---|---|---|---|
| all 154 | 105 | 20 | 29 |
| named species with tef1, rpb1 or rpb2 (61) | 42 | 10 | 9 |
| named species with ITS, LSU or SSU only (72) | 51 | 9 | 12 |
| placeholder names ("sp. MH-2024a" etc., 21) | 12 | 1 | 8 |
| ITS verdict right (82) | 61 | 10 | 11 |
| ITS verdict unresolved (28) | 14 | 5 | 9 |

**The reading on its own is not used for verdicts.** With about 1 wrong in 5, even when protein-coding
loci are present, it would make the tool worse, not better. Rules 0.12.0 use it only in the narrow case
below ("Proposal", point 2), which tested 17 of 17 right.

Most wrong readings fall in a few places:
- The *P. papilionaceus* / *retirugis* / *xiaolanii* / *pantropicalis* complex and the placeholder
  species next to it (sp. MH-2024a, sp. MQH-2024a). The six-locus tree does not keep these apart either.
- *P. fimicola* vs *P. foenisecii*.
- *P. bambusicola* vs *P. rhombispermus*.
- Single specimens whose nearest supported clade belongs to another species.

These are worth Scott's eye: they show where the six-locus tree itself is unsettled. `results.tsv` lists
every test with the loci it had, the clade's names and SH-aLRT, and the ITS benchmark's answer for the same
record.

### Which loci help (2026-12-14, Mac, commit fdd9aab)

The same 154 specimens were placed three times on the same six-locus tree, leave-one-out, changing only
which of the held-out specimen's own loci were given (`benchmark_multilocus.py --only-loci`). Files:
`results_ITS.tsv`, `results_ITS-tef1-rpb1-rpb2.tsv`, `results.tsv` (all loci).

| specimens | ITS only | ITS + tef1/rpb1/rpb2 | all six loci |
|---|---|---|---|
| all 154 | 106 / 15 / 33 | 110 / 19 / 25 | 105 / 20 / 29 |
| with a protein-coding locus (75) | 47 / 8 / 20 | 51 / 12 / 12 | 51 / 11 / 13 |
| without one: ITS + LSU and/or SSU (79) | 59 / 7 / 13 | 59 / 7 / 13 | 54 / 9 / 16 |
| 4 loci incl. protein (24) | 17 / 2 / 5 | 20 / 1 / 3 | 18 / 2 / 4 |
| all 6 loci (20) | 10 / 3 / 7 | 10 / 7 / 3 | 11 / 5 / 4 |

(right / group / wrong). What this shows:
- **tef1, rpb1 and rpb2 help.** On the 75 specimens that have one, wrong readings fall from 20 to 12. Of
  the 20 wrong with ITS alone, 6 become a group answer that holds the right name and 2 become right; 3
  right answers become group answers; none becomes wrong.
- **LSU and SSU do not help a query.** On the 79 specimens with only ITS + LSU/SSU, adding them turns 5
  right answers into group or wrong ones and 2 group answers into wrong ones; only 1 wrong answer becomes a
  group answer. These loci change too little between Panaeolus
  species to place a specimen, so a short or partial LSU mostly adds alignment noise. They still help build
  the tree: they hold the deep branches (subgenera, Galeropsis, Staktophyllus) together.
- **Few references have protein loci.** 83 of the 154 specimens have only ITS + LSU and 20 have all six,
  so most species in the tree are tied to their neighbours by ITS alone.
- **The wrong answers that stay are mostly not fixable by more loci.** Of the 25 wrong with ITS + protein
  loci, 8 carry placeholder names ("Panaeolus sp.", "sp. MH-2024a", "sp. MQH-2024a"), most of them in the
  *papilionaceus* complex, which the six-locus tree does not split either, and 11 are the only tested
  specimen of their name, so leaving it out leaves nothing of its species on the tree (19 of the 25 are one
  or the other).

Since this run, `place_multilocus.py` places a query with ITS, tef1, rpb1 and rpb2 only (`--loci all`
restores the old behaviour); the tree itself is unchanged and still built from all six loci.

### Species the six-locus tree separates (`multilocus/species_on_tree.tsv`)

`scripts/species_on_tree.py` asks, for each name with at least 2 documented specimens, whether those
specimens form a clade of their own on each tree. Eight form a clade of their own on the six-locus tree with
SH-aLRT >= 80: *acuminatus, cinctulus, fraxinophilus, ovinus, plantaginiformis, praecox, semiovatus,
subfoenisecii*. *P. acuminatus* (97.4/98, gCF 100, sCF 100), *olivaceus* and *plantaginiformis* are separate
on the six-locus tree but share a clade on the ITS tree. *P. bisporus* goes the other way: it shares a clade
with *cyanescens* on the six-locus tree, which agrees with the look-alike group already set.

All 50 tests of these eight species were read right in all three loci runs, including the 10 whose ITS
verdict is "Unresolved". In the other direction, 51 tests were read as one of these eight species and 50
were right; the wrong one is *P. oligotrophus*, the only specimen of its name, which with itself left out
lands next to *subfoenisecii*.

### How the six-locus tree informs verdicts (point 2 adopted 2026-12-14, rules 0.12.0)

1. **Keep building from all six loci, place with ITS + protein loci** (done above).
2. **Use the tree's backbone for ITS-only queries in the eight separated species.** When the ITS verdict is
   "Unresolved" and the six-locus reading puts the query inside one of the eight species' supported clades,
   the verdict would say "Same as X (six-locus tree)", with the clade's SH-aLRT, gCF and sCF as evidence.
   Measured leave-one-out: 50 of 51 right; it would resolve 10 of the ITS benchmark's 54 unresolved tests.
   Guard for the *oligotrophus* case: only when the query's ITS is also within the calibrated range of a
   documented specimen of X. **Adopted** (owner's yes on 2026-12-14) as rules 0.12.0
   (`place_queries.py` `six_locus_verdict`); leave-one-out also hides the specimen's six-locus tip. ITS
   benchmark run 5: 17 tests named this way, 17 right, no test worse. Known limit: `species_on_tree.tsv`
   was made with every specimen in, so which species count as separated is not itself left out per test.
3. **Check look-alike groups against the six-locus tree.** A curator group is kept only where the six-locus
   tree also fails to separate its members; *P. acuminatus* vs its ITS neighbours is the first case to show
   Scott.
4. **Fetch more protein loci.** Most species have no tef1/rpb1/rpb2 reference; more of them is what would
   extend point 2 beyond eight species.

## Questions for the curator (Scott Ostuni)

`curator_questions.tsv` holds 15 questions (55 rows), each with its evidence and a recommendation:

- OR364524: refiled after the paper as *P. foenisecii*, but Voto named it *P. antillarum*.
- 'cinctulus-CA01': is it a separate species?
- Cheng & Bau's "*P. rickenii*".
- *P. bisporus* vs *P. cyanescens*.
- The *Galeropsis polytrichoides* group.
- The *Staktophyllus* records filed as *Panaeolus* sp.
- The long-branch records.
- *Galeropsis andina*, which sits next to *P. plantaginiformis*.
- Records whose ITS matches *P. semiovatus* (JF908514, JF908515, OQ846030).
- The three look-alike groups above.
- The 18 records in `doubtful_names.tsv`.
- *P. cyanescens* MT110229 / PP447484; the Italian acuminatus/fimicola/foenisecii records; ON129348 "rickenii"; the sequence-derived names close to *P. acuminatus*.

All are open.

## Credits

Six-locus reading and viewer export: MAFFT --add --keeplength (Katoh & Standley 2013); IQ-TREE 3 constrained
search (-g) with partition models (Chernomor et al. 2016) and SH-aLRT (Guindon et al. 2010); gCF (Minh et al.
2020) and sCF (Mo et al. 2022); Biopython Bio.Phylo (Cock et al. 2009; Talevich et al. 2012).

Programs:
- ITSx 1.1.3 (Bengtsson-Palme et al. 2013) with HMMER 3.4
- MAFFT 7.526 (Katoh & Standley 2013)
- trimAl 1.5 (Capella-Gutiérrez et al. 2009)
- IQ-TREE 3.1.4 (Wong et al. 2026), with:
  - ModelFinder (Kalyaanamoorthy et al. 2017)
  - partition merging (Chernomor et al. 2016)
  - UFBoot2 (Hoang et al. 2018)
  - SH-aLRT (Guindon et al. 2010)
  - gene and site concordance factors (Minh et al. 2020; likelihood sCF, Mo et al. 2022)
- DendroPy (Sukumaran & Holder 2010) for checking trees

Data: NCBI GenBank, iNaturalist, UNITE (Abarenkov et al. 2024).

Papers followed:
- Voto P, Angelini C (2024) Studies in the *Panaeolus papilionaceus* complex (Agaricales, Galeropsidaceae): two new species discovered in the Dominican Republic and Australia. *Mycological Observations* 9:1–32.
- Ostuni S, Voto P, et al. (2025) *Mycologia* 117:1057–1066. doi:10.1080/00275514.2025.2552612.
- He M-Q, et al. (2026) *IMA Fungus* 17:e167329 (six loci and 1,764 BUSCO genes; subgenera; Galeropsidaceae).
- Cheng H, Bau T (2026) *Journal of Fungi* 12:182.
- Malysheva E, et al. (2019) *Mycological Progress* 18:805–831 (*Galeropsis*).
- Gerhardt E (1996) *Bibliotheca Botanica* 147 (monograph).
- Morera G, et al. (2026) *Fungal Systematics and Evolution* 17:124 (*P. charrua*).
