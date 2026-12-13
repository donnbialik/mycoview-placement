# Pluteus reference set (genus 3)

Pluteus is the third genus, chosen by Donn Bialik on 2026-12-08. It is about 16 times the size
of Megacollybia, so it is the first genus that needed the pipeline to scale. It was built with
the general command:

    python scripts/add_genus.py --genus pluteus --from refset --provenance-date 2026-12-08
    python scripts/add_genus.py --genus pluteus --only tree --threads 3
    python scripts/add_genus.py --genus pluteus --from benchmark --threads 1 --jobs 3 --asap <asap>

The tree and benchmark ran on Donn's Mac Studio (long runs go there; decided 2026-12-08).

## Standing rule: follow Alfredo Justo

Donn Bialik (2026-12-08): "Always follow what Alfredo Justo did. He's the Pluteus expert in the
world." Every choice below says which of Justo's papers it follows, and the table after it lists
every place where the tool does something different, and why.

| Choice | What was done | Follows |
| --- | --- | --- |
| Root (outgroup) | Four *Volvopluteus* sequences, one per species: *V. gloiocephalus* HM562209.1 (LOU18247), *V. earlei* HM562204.1 (MA22816), *V. asiaticus* HM562206.1 (TNS-F-15191, the holotype collection), *V. michiganensis* HM562195.1 (Smith 32-590, the holotype collection, MICH 11761) | Justo et al. 2011, Fungal Biology 115:1–20: "ITS dataset of Pluteus: four Volvopluteus sequences". The accessions are Justo et al. 2011's own GenBank records. |
| Neighbours | *V. fibrillobrunneus* holotype PX764988.1, chosen by rule from a GenBank fetch of *Volvopluteus* (`make_neighbours.py --fetch`; type first, then published) | *Volvopluteus* is the sister genus of Pluteus (Justo et al. 2011). Other species already in the root are not repeated. |
| One tree for the whole genus | All three sections (*Pluteus*, *Hispidoderma*, *Celluloderma*) in one ITS tree | Justo et al. 2011 aligned all of Pluteus as one ITS dataset (211 sequences). Also Donn's choice by card (2026-12-08). |
| Tree model | GTR+G (genus.json `tree_model`), no model search | Justo et al. 2011 ran RAxML "under a GTR model" (RAxML adds gamma rate variation). |
| Expert | Alfredo Justo added to the identifier registry (`reference-data/identifiers/people.tsv`) | Donn, 2026-12-08. |

## Where the tool differs from Justo et al. 2011

| Difference | Justo et al. 2011 | Here | Why |
| --- | --- | --- | --- |
| Alignment | MAFFT Q-INS-i, then corrected by hand in MacClade | MAFFT `--auto` (FFT-NS-2 at this size), trimAl gappyout, no hand correction | Q-INS-i and hand correction are not practical for 4,000 sequences; trimming removes the columns that are hardest to align. |
| ML program | RAxML, 100 rapid bootstraps | IQ-TREE 3, 1,000 ultrafast bootstraps + 1,000 SH-aLRT | Same as the other genera, so verdict rules read support the same way. |
| Bayesian tree | MrBayes 3.1, 10 million generations | not run | The placement verdicts do not use a Bayesian tree for any genus. |
| Size | 211 sequences | about 4,000 tips | Every public Pluteus ITS sequence that passes the filters. |
| Identical copies | each sequence a tip | same name + identical ITS share one tip | Donn's choice (2026-12-08); copies listed in `tree/identical_copies.tsv` and named in results. |

## What went in

| Source | Records |
| --- | --- |
| GenBank (`Pluteus[Organism]` + ITS), fetched 2026-12-08 05:14 UTC | 3,706 with sequence (16 genome-project records without one dropped); 57 RefSeq copies folded into their GenBank twins |
| iNaturalist (taxon 60783, DNA Barcode ITS field) | 3,303; 901 were the same specimen as a GenBank record and were folded in |
| UNITE 10.2 species hypotheses (taxon 127614) | 420 groups; 492 members not already in GenBank |
| *Volvopluteus* GenBank fetch (root and neighbours) | 169 records, `raw/volvopluteus_genbank_2026-12-08.json.gz` |

Result: `refset.tsv`, 6,645 rows. Provenance by rule (after the expert review below): 120 type
material, 996 published, 195 named expert with a voucher, 201 named expert without one, 2,020
name taken from the sequence (`sequence_derived`), 3,113 unknown.

### Identifiers (experts)

A person named as identifier counts as an expert only after confirmation (Donn, 2026-12-08).
Donn confirmed 11 on 2026-12-08 (E. Horak, R. Lebeuf, H. Ševčíková, D. Grootmyers, H. Singer,
A. Kunik, S. Hoye Pacholek, O. Ceska, G. Fortin, P. Kroeger, E.C. Vellinga). At Donn's request
Claude looked up the others' backgrounds and added 17 who publish on fungal taxonomy or work at a
herbarium, marked "pending Donn's review" in the identifier registry (`reference-data/identifiers/people.tsv`). Three are
recorded as not experts in the identifier registry (`reference-data/identifiers/people.tsv`, level `not_expert`) (John Cook, Donn's call; the Ohio
Mushroom DNA Lab, a program; W.M. Daley, the collector, whose specimen PDD 106511 carries
J.A. Cooper's determination). Names are matched by surname as a whole word plus first initial.
42 identifiers on 64 records are still unconfirmed (mostly iNaturalist users; nine unclear
names are with Donn), so those records stay "unknown".

## Tree

Built on Donn's Mac Studio, finished 2026-12-08 12:29 UTC (6 h 16 min); files in `tree/`.

- 6,645 records in; 424 dropped by the filters (under 80% of the median ITS length of 593 bases,
  or over 1% ambiguous bases); 139 merged as duplicates of the same specimen; 2,050 identical
  copies of the same name share a tip (listed in `tree/identical_copies.tsv` and shown as
  evidence with that tip). Result: 4,037 tips.
- Alignment: MAFFT `--auto`, 1,886 columns; trimAl gappyout kept 723.
- IQ-TREE 3.1.4, GTR+F+G4 (fixed, following Justo et al. 2011), 1,000 UFBoot (converged) and
  1,000 SH-aLRT. Of 3,853 internal branches, 1,023 have UFBoot >= 95 and 703 have both
  UFBoot >= 95 and SH-aLRT >= 80. Most tips are near-identical sequences, so most branches are
  short and unsupported, as expected for ITS within species.
- Root: the four *Volvopluteus* sequences of Justo et al. 2011. *Volvopluteus* (with the
  *V. fibrillobrunneus* holotype neighbour) is separated from *Pluteus* at the root.
- Curator flag: KF937355.1 "Pluteus sp. NVE 516" sits next to *V. gloiocephalus* HM562209.1
  at the root (0.008 substitutions per site apart), so it is probably a *Volvopluteus*, not a
  *Pluteus*. Left in for now, pending review.

### Finding the genus with three genera

`scripts/find_genus.py` on 17 test sequences (the 10 earlier demo sequences plus 7 for
*Pluteus*): the 10 route as before; 6 *Pluteus* sequences route to *Pluteus*; *Volvopluteus
gloiocephalus* HM562202.1 is flagged as closest to a neighbour, not a *Pluteus*, and lands
"between *Pluteus* and its neighbours"; FJ774088.1 "*P. cervinus*" is 84% to every reference
(below the 85% floor), so the tool says it has no tree close enough. That record is a
low-quality read (dropped by the filters; 190 *P. cervinus* tips are in the tree).
Verdicts on the *Pluteus* tree are not calibrated until the benchmark finishes.

## Benchmark

Leave-one-out over 969 documented *Pluteus* records, run on the Mac Studio (19.3 h; details and
files in `benchmark/README.md`). Calibrated pass: **351 right, 30 wrong, 588 unresolved**.
Learned cut-offs: identity range >= 99.84%, pendant length 0.24. Identity alone cannot separate
*Pluteus* species: many different names share identical ITS.

Not reviewed yet; *Pluteus* verdicts should not be trusted until the curator questions below are
answered and the benchmark is re-run (Donn's Mac worker has not been updated to use this tree).
The run started before Sigrid Jakob was confirmed as an expert, so her two records
(PP850286, OP028435) were not tested; they join the next run.

### The 30 wrong calls (decided overnight-style by Claude 2026-12-12, pending Donn's review)

All 30 are in `curator_questions.tsv`, each with the evidence, the likely explanation and a
recommendation, following Justo's latest papers where they cover the case. In short:

- **11 are probably the record's name, not the tool.** The test record carries an old or unrevised
  name and is identical to a species described or re-defined later, mostly by Justo and co-authors:
  e.g. JN021073/JN021077 "*P. cervinus*" (2011 barcoding study) = *P. elaphinus* / *P. hibbettii*
  (described by Justo et al. 2014); FJ774078 "*P. pellitus*" (Russia, 2009) = *P. leucoborealis*;
  JF908630 "*P. lutescens*" = *P. romellii* (a synonym, Ševčíková et al. 2022); five Italian
  herbarium barcodes (Osmundson et al. 2013) under unrevised names. Two more (KJ009728, KJ009686)
  are knock-on: they are scored wrong only because a mislabelled record is identical to them.
- **9 are names ITS may not split** (identical ITS under two names): *P. laricinus* /
  *P. atromarginatus*, *P. luctuosus* / *P. phlebophorus*, *P. granularis* / *P. umbrosus*,
  *P. minor* / *P. hubregtseorum*, *P. albostipitatus* / *P. septocystidiatus* / the *P. phaeoleucus*
  holotype, and three in the *P. semibulbosus* complex (two 2025 holotypes identical to
  "semibulbosus" records). Flagged as questions, not forced into "A or B" pairs.
- **8 are a named species against a provisional lineage.** Three look like provisional names for
  species described since: the *P. parvisporus* holotype is identical to 'romellii-IN01';
  *P. inflatus* = 'SE102'; *P. californicus* = 'cinereofuscus-CA01'. The rest are North American
  records under European names (*P. thomsonii*, *P. umbrosus*, *P. nanus*, *P. pouzarianus*).

### The 588 unresolved

312 are "within range of more than one species": at 99.84% identity, documented records under
different names are identical. The biggest sources are *P. hongoi* vs documented "*P. cervinus*"
(42), *P. petasatus* vs "*P. cervinus*" and "*P. pellitus*" (22 each), *P. cervinus* vs *P. exilis*
(22) and *P. americanus* vs *P. salicinus* / *P. griseodiscus*. These are the look-alike groups of
Justo et al. 2014 (sect. *Pluteus*: "separation of the species based on morphology alone is
challenging"), where tef1 separates species better than ITS. Fixing the mislabelled documented
records (above, and the 47 flagged in the tree review) should resolve many of them. 7 more are only
a spelling: *P. fulvobadius* is Murrill's *P. fulvibadius* written two ways.

### Look-alike groups

`lookalike_groups.tsv` lists 83 names in 13 groups whose species can't safely be told apart by eye
or by ITS (sources per row: Justo et al. 2014, 2025; Ševčíková et al. 2022, 2023; Qi et al. 2025;
this benchmark). It is used by the "field identifier" rule: a strong field identifier's name
counts as support only for species outside these groups (Donn, 2026-12-08, about John Plischke).

## Credits

Programs: ITSx 1.1.3 (Bengtsson-Palme et al. 2013) with HMMER 3.4, MAFFT 7.526 (Katoh &
Standley 2013), trimAl 1.5.1 (Capella-Gutiérrez et al. 2009), IQ-TREE 3.1.4 (Wong et al. 2026)
with UFBoot2 (Hoang et al. 2018) and SH-aLRT (Guindon et al. 2010), RAxML-NG 2.0.4 (Kozlov et
al. 2019), EPA-ng 0.3.8 (Barbera et al. 2019), gappa 0.9.0 (Czech et al. 2020), mPTP 0.2.4
(Kapli et al. 2017), ASAP (Puillandre et al. 2021), edlib 1.3.9 (Šošić & Šikić 2017), identity
rules matching adjusted-identity / MycoBLAST. Data: NCBI GenBank, iNaturalist, UNITE (Abarenkov
et al. 2024).

Papers followed: Justo A, Vizzini A, Minnis AM, Menolli N Jr, Capelari M, Rodríguez O, Malysheva
E, Contu M, Ghignone S, Hibbett DS (2011) Phylogeny of the Pluteaceae (Agaricales,
Basidiomycota): taxonomy and character evolution. Fungal Biology 115:1–20.
