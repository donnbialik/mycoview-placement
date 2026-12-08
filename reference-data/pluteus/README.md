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
| Expert | Alfredo Justo added to `reference-data/confirmed_experts.tsv` | Donn, 2026-12-08. |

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

Result: `refset.tsv`, 6,645 rows. Provenance by rule: 120 type material, 996 published,
109 named expert with a voucher, 180 named expert without one, 2,020 name taken from the
sequence (`sequence_derived`), 3,220 unknown.

### Identifiers waiting for Donn

A person named as identifier counts as an expert only after Donn confirms them (2026-12-08).
72 identifiers on 171 Pluteus records are not confirmed yet, so those records stay "unknown".
The most frequent: Sophie Hoye Pacholek (29), Oluna Ceska (12), Guy Fortin (12), Ohio Mushroom
DNA Lab (6, a program, not a person), W. Daley (5 + 2 as W.M. Daley), Andrew Kunik (5), John Cook,
Paul Kroeger, Harte Singer, E. Horak, Django Grootmyers, J. Xu (4 each). E. Horak, H. Ševčíková,
R. Lebeuf and E.C. Vellinga are co-authors of Justo's Pluteus papers. The full list is in the
`note` column of `refset.tsv` ("identifier ... not yet confirmed").

## Tree

(filled in after the Mac Studio run)

## Benchmark

(filled in after the Mac Studio run)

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
