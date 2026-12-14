# Genus check: is iNat 375587948 (*Camarophyllopsis* sp. 'VA01') a *Camarophyllopsis*?

Built 2026-12-14 for Donn Bialik, after the placement check (rules 0.9.0) put the sequence on a
*Camarophyllopsis* on-the-fly tree next to other provisional records only, with no formally described species
close by. This tree tests the genus the observation was given. **It is a one-off check, not a reference
tree: the placement tool never uses it for verdicts** (it sits under `genus-checks/`, which the tool does not load).

## Answer

**It belongs in *Camarophyllopsis*.** With its three Quebec matches (PP831658, PZ847736, PZ847180) it sits inside the
clade that holds every *C. schulzeri* record, the genus's type species (SH-aLRT 100 / UFBoot 100, 48 records).
Within that clade it is the first lineage to branch off (VA01 group 90.7/98; the rest of the genus 80.9/80).
Trees that force it into *Hodophilus*, the *Clavaria pisana* group or *Clavulinopsis* are all rejected
(AU test, p < 0.001).

| Tree | logL | ΔlogL | p-AU |
|---|---|---|---|
| ML (VA01 in *Camarophyllopsis*) | -19753.4 | 0 | 1 |
| VA01 in *Hodophilus* | -19876.4 | 123.0 | 4e-90 |
| VA01 with the *Clavaria pisana* group | -19852.9 | 99.5 | 3e-46 |
| VA01 with *Clavulinopsis*/*Ramariopsis* | -19900.5 | 147.1 | 0.0005 |

Also seen: every GenBank "*Camarophyllopsis phaeophylla*" falls in the *Hodophilus* clade (99.5/98, with all 17
*Hodophilus* types), consistent with Birkebak et al. 2016; `name_corrections.tsv` shows them as *Hodophilus
phaeophyllus* in the viewer. Two Mycoquebec records filed as "*Hygrocybe atro-olivacea*" (PZ847744, PZ847752) and
"Clavariaceae sp." KY462680 fall inside *Camarophyllopsis*.

## Caveats

- **ITS only.** Across genera that are about 80% alike, the ITS alignment is rough. Birkebak et al. 2016
  (Mycologia 108: 860-868) used several genes.
- **No *Camarophyllopsis* type sequence exists in GenBank/RefSeq.** The genus is anchored by *C. schulzeri*
  records (vouchered, Birkebak et al. 2016), not by a type.
- **Fixed model** for the constrained trees (GTR+F+I+R4), each the best found under its constraint.
- **Provenance is rule-based** (`scripts/make_tables.py`): RefSeq = type; a GenBank record citing a journal =
  published; everything else = unknown. Not yet checked by a person.
- Run in the cloud sandbox, not recorded in Claude Science; this folder is the record.

## Inputs

- All 52 Clavariaceae ITS records in NCBI RefSeq (type material), from `reference-data/orientation` (main 39a2a8a).
- Root: 8 Hygrophoraceae RefSeq types (*Hygrophorus*, *Hygrocybe*, *Cuphophyllus*, *Gliophorus*; 2 each).
- GenBank: every *Camarophyllopsis* ITS record (E-utilities term in `raw/sources_2026-12-14.json.gz`), plus the BLAST
  neighbours KY462680, PZ847744, PZ847752. Fetched 2026-12-14 in the browser (uncompressed sha256
  fcd937e5ed4d4c36504fc8a7af95de1ea07b1a2508ad4bfea1a8ded841d9a80f). Records under 500 bp and uncultured ones dropped.
- The query: the DNA Barcode ITS field of iNat 375587948 (in `scripts/make_input.py`).

127 sequences (`input_meta.tsv`; sequences in `tree/its.fasta`).

## Steps

1. `scripts/make_input.py` builds the input; **ITSx 1.1.3** (`-t F --save_regions ITS1,5.8S,ITS2 --partial 50`),
   then ITS1+5.8S+ITS2 joined (`scripts/concat_regions.py`) -> `tree/its.fasta`. All 127 kept.
2. **MAFFT 7.526** `--localpair --maxiterate 1000` -> `tree/alignment.fasta` (996 columns).
3. **trimAl** `-gappyout` -> `tree/alignment.trimmed.fasta` (664 columns).
4. **IQ-TREE 3.0.1** `-m MFP -B 1000 -alrt 1000 -seed 20261214`, rooted on the 8 Hygrophoraceae ->
   `tree/tree.treefile` (BIC model GTR+F+I+R4; command in `tree/tree.log`).
5. Alternative trees: constrained searches (`-g alternatives/con*.nwk`), each started from the ML tree with the VA01
   group moved (`scripts/regraft.py`) -> `alternatives/c_*.treefile`.
6. **AU test** `-z four.trees -n 0 -zb 10000 -au` -> `alternatives/au4.iqtree`. Clade summary: `scripts/summarize.py`.
7. `scripts/make_tables.py` writes `refset.tsv`, `tree/tips.tsv`, `tree/tree.named.treefile`, `tree/build_info.json`
   and `name_corrections.tsv`.

Paths inside the scripts point at the sandbox where they ran (`/home/user/camtree`).

## Viewer

`python scripts/export_tree_review.py --data reference-data/genus-checks --genus camarophyllopsis-va01 --current-names
--title "..."` -> id `camarophyllopsis-va01-2026-12-14`; on the site: `/explorer/tree/?id=camarophyllopsis-va01-2026-12-14`
(open the query with `&tip=QUERY_iNat375587948`).

## Credits

ITSx (Bengtsson-Palme et al. 2013), MAFFT (Katoh & Standley 2013), trimAl (Capella-Gutiérrez et al. 2009),
IQ-TREE (Minh et al. 2020; ModelFinder, Kalyaanamoorthy et al. 2017; UFBoot2, Hoang et al. 2018; AU test,
Shimodaira 2002), NCBI RefSeq ITS (Schoch et al. 2014), GenBank E-utilities.
