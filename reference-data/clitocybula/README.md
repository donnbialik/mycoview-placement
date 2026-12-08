# Clitocybula reference set (pilot)

`refset.tsv` holds every Clitocybula ITS sequence gathered from GenBank, iNaturalist
and UNITE on 2026-12-06, in the format described in `src/mycoview_placement/refset.py`.
**Provenance was set by rule on 2026-12-05, at Donn Bialik's request.** He confirmed
the expert identifiers; the other rows have not been checked by a person. Each row's note starts with `provenance:` and the reason, and
`provenance_log.tsv` records every assignment. See [Provenance](#provenance) below.

| File | What it is |
| --- | --- |
| `refset.tsv` | 326 rows, one per physical record, deduplicated (rules below) |
| `outgroup_candidates.tsv` | the outgroup (EU623761.1, first row) and 2 alternatives for testing the root, same format, provenance `unknown` |
| `outgroup_screen.tsv` | identity of every refset row to the *C. lacerata* neotype and to each outgroup candidate |
| `tree/` | the reference tree and everything needed to check it (see `tree/README.md`) |
| `tree-roottest/` | the same build with all three outgroup candidates, to test the root |
| `neighbour_lineages.tsv` | 14 *Gerronema* and *Trogia* sequences kept in the tree as neighbours (Donn Bialik, 2026-12-06) |
| `outside_clitocybula.tsv` | refset rows kept in the tree but marked "not *Clitocybula*", each with who decided and why |
| `tree_exclusions.tsv` | refset rows left out of the tree entirely, with the reason |
| `provenance_log.tsv` | every provenance assignment: old value, new value, reason, who set it |
| `build_summary.json` | counts from the build |
| `raw/sources_2026-12-06.json.gz` | the raw snapshot the build reads (all three sources; iNat observer logins and coordinates removed, since the repo is public) |

Rebuild: `python scripts/build_refset.py --genus clitocybula`, then
`python scripts/assign_provenance.py --genus clitocybula` (standard library only). The build
resets provenance to `unknown`, so always run both.
Screen: `python scripts/screen_clitocybula_outgroups.py` (needs identity rules 0.2.0 from PR #1).

## What went in

| Source | Query | Records |
| --- | --- | --- |
| NCBI GenBank (E-utilities) | `Clitocybula[Organism] AND (ITS OR "internal transcribed spacer" OR 5.8S)`; type flag from `/type_material` and `sequence_from_type[Filter]` | 192 (3 of them RefSeq NR_ copies) |
| iNaturalist API v1 | `taxon_id=146743` with the observation field DNA Barcode ITS | 172 observations |
| UNITE 10.2 | species hypotheses at 1.5% for *Clitocybula* (UNITE taxon 122141) | 40 SHs, 148 member sequences |

## How rows were made

- **One row per physical record.** The 3 RefSeq NR_ records are folded into the
  INSD record with the same sequence and voucher. The NR_ accession is kept in the note.
- **iNat folded into GenBank.** An observation that cites a GenBank accession, or
  that a GenBank record cites (e.g. `OMDL iNat # 182749103`), becomes part of that
  GenBank row: 69 observations. The GenBank sequence is kept, and the note says
  when the iNat sequence differs.
- **iNat-only observations** become `inat:<id>` rows (103). Extra sequences on an
  observation (Sequence Variant A/B, DNA Barcode ITS #2) become
  `inat:<id>/<variant>` rows with the same specimen (9).
- **UNITE.** SH membership is attached by accession, and otherwise by identical
  sequence (132 rows carry an SH). UNITE-only sequences (mostly UDB) become
  `unite:<acc>` rows (25).
- **Type material** is flagged in the note (5 rows):
  *C. intervenosa* holotype MH414561, *C. xizangensis* holotype PQ680197,
  *C. fuscostriata* holotype OR238882 (= NR_202346), *C. ellipsospora* holotype
  OP004321 (= NR_187064), and the neotype of *Agaricus laceratus* MK713541 (= NR_182455),
  which fixes the name *C. lacerata*.
- **`name`** is the name as the source records it. Provisional names, "Barcode
  Inferred" names and "Species Name Override" values from iNat are listed in the
  note as other names. These are often written by tools or derived from the
  sequence, so they should not be counted as support.
- **`specimen`** is the voucher, culture or herbarium number when one is given.
  Otherwise it is `inat:<id>`, so that sequences from one collection are not counted twice.
  37 rows have no specimen.

## Provenance

Provenance records what each row's name is based on. The tool only counts a name as
support when it is based on independent evidence: a type, an expert's identification of
a kept specimen, or a published study. The rules are in
`scripts/assign_provenance.py --genus clitocybula` and apply in this order; the first that fits wins.

| Provenance | Rule | Rows | Counts as support? |
| --- | --- | --- | --- |
| `type` | GenBank `/type_material` names the specimen as a type | 5 | yes |
| `published` | GenBank cites a journal article (not "Unpublished", not a sequencing-program report) | 37 | yes |
| `expert_vouchered` | GenBank names the identifier and gives a herbarium voucher | 9 | yes |
| `expert_unvouchered` | GenBank names the identifier, no herbarium voucher | 14 | half weight |
| `sequence_derived` | provisional name (57); iNat "Species Name Override" (48); UNITE-only sequence (25) | 130 | no |
| `unknown` | nothing in the record says (mostly iNat community IDs made from photos) | 131 | no |

What to check, in order of how much it matters:

1. **"Expert" means a person is named as identifier on the GenBank record.** The 23
   expert rows name eight people: S.D. Russell (9 rows), R.H. Petersen (4),
   P.B. Matheny, J.A. Cooper, J. Kalichman and B.A. Roy (2 each), and D.J. Lodge and
   S. Culliton (1 each). Donn Bialik confirmed all eight as experts on 2026-12-05.
2. **Provisional names are counted as sequence-derived.** They are defined by DNA, so no
   specimen can support one by morphology. This is the right reading of the spec, but it
   means a provisional never has support of its own. Its verdicts rest on placement and
   delimitation.
3. **"Species Name Override" is treated as sequence-derived.** That iNat field is filled
   after sequencing, often with the same name the observation already had. Those 48 rows
   would count for nothing either way, but some may be morphological IDs the barcode
   only confirmed.
4. **131 rows stay `unknown`.** They are mostly iNat community IDs and direct
   submissions with no identifier. They never count, so leaving them costs nothing. Raise
   one only if you know the collection.

## For the curator

These are the things I would look at first. They come from reading the records and
from the identity screen, not from a tree:

1. **Names that are no longer *Clitocybula*.** Antonín et al. (2019) moved
   "*C. flavoaurantia*" into *Leucoinocybe taniae* (4 rows here). They also kept only
   *C. lacerata* and *C. familia* in *Clitocybula* s.str. in Europe.
2. **Decided 2026-12-06: the *C. dusenii* group is not *Clitocybula*.** Donn Bialik placed it
   in the *Gerronema*/*Trogia* clade, and the reference tree agrees (see `tree/README.md`).
   The same tree put four Asian "Clitocybula sp." sequences in *Gerronema*, and
   'FL01'/'GA01' with *Hydropus*; Donn confirmed both. All are listed in
   `outside_clitocybula.tsv`. The original note follows.
   **A group that sits nearer *Megacollybia*.** *C. dusenii* (KY559325, KY559333,
   MT259791), *Clitocybula* sp. TENN F-55171 (KY242508), KY462642, MT366682 and
   UDB03869121 are about 91% identical to *Megacollybia*, but only about 87% to the
   *C. lacerata* neotype. They may lie outside *Clitocybula* s.str.
3. **Deep lineages.** *Clitocybula* sp. 'FL01' (6 rows) and 'GA01' are about 84–85%
   identical to the neotype, to *Megacollybia* and to *Hydropus* alike.
4. **Probably not *Clitocybula*.** iNat 101267044 (Ecuador) is about 63% identical to
   everything in the screen. The GenBank record it cites, OQ871683, names it
   *Porotheleaceae* sp. 'sp. 02', and that record was not in the *Clitocybula* query.
5. **Short sequences.** 18 rows are under 450 bp, so their identities are unreliable.
   The note says "short" for those under 300 bp.
6. **Licences.** iNat observations carry their own licences, which are given in the note.
   13 observations have no licence ("all rights reserved"); check before redistributing them.

## Outgroup (decided 2026-12-05)

**Outgroup: *Megacollybia rodmanii*, holotype sequence EU623761.1 (TENN 59430;
RefSeq NR_119695).** Chosen by Donn Bialik on 2026-12-05. *M. platyphylla* EU623712.1
and *Hydropus fuliginarius* OP643427.1 stay in `outgroup_candidates.tsv` for testing the
root only; they are not part of the default tree.

Reasons:

- *Megacollybia* is a separate genus close to *Clitocybula*. Antonín et al. (2019)
  separated it from *Clitocybula* s.l. Vizzini et al. (2022) place both in
  *Porotheleaceae*, in neighbouring lineages.
- The holotype sequence is type material from a revision with vouchers
  (Hughes et al. 2007), so the outgroup's own name rests on independent evidence.
- In ITS it is about 84% identical to the ingroup (median). That is far enough to sit
  outside the genus and close enough to align.

Caveats:

- **Point 2 above (resolved 2026-12-06).** The *dusenii* group is now labelled "not
  *Clitocybula*". With the *Gerronema*/*Trogia* neighbours in the tree it sits on the
  *Megacollybia* side of the root, where it belongs, so it no longer distorts rooting.
- **The closer alternative is weak.** Vizzini et al. (2022) put *Hydropus* s.str. in the
  same lineage as *Clitocybula*, so it is the closer relative. But the only ITS of its
  type species, *H. fuliginarius*, is OP643427.1, an unvouchered iNat Nanopore
  sequence. The *Hydropus* type sequences in GenBank are Neotropical species, which
  may not be *Hydropus* s.str. It is included as an optional candidate for testing
  the root, not as the main outgroup. The root test (`tree-roottest/`) confirmed this: *H. fuliginarius*
  falls inside the *Clitocybula* + *Hydropus* group, so it cannot root the tree.

## Credits

- **GenBank.** NCBI, via E-utilities (Sayers et al., *Nucleic Acids Res.*). Records are cited by accession.
- **iNaturalist** (iNaturalist API v1). Observers and licences are given per observation.
  Sequences come from community sequencing programs (e.g. Ohio Mushroom DNA Lab,
  FunDiS, Mycota Lab) as recorded on each observation.
- **UNITE 10.2** species hypotheses: Abarenkov et al. 2024, *Nucleic Acids Res.* 52:D791–D797.
  I did not confirm UNITE's licence; check it before redistributing UDB sequences.
- **Taxonomy.**
  - Antonín V., Borovička J., Holec J., Piltaver A., Kolařík M. 2019. Taxonomic update of
    *Clitocybula* sensu lato with a new generic classification. *Fungal Biology* 123:431–447,
    [doi:10.1016/j.funbio.2019.03.004](https://doi.org/10.1016/j.funbio.2019.03.004)
    (via PubMed 31126420).
  - Vizzini A. et al. 2022. *Mycological Progress*,
    [doi:10.1007/s11557-022-01795-z](https://doi.org/10.1007/s11557-022-01795-z)
    (Porotheleaceae and Cyphellaceae lineages).
  - Hughes K.W. et al. 2007. *Megacollybia* (Agaricales). *Rep. Tottori Mycol. Inst.* 45:1–57.
- **Identity screen.**
  - Identity rules 0.2.0: own reimplementation matching adjusted-identity 0.2.11 (J. Walker).
  - Alignment with edlib (Šošić & Šikić 2017, *Bioinformatics* 33:1394–1395).
  - The screen summary was recorded in Claude Science (run `run_53ahvajd0671mn27e5s4mc5cgd`).
