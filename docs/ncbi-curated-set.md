# How far to trust NCBI's curated ITS set

The first step of every result, "Finding the group", compares a sequence with NCBI's curated set of fungal ITS
sequences: RefSeq Targeted Loci, BioProject PRJNA177353 (Schoch et al. 2014). Our copy has 20,388 records, 20,310 of
them from type material. On 15 Dec 2026 we reviewed how far that set can be trusted. The plain-language write-up
is the Claude Doc "How far to trust NCBI's curated ITS set". The design spec section of the same name lists the
nine rules Donn approved. This page says how the numbers were measured and where each rule lives in the code.

## What was measured

1. **Every record against its neighbours.** `scripts/refseq_review/allhits.py` compares each record with the 401
   records sharing the most 8-base words, using the tool's own adjusted identity. That is about 8.2 million
   comparisons and takes about 65 minutes on 4 cores.
2. **Replaying the tool's rules.** `scenarios.py` replays the "Finding the group" rules twice: once with each
   record's own species removed (a species NCBI lacks), and once with its whole genus removed (a genus NCBI lacks).
3. **Suspect records.** `flags.py` lists records at least 99% identical, over at least 80% of both sequences, to a
   record of another genus or family.
4. **Our curated sets.** `curated_check.py` runs documented sequences from our curated sets through the real first
   step, each with its own NCBI copy left out.
5. **Tables.** `reliability_table.py` builds the reliability table and `family_cutoffs.py` the optional per-family
   cut-offs.

Main results, with each record's species left out:

- A genus was named for 57.8% of records. 3.4% of the named genera disagreed with NCBI's label, and 1.3% in
  Agaricales.
- With the whole genus left out, a wrong genus was named for 8.1% of records, and 6.5% in Agaricales. Most of these
  were renamed genera that NCBI files under both old and new names.
- Our genera in NCBI's set: Camarophyllopsis 0 records, Clitocybula 3, Megacollybia 6, Panaeolus 5, Pluteus 66.

"Wrong" here means a disagreement with NCBI's own label, so some are synonyms or genera that ITS can't separate.

## Where each rule lives

| Rule | Where |
|---|---|
| 1. No genus named means "don't know" | `membership.py` (PR #51) |
| 2. Renamed-genus groups | `reference-data/orientation/genus_rules.tsv` (PR #51) |
| 3. Family corrections | `genus_rules.tsv` (PR #51) |
| 4. MycoView type supplement | `scripts/build_type_supplement.py` -> `type_supplement.{fasta,tsv}.gz`; read by `orient.load_db` |
| 5. Reliability table | `genus_reliability.tsv`; the sentence in every orientation summary |
| 6. Caution list | `caution_list.tsv`; those records never vote |
| 7. Monthly rebuild | `.github/workflows/monthly-orientation.yml`; changes recorded in `reference-data/orientation/CHANGES.md` |
| 8. Per-family cut-offs (option, off) | `genus_cutoffs_by_family.tsv`; `genus_cutoffs="per_family"` or `MYCOVIEW_GENUS_CUTOFFS=per_family` |
| 9. AY129348 flagged | `reference-data/panaeolus/curator_questions.tsv` (PR #51) |

## Sources

- Schoch C.L. et al. 2014. *Database* 2014: bau061. doi:10.1093/database/bau061
- Robbertse B. et al. 2017. *Database* 2017: bax072. doi:10.1093/database/bax072
- Vu D. et al. 2019. *Stud. Mycol.* 92: 135-154. doi:10.1016/j.simyco.2018.05.001
- Vu D., Nilsson R.H., Verkley G.J.M. 2022. *Mol. Ecol. Resour.* 22: 2793-2809. doi:10.1111/1755-0998.13651
- Lücking R. et al. 2020. *IMA Fungus* 11: 14.
- Vizzini A. et al. 2022. *Mycol. Prog.* 21: 44. doi:10.1007/s11557-022-01795-z
- He M.-Q. et al. 2026. *IMA Fungus* 17. doi:10.3897/imafungus.17.167329
