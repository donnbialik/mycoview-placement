# MycoView Placement

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25076804.svg)](https://doi.org/10.5281/zenodo.25076804)

Archived on Zenodo: [10.5281/zenodo.25076804](https://doi.org/10.5281/zenodo.25076804) always points to the newest snapshot; each monthly snapshot also has its own DOI (the first, `snapshot-2026-12-11`, is [10.5281/zenodo.25076805](https://doi.org/10.5281/zenodo.25076805)). To cite a tree, cite the snapshot you used. Every snapshot's DOI is listed in [`docs/zenodo-dois.tsv`](docs/zenodo-dois.tsv), added automatically.

A tool for the MycoView Workbench (mycoview.com) that answers one question about a
provisional fungal species: **is it the same as something already known, a merge
candidate with another provisional, or something new?**

It is built to be learned. Every result shows its evidence, where that evidence
came from, and what each number means.

Design spec: see the "MycoView Workbench: Provisional Placement Tool — Design Spec" doc.

## How it decides

**Start from nothing but a sequence.** The tool first cuts out the ITS region with ITSx, as the reference
trees are built, so flanking SSU or LSU doesn't skew any comparison. Leave the genus out and it then finds where each
sequence belongs: it compares it with NCBI's curated fungal ITS set (about 20,000 records, nearly all
from type material) and names the family and genus the closest matches agree on (Vu et al. 2019
thresholds). Each sequence then goes to the reference tree that fits it. A sequence no built tree fits gets a
tree built for the job from GenBank and iNaturalist (on-the-fly), or, failing that, a broad tree of its
nearest NCBI records that shows its lineage but never judges its species. Either way its genus is logged as wanted.

Three lines of evidence then feed every verdict:

1. **Identity** — MycoBLAST-style adjusted identity (default output matches
   MycoBLAST / adjusted-identity), always shown beside raw identity and a count of
   substitutions and indels.
2. **Placement** — the sequence is placed onto a curated, outgroup-rooted reference
   tree for its genus with EPA-ng; gappa summarizes the placement.
3. **Delimitation** — ASAP (distances) and mPTP (tree) propose species boundaries.

Verdicts: *same as a described species*, *same as another provisional*,
*sister but distinct*, or *unresolved*. **Every verdict is an exploratory reading, not a
species delimitation** (decision of 7 Dec 2026, MycoView Atlas design): ASAP and mPTP propose
groupings of the data, and such methods can split populations as readily as species. A verdict
never renames, merges or describes anything; it is a lead to check with specimens, morphology
and other evidence. Every result carries a note saying so.

Every reference sequence records **what its name rests on** (type, vouchered expert
determination, published study, unvouchered expert determination, sequence-derived,
pipeline override). Only independent evidence counts as support. Who counts as an expert
identifier, and why, is kept in the identifier registry (`reference-data/identifiers/`).

## Layout

```
src/mycoview_placement/   the pipeline package
  identity.py             adjusted + raw identity
  provenance.py           provenance categories and rules
  refset.py               reference-set format (per genus)
  run.py                  `mycoview-placement run`: sequences in, full verdict out
  result.py               the answer in the website's format (mv-placement-result/1)
  worker.py               `mycoview-placement worker`: collects jobs from mycoview.com
tests/                    tests, including the identity compatibility check
reference-data/<genus>/   curated reference sets and trees, versioned (start at reference-data/README.md)
docker/                   pinned container for the full pipeline
docs/                     methods page and learning material
```

## Status

Phase 2 prototype. Two genera are built and benchmarked: *Clitocybula*
(`reference-data/clitocybula/`) and *Megacollybia* (`reference-data/megacollybia/`).

- Add a genus: put its settings in `reference-data/<genus>/genus.json`, download its
  sources with `scripts/fetch/fetch_sources.js`, then run
  `python scripts/add_genus.py --genus <genus> --asap <path to asap>`.
- Identify a sequence without choosing a genus first:
  `python scripts/find_genus.py my.fasta --out results/run1 --asap <path to asap>`.
  It screens every built genus by identity, then places the sequence on the closest
  genus's tree. Example: `examples/find_genus_demo/`.
- Full verdict with its evidence, in the website's format:
  `mycoview-placement run my.fasta --out results/run1` (the tool decides the genus for each sequence), or
  `mycoview-placement run my.fasta --genus Clitocybula --out results/run1` to use one genus's tree.
- Refresh NCBI's curated fungal ITS set (the orientation reference): `python scripts/build_orientation_db.py`
  (about 6 minutes; writes `reference-data/orientation/`).
  (example: `examples/worker_demo/`; what each number means: `docs/reading-a-result.md`).
- Jobs from mycoview.com/explorer/placement/ run on the Mac Studio with
  `mycoview-placement worker`; set-up in `docs/worker.md`.
- Backups: four copies (GitHub, the Mac Studio with Time Machine, Google Drive, Zenodo),
  checked monthly; see `docs/backups.md`.

## Credits

- Adjusted identity follows the MycoBLAST approach from Stephen Russell and Mycota Lab.
  Our own implementation; default output is identical to Josh Walker's
  [adjusted-identity](https://github.com/joshuaowalker/adjusted-identity) on the shared
  test set (see `docs/identity-parity.md`). Alignment uses edlib (Šošić & Šikić 2017).
- Programs: edlib, BLAST+, ITSx, MAFFT, trimAl, IQ-TREE (ModelFinder, UFBoot2), EPA-ng,
  gappa, ASAP, mPTP — each cited with its exact version in `docs/methods.md`.
- Data: iNaturalist, GenBank, UNITE.

## License

BSD 3-Clause. See `LICENSE`.
