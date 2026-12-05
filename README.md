# MycoView Placement

A tool for the MycoView Workbench (mycoview.com) that answers one question about a
provisional fungal species: **is it the same as something already known, a merge
candidate with another provisional, or something new?**

It is built to be learned. Every result shows its evidence, where that evidence
came from, and what each number means.

Design spec: see the "MycoView Workbench: Provisional Placement Tool — Design Spec" doc.

## How it decides

Three independent lines of evidence feed every verdict:

1. **Identity** — MycoBLAST-style adjusted identity (default output matches
   MycoBLAST / adjusted-identity), always shown beside raw identity and a count of
   substitutions and indels.
2. **Placement** — the sequence is placed onto a curated, outgroup-rooted reference
   tree for its genus with EPA-ng; gappa summarizes the placement.
3. **Delimitation** — ASAP (distances) and mPTP (tree) propose species boundaries.

Verdicts: *same as a described species*, *same as another provisional*,
*sister but distinct*, or *unresolved*.

Every reference sequence records **what its name rests on** (type, vouchered expert
determination, published study, unvouchered expert determination, sequence-derived,
pipeline override). Only independent evidence counts as support.

## Layout

```
src/mycoview_placement/   the pipeline package
  identity.py             adjusted + raw identity
  provenance.py           provenance categories and rules
  refset.py               reference-set format (per genus)
tests/                    tests, including the identity compatibility check
reference-data/<genus>/   curated reference sets, versioned
docker/                   pinned container for the full pipeline
docs/                     methods page and learning material
```

## Status

Phase 2 prototype, pilot genus *Clitocybula*. Not yet calibrated: verdicts are
labeled uncalibrated until the genus benchmark exists.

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
