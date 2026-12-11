# Pluteus benchmark (Mac Studio, 2026-12-08 to 2026-12-09)

Leave-one-out benchmark of the *Pluteus* tree: 969 tests, two passes (uncalibrated, then
calibrated). Run on Donn's Mac Studio from commit `8c68517` (the tree in pull request #21),
with `mac_run_command.sh`; it took 19.3 hours (`mac_run_console.log`).

Result of the calibrated pass: **351 right, 30 wrong, 588 unresolved** (`scores.tsv`,
`calibration.json`). Cut-offs learned: identity range >= 99.84%, far-from-references
pendant length 0.24.

Copied off the Mac on 2026-12-10 so it is not kept only on one computer; each file was
checked against the Mac copy (same git blob hash). The tree it ran on
(`tree/tree.treefile`, SHA-256 starting `ced470a7ca1ad15b`) is the one in pull request #21.
These numbers have not been reviewed yet; the 30 wrong calls need a look before *Pluteus*
verdicts are trusted.

Note: the reference set's provenance was updated on the pull request branch after this run
(more identifiers confirmed as experts), so a rerun may shift a few outcomes.
