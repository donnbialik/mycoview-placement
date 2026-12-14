# Pluteus benchmark (Mac Studio, rerun 2026-12-14)

Leave-one-out benchmark of the *Pluteus* tree: 963 tests (962 documented *Pluteus* records and
1 neighbour), two passes (uncalibrated, then calibrated). Run on Donn's Mac Studio from commit
`df6a15e` (pull request #37: the curator answers of 2026-12-14, pending Donn's review) with
`mac_run_command.sh`, 9 parallel jobs; it took 9.0 hours (`mac_run_console.log`, ended
2026-12-14 09:48 UTC).

Result of the calibrated pass: **417 right, 2 wrong, 544 unresolved** (`scores.tsv`,
`calibration.json`). Cut-offs learned, unchanged from the first run: identity range >= 99.84%,
far-from-references pendant length 0.24. Best single identity cut-off: 83.4% right (78.7% in the
first run). The 2 wrong calls are explained in `../README.md` (Benchmark).

The files were moved off the Mac as a git bundle (the Mac can't push to GitHub), checked by
SHA-256, and pushed unchanged as commit `f8b963f`.

## First run (2026-12-08 to 2026-12-09)

969 tests from commit `8c68517` (pull request #21), 19.3 hours: 351 right, 30 wrong, 588
unresolved. Its files are in git history (commit `c143bbe`); the 30 wrong calls became
`../curator_questions.tsv`.

