# First Clitocybula benchmark (2026-12-06)

The spec asks every genus for a benchmark, so that a verdict comes with a measured record
of how often that verdict has been right. This is *Clitocybula*'s first. It is
made by `scripts/place_queries.py --genus clitocybula --benchmark` and scored by
`scripts/score_benchmark.py`.

**Re-run 2026-12-08 (rules 0.4.0):** 78 sequences (46 documented *Clitocybula*, 32
neighbours): 77 right, 0 wrong, 1 Unresolved. The extra documented sequence is *C. intervenosa*
BAP 588 (MH414560.1), marked as a published study after the first run; with it, its sister
sequence MH414561.1 now comes back as "Same as *C. intervenosa*" instead of Unresolved. The new
"Same as provisional" rule (decided 2026-12-08) changed no verdict here: this benchmark tests
described species only. Both cut-offs are unchanged (0.15 and 98.6%). The table below is from
the current run; the text further down describes the first run.

**Re-run 2026-12-08 (engine 0.5.2):** EPA-ng now keeps every spot up to 99.9% of the weight
instead of its default 7. Same scores (77 / 0 / 1) and cut-offs; only the counts in "lands
among" lines for the *FL01* neighbours grew (×5 to ×7). *Megacollybia* also unchanged (130 / 0 / 20).

## In short (first run, 2026-12-06)

- **77 sequences were hidden one at a time and put back:** all 45 *Clitocybula*
  sequences whose names rest on independent evidence, and all 32 neighbours.
- **No wrong answers.** 43 of the 45 *Clitocybula* sequences came back as "Same as" their
  own species. All 32 neighbours came back as "Not *Clitocybula*". The other 2 were
  Unresolved, which is the right call for them (see below).
- **Two numbers are now set from data:**
  - **"Fits nowhere well" when the branch to the tree is longer than 0.15** (it was a
    0.2 placeholder).
  - **The identity range: "same species" needs at least 98.6% adjusted identity to a
    documented sequence of that species.**
- **Identity makes the difference.** In a first run without it, ASAP and mPTP alone gave 24 right,
  0 wrong and 21 Unresolved. Most of those 21 were *C. lacerata* sequences, which both
  methods lump with *C. abundans*, and *C. xizangensis* and *C. ellipsospora*, which ASAP
  lumps. Identity separates them: *C. lacerata* and *C. abundans* are at most 98.4%
  identical, which is below the range.

**Read these numbers with care.** The benchmark is small (10 species). The identity
range was also set from these same sequences. So "0 wrong out of 43" shows the method
is sound on what we have; it is not yet an error rate for new samples. Each new
documented sequence makes it better.

## What "documented" means here

Only sequences whose name rests on evidence of its own are in the truth set: a type, a
specialist's identification (with or without a kept specimen), or a published study
(spec, Name provenance). Names come after the curator corrections in
`../name_corrections.tsv`.

| Species | Documented sequences |
| --- | --- |
| *C. oculus* | 15 |
| *C. lacerata* | 11 |
| *C. xizangensis* | 5 |
| *C. ellipsospora*, *C. familia*, *C. flavoaurantia* | 3 each |
| *C. grisella* | 2 |
| *C. intervenosa*, *C. fuscostriata* | 1 each (the types) |
| *C. abundans* | 0 in the tree. Peck's type sequences (PZ349605–07, marked as type material on 2026-12-06) cover only ITS2, so they are not in the tree and are not hidden here |

## How each sequence was tested

For each sequence we:

1. Remove it from the tree and from the alignment. The two branches it leaves behind
   are joined, and RAxML-NG re-fits the model on the tree without it.
2. Place it back with EPA-ng, check its species group with mPTP and ASAP, and compute
   its adjusted identity to every remaining reference. Other sequences from the same
   specimen are left out of the identity comparison, so a specimen cannot vouch for
   itself.
3. Compare what the tool said with the right answer:
   - a neighbour should come out "Not *Clitocybula*";
   - a *Clitocybula* sequence whose species still has another documented sequence
     should come out "Same as" that species;
   - a sequence that was the only documented one of its species can't be matched to
     anything. "Sister but distinct" or Unresolved both count as acceptable for it.

**Right** means it gave the right answer. **Wrong** means it gave a different
definite answer. **Unresolved** means it declined to answer.

## Results (`scores.tsv`)

| What the tool said | Times | Right | Wrong | Share right (95% range) |
| --- | --- | --- | --- | --- |
| Same as a described species | 45 | 45 | 0 | 100% (92.1–100%) |
| Not *Clitocybula* | 32 | 32 | 0 | 100% (89.3–100%) |
| Unresolved | 1 | | | |

The "95% range" is how wide the uncertainty is with so few cases. With 43 cases and no
mistakes, the true rate of right "Same as" answers could still be as low as about 92%.

The Unresolved in the first run (MH414561.1 is now right, see the top):

- ***C. intervenosa* type (MH414561.1):** its closest match is the other *intervenosa*
  sequence (100%), but that one is not documented, so nothing can anchor the name.
- ***C. fuscostriata* type (OR238882.1):** its closest match is another *fuscostriata*
  sequence (99.8%), which is not documented. Before the overnight rename it was also 99.4%
  to a sequence filed as "*C. lacerata*" (MK782548); that record sits in UNITE's
  *C. fuscostriata* species hypothesis and is now "*Clitocybula* sp." pending curator review.

## The two calibrated numbers (`calibration.json`)

### "Fits nowhere well": branch to the tree longer than 0.15

When a sequence is placed, the **pendant length** is how long a branch it needs to reach
the tree. A sequence that belongs here needs almost none.

- *Clitocybula* sequences: median 0.0001, longest 0.0067.
- Neighbours: longest 0.11. These are *Gerronema* species with one sequence each, so
  hiding one leaves its nearest relative further away.
- Rule: the longest seen for a sequence that belongs in the tree, plus 25%, rounded up:
  **0.15**.
- The three misfits from the pilot sit far beyond it (0.40, 0.45 and 0.74), so they are
  still caught.

### Identity range: at least 98.6%

For every documented sequence, we found its closest documented sequence of the **same**
species and its closest documented sequence of a **different** species (`identity.tsv`).

- Same species: never lower than **99.8%** (43 sequences).
- Different species: never higher than **97.4%** (45 sequences).
- These don't overlap, so the cut-off goes halfway between them, rounded down:
  **98.6%**.
- For comparison, outside the truth set:
  - western US *C. abundans* against documented *C. lacerata*: 96.9–98.4%, below the range;
  - the two Russian *C. lacerata* sequences (HM191746/7): 98.5% to *C. abundans* and
    98.0% to the *lacerata* neotype, so near the edge for both.

*Short sequences:* the range was set on full-length ITS. On ITS2 alone, *C. abundans* and
*C. lacerata* reach 99.5%, inside the range, so a partial query can't get "Same as" when
another named species is inside the range (see `../placement/README.md`, "Short ITS2
reads").

*How this can mislead:* many same-species pairs are near-copies (the same study, the same
region), which makes "same species" look tighter than it will be for samples from new
places. A species with real variation across its range could fall below 98.6%. The range
should be re-set as the truth set grows.

## How identity now enters a verdict

Following the spec's verdict table, all three lines of evidence must agree:

- **Same as *X*:** it lands inside *Clitocybula*, mPTP and ASAP both group it with
  documented *X*, it is at least 98.6% identical to a documented *X*, and it is below
  98.6% to every other named species in its group.
- **Sister but distinct:** both methods keep it on its own, and it is below 98.6% to
  every documented sequence.
- **Unresolved, otherwise,** with the reason spelled out. For example, the methods group
  it with *X* but identity is below the range, or it is within the range of two names.

Without a calibration file, the pipeline falls back to methods only, with identity
shown but not used.

## Files

| File | What it is |
| --- | --- |
| `scores.tsv` | Each hidden sequence: right answer, what the tool said, and the outcome |
| `identity.tsv` | Each documented sequence: closest same-species and other-species documented match |
| `calibration.json` | The two cut-offs, the numbers behind them, and accuracy per verdict |
| `results.tsv` | Full output per hidden sequence (placement, groups, identity hits), as in `../placement/` |
| `mptp_reference_*`, `asap_reference_*` | The two methods on the reference tree alone |
| `run_info.json`, `run.log` | Settings, program versions, every command |

## Re-running

```
python scripts/place_queries.py --genus clitocybula --benchmark --asap /path/to/asap   # ~8 min on 4 cores
python scripts/score_benchmark.py --genus clitocybula
```

Re-run whenever the reference set, the tree or the name corrections change, and before
trusting a new calibration. The identity cut-off does not depend on the verdicts, and
the pendant cut-off depends only on placements. So scoring after a run with an older
calibration gives the same cut-offs.
