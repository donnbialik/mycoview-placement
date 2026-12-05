"""Compatibility check: our default adjusted identity vs the adjusted-identity package.

Compares OUTPUTS (it does not copy their tests):

* the 21 Ramaria pairs in tests/data/compat_pairs.tsv must agree exactly on edits
  and scored positions (so identity agrees to the last digit);
* seeded random variants of those sequences (substitutions, indels, homopolymer and
  dinucleotide repeat changes, ambiguity codes, ragged ends) must agree too, for the
  default and for each option that has an adjusted-identity equivalent.

Skipped if adjusted-identity is not installed. Checked against adjusted-identity
0.2.11. Any deliberate difference must be listed in docs/methods.md.
"""
import csv
import random
from pathlib import Path

import pytest

from mycoview_placement.identity import align_and_score, IdentityParams

ai = pytest.importorskip("adjusted_identity")
PAIRS = Path(__file__).parent / "data" / "compat_pairs.tsv"


def load_pairs():
    with open(PAIRS, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def same(a, b, ours_params=None, their_params=None):
    o = align_and_score(a, b, ours_params)
    t = ai.align_and_score(a, b, their_params)
    if t.mismatches == -1:            # alignment failed in both: identity 0
        return o.identity == t.identity == 0.0, (o, t)
    return (o.edits, o.scored_positions) == (t.mismatches, t.scored_positions), (o, t)


@pytest.mark.parametrize("row", load_pairs(), ids=lambda r: r["pair_id"])
def test_matches_adjusted_identity(row):
    ok, (o, t) = same(row["seq_a"], row["seq_b"])
    assert ok, (f"{row['pair_id']}: ours {o.identity:.6f} ({o.edits}/{o.scored_positions}) vs "
                f"adjusted-identity {t.identity:.6f} ({t.mismatches}/{t.scored_positions})")
    assert o.identity == pytest.approx(t.identity, abs=1e-12)
    assert o.coverage_a == pytest.approx(t.seq1_coverage)
    assert o.coverage_b == pytest.approx(t.seq2_coverage)


def _mutate(rng, s, rate):
    out, i = [], 0
    while i < len(s):
        r = rng.random()
        if r < rate:
            out.append(rng.choice("ACGT"))                 # substitution
        elif r < rate * 1.5:
            pass                                            # deletion
        elif r < rate * 2:
            out.append(s[i] * 2)                            # homopolymer +1
        elif r < rate * 2.3:
            out.append(s[i:i + 2] * 2); i += 1              # dinucleotide repeat +1
        elif r < rate * 2.5:
            out.append(rng.choice("RYNKMSW"))               # ambiguity code
        elif r < rate * 2.7:
            out.append("".join(rng.choice("ACGT") for _ in range(rng.randint(2, 6))))
        else:
            out.append(s[i])
        i += 1
    s2 = "".join(out)
    return s2[rng.randint(0, 30):len(s2) - rng.randint(0, 30)]


OPTION_EQUIVALENTS = {
    "default": (None, None),
    "ambiguity=False": (IdentityParams(ambiguity=False),
                        ai.AdjustmentParams(handle_iupac_overlap=False)),
    "indel_cost=length": (IdentityParams(indel_cost="length"),
                          ai.AdjustmentParams(normalize_indels=False)),
    "repeat_motif_max=1": (IdentityParams(repeat_motif_max=1),
                           ai.AdjustmentParams(max_repeat_motif_length=1)),
    "repeat_motif_max=3": (IdentityParams(repeat_motif_max=3),
                           ai.AdjustmentParams(max_repeat_motif_length=3)),
}


@pytest.mark.parametrize("option", list(OPTION_EQUIVALENTS))
def test_random_variants_match(option):
    ours, theirs = OPTION_EQUIVALENTS[option]
    rng = random.Random(20261205)
    seqs = [r[k] for r in load_pairs() for k in ("seq_a", "seq_b")]
    failures = []
    for _ in range(300):
        a = _mutate(rng, rng.choice(seqs), rng.choice([0.005, 0.02, 0.05, 0.1]))
        b = _mutate(rng, rng.choice(seqs), rng.choice([0.005, 0.02, 0.05, 0.1]))
        ok, (o, t) = same(a, b, ours, theirs)
        if not ok:
            failures.append((o.edits, o.scored_positions, t.mismatches, t.scored_positions))
    assert not failures, f"{len(failures)} of 300 differ, e.g. {failures[:3]}"
