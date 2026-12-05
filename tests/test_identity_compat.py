"""Compatibility check: our default adjusted identity vs the adjusted-identity package.

This compares OUTPUTS on our own test pairs (tests/data/compat_pairs.tsv); it does
not copy their tests. Skipped if adjusted-identity is not installed.
Tolerance is 0.1 percentage point; every disagreement is printed so it can be
explained in docs/methods.md or fixed.
"""
import csv
from pathlib import Path

import pytest

from mycoview_placement.identity import align_and_score

ai = pytest.importorskip("adjusted_identity")
PAIRS = Path(__file__).parent / "data" / "compat_pairs.tsv"


def load_pairs():
    if not PAIRS.exists():
        return []
    with open(PAIRS, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


@pytest.mark.xfail(strict=False, reason=(
    "Parity work in progress (rules 0.1.0): on the Ramaria pairs we agree on 2/21 and score "
    "0.15-1.35 points lower on the rest. Causes to close: alignment method (they use a "
    "multi-stage edlib alignment), repeat-motif adjustment (not yet implemented), and how "
    "forgiven columns leave the denominator."))
@pytest.mark.parametrize("row", load_pairs(), ids=lambda r: r["pair_id"])
def test_matches_adjusted_identity(row):
    ours = align_and_score(row["seq_a"], row["seq_b"]).identity
    theirs = ai.align_and_score(row["seq_a"], row["seq_b"]).identity
    assert abs(ours - theirs) <= 0.001, f"{row['pair_id']}: ours {ours:.4f} vs adjusted-identity {theirs:.4f}"
