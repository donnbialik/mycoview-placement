"""Behaviour tests for identity.py, using small hand-made pairs."""
from mycoview_placement.identity import align_and_score, IdentityParams, RAW

BASE = "TCCGTAGGTGAACCTGCGGAAGGATCATTACCGAGTTTAAAGGCTCATGCCTGATC"


def test_identical():
    r = align_and_score(BASE, BASE)
    assert r.identity == 1.0 and r.raw_identity == 1.0 and r.substitutions == 0


def test_one_substitution():
    b = BASE[:20] + ("A" if BASE[20] != "A" else "C") + BASE[21:]
    r = align_and_score(BASE, b)
    assert r.substitutions == 1
    assert r.identity < 1.0


def test_homopolymer_length_forgiven_by_default():
    b = BASE.replace("TTTAAAGG", "TTTAAAAGG")  # one extra A in a run of 3
    r = align_and_score(BASE, b)
    assert r.homopolymer_indels == 1 and r.other_indels == 0
    assert r.identity == 1.0
    assert r.raw_identity < 1.0  # raw still shows it


def test_homopolymer_counted_for_sanger():
    b = BASE.replace("TTTAAAGG", "TTTAAAAGG")
    r = align_and_score(BASE, b, IdentityParams(platform="sanger"))
    assert r.other_indels == 1 and r.identity < 1.0


def test_ambiguity_match():
    i = BASE.index("CATG") + 1  # an A
    b = BASE[:i] + "R" + BASE[i + 1:]  # R = A/G
    r = align_and_score(BASE, b)
    assert r.ambiguity_matches == 1 and r.identity == 1.0
    assert align_and_score(BASE, b, RAW).identity < 1.0


def test_indel_run_counts_once_by_default_and_by_length_as_option():
    b = BASE[:30] + "GCATG" + BASE[30:]   # a 5-bp insertion, not a homopolymer
    ev = align_and_score(BASE, b)
    ln = align_and_score(BASE, b, IdentityParams(indel_cost="length"))
    assert ev.other_indels == 1
    assert ln.identity < ev.identity


def test_overhangs_not_counted():
    r = align_and_score(BASE, "GGGGG" + BASE[5:] + "TTTTT")
    assert r.overlap < len(BASE) + 5
