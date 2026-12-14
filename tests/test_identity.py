"""Behaviour tests for identity.py, using small hand-made pairs."""
import pytest

from mycoview_placement.identity import align_and_score, score_alignment, IdentityParams, RAW

BASE = "TCCGTAGGTGAACCTGCGGAAGGATCATTACCGAGTTTAAAGGCTCATGCCTGATC"


def test_identical():
    r = align_and_score(BASE, BASE)
    assert r.identity == 1.0 and r.raw_identity == 1.0 and r.edits == 0


def test_one_substitution():
    i = BASE.index("CATTACC") + 3          # a T flanked by A and A: no repeat context
    b = BASE[:i] + "G" + BASE[i + 1:]
    r = align_and_score(BASE, b)
    assert r.substitutions == 1 and r.edits == 1
    assert [x.kind for x in r.ranges] == ["substitution"]
    assert r.identity < 1.0


def test_homopolymer_length_forgiven_by_default():
    b = BASE.replace("TTTAAAGG", "TTTAAAAGG")  # one extra A in a run of 3
    r = align_and_score(BASE, b)
    assert r.repeat_length_forgiven == 1 and r.indel_events == 0
    assert r.identity == 1.0
    assert r.raw_identity < 1.0  # raw still shows it


def test_dinucleotide_repeat_forgiven_by_default():
    a = "GGCTCATGCCTGATCACACACGGAAGGATCATTACCGAGTTTAAAGG"
    b = a.replace("CACACAC", "CACACACAC")    # one extra CA
    r = align_and_score(a, b)
    assert r.identity == 1.0 and r.repeat_length_forgiven == 1
    hp_only = align_and_score(a, b, IdentityParams(repeat_motif_max=1))
    assert hp_only.identity < 1.0


def test_homopolymer_counted_for_sanger():
    b = BASE.replace("TTTAAAGG", "TTTAAAAGG")
    r = align_and_score(BASE, b, IdentityParams(platform="sanger"))
    assert r.indel_events == 1 and r.identity < 1.0


def test_ambiguity_match():
    i = BASE.index("CATG") + 1  # an A
    b = BASE[:i] + "R" + BASE[i + 1:]  # R = A/G
    r = align_and_score(BASE, b)
    assert r.ambiguity_matches == 1 and r.identity == 1.0
    assert align_and_score(BASE, b, RAW).identity < 1.0


def test_n_counts_as_match_by_default_and_can_be_ignored():
    i = BASE.index("CATG") + 1
    b = BASE[:i] + "N" + BASE[i + 1:]
    d = align_and_score(BASE, b)
    ig = align_and_score(BASE, b, IdentityParams(n_policy="ignore"))
    assert d.identity == 1.0 and d.scored_positions == len(BASE)
    assert ig.identity == 1.0 and ig.n_ignored == 1 and ig.scored_positions == len(BASE) - 1


def test_indel_run_counts_once_with_affine_alignment_and_by_length_as_option():
    b = BASE[:30] + "GCATG" + BASE[30:]   # a 5-bp insertion, not a homopolymer
    # the default unit-cost alignment (as in adjusted-identity) may split this insertion
    # into several gap runs; the affine option keeps it as one event
    af = align_and_score(BASE, b, IdentityParams(aligner="affine"))
    ln = align_and_score(BASE, b, IdentityParams(aligner="affine", indel_cost="length"))
    assert af.indel_events == 1
    assert ln.identity < af.identity


def test_overhangs_not_counted():
    r = align_and_score(BASE, "GGGGG" + BASE[5:] + "TTTTT")
    assert r.overlap < len(BASE) + 5


def test_lower_case_and_rna_input_normalized():
    assert align_and_score(BASE.lower(), BASE.replace("T", "U")).identity == 1.0


def test_every_range_explained():
    b = BASE[:20] + "T" + BASE[21:]
    for rng in align_and_score(BASE, b).ranges:
        assert rng.note and rng.kind in {"substitution", "indel", "complex", "repeat_length"}


# --- substitutions between two repeats (CC|T vs C|TT), rules 0.3.0 --------------

def test_boundary_substitution_forgiven_by_default_and_reported():
    r = score_alignment("GATCCTGAT", "GATCTTGAT")
    assert r.identity == 1.0                        # MycoBLAST: two repeat-length shifts
    assert r.boundary_substitutions_forgiven == 1
    assert r.repeat_length_forgiven == 0
    assert r.ranges[0].kind == "repeat_boundary" and r.ranges[0].forgiven
    assert r.identity_boundary_counted == pytest.approx(1 - 1 / 9)
    assert "if counted" in r.summary()


def test_boundary_substitution_counted_when_option_on():
    on = IdentityParams(count_boundary_substitutions=True)
    r = score_alignment("GATCCTGAT", "GATCTTGAT", on)
    assert r.identity == pytest.approx(1 - 1 / 9)
    assert r.boundary_substitutions_forgiven == 0 and r.ranges[0].kind == "substitution"
    assert r.identity_boundary_counted is None
    assert not on.is_default()


def test_plain_substitution_next_to_repeat_is_not_a_boundary_case():
    r = score_alignment("GATCCAGAT", "GATCGAGAT")   # C vs G: only one side extends a repeat
    assert r.boundary_substitutions_forgiven == 0 and r.identity_boundary_counted is None
    assert r.edits == 1


def test_same_sequence_allows_compatible_ambiguity_codes():
    """Three Ramaria sp. 'PNW10' records differ only at Y against C: one sequence, one tip (rules 0.10.0)."""
    from mycoview_placement.identity import same_sequence
    assert same_sequence("ACGTCA", "ACGTYA") and same_sequence("acgtca", "ACGTCA")
    assert not same_sequence("ACGTCA", "ACGTRA")      # R = A/G: not compatible with C
    assert not same_sequence("ACGTCA", "ACGTC")       # different length
