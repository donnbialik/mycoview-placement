"""Adjusted and raw identity between two ITS sequences.

Default settings follow the MycoBLAST approach (Stephen Russell, Mycota Lab):

* differences in homopolymer run length are ignored (AAA vs AAAA)
* ambiguity codes that share a base count as a match (R vs A); N is left out
* a contiguous run of gaps counts as ONE difference (indel normalization)
* only the overlap is scored (terminal overhangs are not differences)

The default output is meant to agree with MycoBLAST / adjusted-identity on a shared
test set (see tests/test_identity_compat.py). Options that go beyond it are OFF by
default and are reported separately, so users never see two "identities" for the
same pair:

* ``indel_cost="length"``  each gapped base counts (instead of one per run)
* ``hp_max_len``           only forgive homopolymer differences up to this length
* ``platform``             "ont" keeps homopolymer forgiveness; "sanger" turns it off

Raw identity, coverage and a breakdown of every difference are always returned,
because the adjusted number alone can hide real differences.

TODO (rules 0.2): repeat-motif adjustment (ATATAT vs ATATATAT); ITS1/5.8S/ITS2
breakdown via ITSx coordinates.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field, asdict

from Bio.Align import PairwiseAligner

IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T", "U": "T",
    "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}


@dataclass
class IdentityParams:
    homopolymer: bool = True
    hp_max_len: int | None = None      # None = any length is forgiven
    ambiguity: bool = True
    indel_cost: str = "event"          # "event" (MycoBLAST) or "length"
    platform: str | None = None        # None, "ont" or "sanger"

    def effective(self) -> "IdentityParams":
        p = IdentityParams(**asdict(self))
        if p.platform == "sanger":
            p.homopolymer = False
        return p


RAW = IdentityParams(homopolymer=False, ambiguity=False, indel_cost="length")


@dataclass
class IndelEvent:
    in_seq: str          # which sequence carries the gap: "a" or "b"
    position: int        # column in the trimmed alignment
    length: int
    bases: str           # the bases present in the other sequence
    homopolymer: bool


@dataclass
class IdentityResult:
    identity: float                  # adjusted, 0..1
    raw_identity: float              # identical columns / overlap columns
    coverage_a: float
    coverage_b: float
    overlap: int
    matches: int
    substitutions: int
    ambiguity_matches: int
    n_ignored: int
    indels: list[IndelEvent] = field(default_factory=list)
    aligned_a: str = ""
    aligned_b: str = ""
    params: dict = field(default_factory=dict)

    @property
    def homopolymer_indels(self) -> int:
        return sum(e.homopolymer for e in self.indels)

    @property
    def other_indels(self) -> int:
        return sum(not e.homopolymer for e in self.indels)

    def summary(self) -> str:
        return (f"adjusted {self.identity:.2%} · raw {self.raw_identity:.2%} · "
                f"{self.substitutions} substitutions, {self.other_indels} indels "
                f"({sum(e.length for e in self.indels if not e.homopolymer)} bases), "
                f"{self.homopolymer_indels} homopolymer indels ignored · "
                f"overlap {self.overlap} bp")


def _aligner() -> PairwiseAligner:
    al = PairwiseAligner()
    al.mode = "global"
    al.match_score = 2
    al.mismatch_score = -3
    al.open_gap_score = -5
    al.extend_gap_score = -2
    # free end gaps: only the overlap is compared
    al.end_insertion_score = 0
    al.end_deletion_score = 0
    return al


_ALIGNER = _aligner()


def _clean(s: str) -> str:
    return re.sub(r"\s+", "", s).upper().replace("U", "T")


def _is_homopolymer_gap(gapped: str, other: str, start: int, end: int,
                        max_len: int | None) -> bool:
    ins = other[start:end]
    if len(set(ins)) != 1:
        return False
    if max_len is not None and len(ins) > max_len:
        return False
    base = ins[0]
    left = start - 1
    right = end
    flank = []
    if left >= 0:
        flank += [gapped[left], other[left]]
    if right < len(other):
        flank += [gapped[right], other[right]]
    return base in flank


def score_alignment(a: str, b: str, params: IdentityParams | None = None,
                    len_a: int | None = None, len_b: int | None = None) -> IdentityResult:
    """Score two aligned rows of equal length ('-' for gaps)."""
    p = (params or IdentityParams()).effective()
    if len(a) != len(b):
        raise ValueError("aligned rows differ in length")
    # trim to the overlap
    i, j = 0, len(a)
    while i < j and (a[i] == "-" or b[i] == "-"):
        i += 1
    while j > i and (a[j - 1] == "-" or b[j - 1] == "-"):
        j -= 1
    a, b = a[i:j], b[i:j]

    matches = subs = amb = nign = ident = 0
    for x, y in zip(a, b):
        if x == "-" or y == "-":
            continue
        if x == y and x != "N":
            matches += 1
            ident += 1
        elif "N" in (x, y):
            nign += 1
        elif p.ambiguity and set(IUPAC.get(x, "ACGT")) & set(IUPAC.get(y, "ACGT")):
            matches += 1
            amb += 1
        else:
            subs += 1

    events: list[IndelEvent] = []
    for row, other, tag in ((a, b, "a"), (b, a, "b")):
        for m in re.finditer(r"-+", row):
            s, e = m.start(), m.end()
            hp = p.homopolymer and _is_homopolymer_gap(row, other, s, e, p.hp_max_len)
            events.append(IndelEvent(tag, s, e - s, other[s:e], hp))
    events.sort(key=lambda ev: ev.position)

    counted = [ev for ev in events if not ev.homopolymer]
    indel_diffs = (sum(ev.length for ev in counted) if p.indel_cost == "length"
                   else len(counted))
    denom = matches + subs + indel_diffs
    identity = matches / denom if denom else 0.0

    overlap = len(a)
    raw = ident / overlap if overlap else 0.0
    la = len_a or len(a.replace("-", ""))
    lb = len_b or len(b.replace("-", ""))
    return IdentityResult(
        identity=identity, raw_identity=raw,
        coverage_a=len(a.replace("-", "")) / la if la else 0.0,
        coverage_b=len(b.replace("-", "")) / lb if lb else 0.0,
        overlap=overlap, matches=matches, substitutions=subs,
        ambiguity_matches=amb, n_ignored=nign, indels=events,
        aligned_a=a, aligned_b=b, params=asdict(p),
    )


def align_and_score(seq_a: str, seq_b: str,
                    params: IdentityParams | None = None) -> IdentityResult:
    """Align two raw sequences (free end gaps) and score the overlap."""
    sa, sb = _clean(seq_a), _clean(seq_b)
    aln = _ALIGNER.align(sa, sb)[0]
    return score_alignment(aln[0], aln[1], params, len(sa), len(sb))
