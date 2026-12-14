"""Adjusted and raw identity between two ITS sequences.

Default settings reproduce MycoBLAST-style adjusted identity (Stephen Russell,
Mycota Lab) exactly as Josh Walker's adjusted-identity package computes it
(checked against adjusted-identity 0.2.11 in tests/test_identity_compat.py). This
is our own implementation of the same published method, so we can explain every
step and report more than one number, but its default output must not differ.

How the default works, step by step
-----------------------------------
1. **Align.** Unit-cost edit-distance alignment with edlib, in the same two-pass
   "bidirectional" semi-global form adjusted-identity uses: align the reverse
   complements to find a leading overhang, trim it, then align forwards.
2. **Score only the overlap.** Columns before the first and after the last column
   where both sequences have a base are not scored (terminal overhangs are not
   differences).
3. **Classify columns.** Same base = match. Ambiguity codes that share a base with
   the other symbol (R vs A, N vs anything) also count as a match.
4. **Group differences into variant ranges.** A variant range is a maximal run of
   adjacent non-matching columns (substitutions and gaps together).
5. **Forgive repeat-length differences.** Inside each range, bases that only extend
   the repeat next to it (a homopolymer like AAA->AAAA, or a dinucleotide repeat
   like ATAT->ATATAT) are peeled off as "extensions". What is left is the core.
   A substitution between two repeats (CC|T vs C|TT) peels away completely: it is
   read as each repeat being one base longer. Such ranges are labelled
   "repeat_boundary" and the result also gives the identity if they were counted.
6. **Count edits per range.** If neither side has a core: 0 edits. If one side has
   a core: 1 edit (any length, indel normalization). If both do: one edit per
   differing base in the overlap of the two cores plus 1 for any length difference.
7. **Identity = 1 - edits / scored positions**, where scored positions are the
   match columns plus what each range contributes.

Options, all OFF by default and reported separately so users never see two
"identities" for the same pair:

* ``indel_cost="length"``  each extra base of an indel counts (not one per event)
* ``platform="sanger"``    no repeat-length forgiveness (homopolymer=False)
* ``hp_max_len``           only forgive homopolymer differences in runs up to this length
* ``n_policy="ignore"``    leave N columns out of the score instead of counting them as matches
* ``aligner="affine"``     Biopython affine-gap alignment instead of edlib unit cost
* ``count_boundary_substitutions=True``  a substitution between two repeats counts
                           as one difference instead of being forgiven (rules 0.3.0)

Raw identity, coverage and a list of every variant range (with why it was or was
not counted) are always returned, because the adjusted number alone can hide real
differences.

Deliberate differences from adjusted-identity (documented in docs/methods.md):
input is upper-cased, whitespace removed and U read as T before alignment
(adjusted-identity aligns case-sensitively, so a lower-case sequence scores 0);
and with repeat forgiveness turned off we still compare cores base by base,
where adjusted-identity counts any non-empty range as one edit.

TODO (rules 0.4): ITS1/5.8S/ITS2 breakdown via ITSx coordinates.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field, asdict

import edlib

IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}
STANDARD = set("ACGT")
_COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN-", "TGCAYRSWMKVHDBN-")

# Column classes
MATCH, SAME_AMBIG, EQUIV, MISMATCH, GAP_A, GAP_B = "M", "N", "Q", "X", "I", "J"
_MATCHLIKE = {MATCH, SAME_AMBIG, EQUIV}
_CONTEXT_OK = {MATCH, SAME_AMBIG}   # repeat context is read only where both hold the same symbol


@dataclass
class IdentityParams:
    homopolymer: bool = True           # forgive repeat-length differences
    repeat_motif_max: int = 2          # 1 = homopolymers only, 2 = also dinucleotide repeats
    hp_max_len: int | None = None      # None = any homopolymer length is forgiven
    ambiguity: bool | str = True       # True: codes sharing a base match (R~A, R~S)
                                       # False: a base matches a code containing it, but
                                       #   two different codes never match (adjusted-identity's
                                       #   handle_iupac_overlap=False)
                                       # "none": only identical bases match
    indel_cost: str = "event"          # "event" (MycoBLAST) or "length"
    n_policy: str = "match"            # "match" (adjusted-identity) or "ignore"
    aligner: str = "edlib"             # "edlib" (adjusted-identity) or "affine"
    platform: str | None = None        # None, "ont" or "sanger"
    count_boundary_substitutions: bool = False
                                       # False (adjusted-identity): a substitution between
                                       #   two repeats (CC|T vs C|TT) is read as two
                                       #   repeat-length shifts and forgiven
                                       # True: it counts as a substitution

    def effective(self) -> "IdentityParams":
        p = IdentityParams(**asdict(self))
        if p.platform == "sanger":
            p.homopolymer = False
        return p

    def is_default(self) -> bool:
        return self.effective() == IdentityParams()


RAW = IdentityParams(homopolymer=False, ambiguity="none", indel_cost="length")


@dataclass
class VariantRange:
    """One run of adjacent non-matching columns, and how it was scored."""
    start: int                 # first column (in the full alignment)
    end: int                   # last column, inclusive
    allele_a: str              # bases of sequence a in the range (gaps removed)
    allele_b: str
    core_a: str                # what is left after repeat extensions are peeled off
    core_b: str
    edits: int
    scored: int
    kind: str                  # "substitution", "indel", "repeat_length", "complex",
                               # "repeat_boundary" (a substitution between two repeats, forgiven)
    note: str                  # plain-language reason, for learners

    @property
    def forgiven(self) -> bool:
        return self.edits == 0


@dataclass
class IdentityResult:
    identity: float                  # adjusted, 0..1
    raw_identity: float              # identical columns / overlap columns
    coverage_a: float
    coverage_b: float
    overlap: int                     # columns in the scored region
    edits: int                       # numerator of 1 - identity
    scored_positions: int            # denominator
    matches: int                     # match columns (exact + ambiguity)
    substitutions: int               # mismatched columns in the overlap (as observed)
    ambiguity_matches: int
    n_ignored: int                   # N columns left out (n_policy="ignore" only)
    ranges: list[VariantRange] = field(default_factory=list)
    aligned_a: str = ""
    aligned_b: str = ""
    params: dict = field(default_factory=dict)
    identity_boundary_counted: float | None = None
                                     # identity if substitutions between repeats were
                                     # counted; None when none were forgiven

    @property
    def repeat_length_forgiven(self) -> int:
        return sum(r.kind == "repeat_length" for r in self.ranges)

    @property
    def boundary_substitutions_forgiven(self) -> int:
        """Substitutions between two repeats that were forgiven (CC|T vs C|TT)."""
        return sum(r.kind == "repeat_boundary" for r in self.ranges)

    @property
    def indel_events(self) -> int:
        return sum(r.kind in ("indel", "complex") and r.edits > 0 for r in self.ranges)

    @property
    def substitution_edits(self) -> int:
        return sum(r.edits for r in self.ranges if r.kind == "substitution")

    # names kept from rules 0.1 for callers that used them
    @property
    def homopolymer_indels(self) -> int:
        return self.repeat_length_forgiven

    @property
    def other_indels(self) -> int:
        return self.indel_events

    def summary(self) -> str:
        out = (f"adjusted {self.identity:.2%} ({self.edits} edits / {self.scored_positions} positions) · "
               f"raw {self.raw_identity:.2%} · {self.substitutions} substituted bases, "
               f"{self.indel_events} indel events, {self.repeat_length_forgiven} repeat-length "
               f"differences forgiven · overlap {self.overlap} bp")
        if self.boundary_substitutions_forgiven:
            out += (f" · {self.boundary_substitutions_forgiven} substitution(s) between repeats forgiven"
                    f" ({self.identity_boundary_counted:.2%} if counted)")
        return out


# --------------------------------------------------------------------------- input

def _clean(s: str) -> str:
    return re.sub(r"\s+", "", s).upper().replace("U", "T")


def _revcomp(s: str) -> str:
    return s.translate(_COMPLEMENT)[::-1]


def _equivalent(x: str, y: str, ambiguity: bool | str) -> bool:
    if ambiguity == "none":
        return x == y and x in STANDARD   # only identical standard bases match
    if x == y:
        return True
    sx, sy = set(IUPAC.get(x, x)), set(IUPAC.get(y, y))
    if not (sx & sy):
        return False
    if ambiguity is True:
        return True
    # without intersection matching, a base still matches a code that contains it
    return len(sx) == 1 or len(sy) == 1


def same_sequence(a: str, b: str) -> bool:
    """Two sequences are the same if they have the same length and every position agrees, an ambiguity code
    counting as agreeing with any base it allows (Y with C or T), as adjusted identity scores them. Used to give
    identical copies one tree tip; a read with Y where another has C is the same sequence, not a new one."""
    a, b = a.upper(), b.upper()
    if a == b:
        return True
    return len(a) == len(b) and all(x == y or _equivalent(x, y, True) for x, y in zip(a, b))


# ----------------------------------------------------------------------- alignment

def _expand(cigar: str, query: str, target: str, t_start: int) -> tuple[str, str]:
    qa, ta, qi, ti = [], [], 0, t_start
    for n, op in re.findall(r"(\d+)([=XID])", cigar):
        n = int(n)
        if op in "=X":
            qa.append(query[qi:qi + n]); ta.append(target[ti:ti + n]); qi += n; ti += n
        elif op == "D":     # gap in query
            qa.append("-" * n); ta.append(target[ti:ti + n]); ti += n
        else:               # "I": gap in target
            qa.append(query[qi:qi + n]); ta.append("-" * n); qi += n
    return "".join(qa), "".join(ta)


def _trailing_gap(cigar: str) -> tuple[int, str] | None:
    """Length and type ('D' or 'I') of a pure run of one gap type at the end of a CIGAR."""
    ops = re.findall(r"(\d+)([=XID])", cigar)
    length, kind = 0, None
    for n, op in reversed(ops):
        if op not in "DI":
            break
        if kind is None:
            kind = op
        elif op != kind:
            return None
        length += int(n)
    return (length, kind) if length else None


def align_edlib(a: str, b: str) -> tuple[str, str] | None:
    """Two-pass semi-global unit-cost alignment (edlib HW), as adjusted-identity does it.

    Semi-global (HW) mode lets the target overhang at both ends for free but not the
    query. Aligning the reverse complements first finds whether one sequence has a
    leading overhang the other lacks; that overhang is trimmed and re-attached as
    gaps after the forward alignment.
    """
    if not a or not b:
        return None
    ra, rb = _revcomp(a), _revcomp(b)
    res = edlib.align(ra, rb, mode="HW", task="path")
    if res["editDistance"] == -1:
        return None
    trim_a = trim_b = 0
    tg = _trailing_gap(res["cigar"] or "")
    if tg:
        n, kind = tg
        if kind == "D":
            trim_b = n
        else:
            trim_a = n
        if trim_a >= len(a) or trim_b >= len(b):
            return None
    ca, cb = a[trim_a:], b[trim_b:]
    res = edlib.align(ca, cb, mode="HW", task="path")
    if res["editDistance"] == -1:
        return None
    s, e = res["locations"][0]
    s = s or 0
    xa, xb = _expand(res["cigar"], ca, cb, s)
    # re-attach the parts of b outside the HW hit, then the trimmed prefix
    xa, xb = "-" * s + xa, cb[:s] + xb
    tail = len(cb) - 1 - e
    if tail > 0:
        xa, xb = xa + "-" * tail, xb + cb[e + 1:]
    if trim_a:
        xa, xb = a[:trim_a] + xa, "-" * trim_a + xb
    elif trim_b:
        xa, xb = "-" * trim_b + xa, b[:trim_b] + xb
    return xa, xb


def align_affine(a: str, b: str) -> tuple[str, str]:
    """Option: affine-gap global alignment with free end gaps (rules 0.1 aligner)."""
    from Bio.Align import PairwiseAligner
    al = PairwiseAligner()
    al.mode = "global"
    al.match_score, al.mismatch_score = 2, -3
    al.open_gap_score, al.extend_gap_score = -5, -2
    al.end_insertion_score = al.end_deletion_score = 0
    aln = al.align(a, b)[0]
    return aln[0], aln[1]


# ------------------------------------------------------------------------- scoring

def _classify(a: str, b: str, ambiguity: bool) -> list[str]:
    out = []
    for x, y in zip(a, b):
        if x == "-" and y == "-":
            out.append("D")
        elif x == "-":
            out.append(GAP_A)
        elif y == "-":
            out.append(GAP_B)
        elif x == y and (x in STANDARD or ambiguity != "none"):
            out.append(MATCH if x in STANDARD else SAME_AMBIG)
        elif _equivalent(x, y, ambiguity):
            out.append(EQUIV)
        else:
            out.append(MISMATCH)
    return out


def _context(cls: list[str], a: str, pos: int, step: int, k: int, lo: int, hi: int) -> str | None:
    """Up to k bases from matching columns next to a range (read from sequence a)."""
    chars, p = [], pos
    while len(chars) < k and lo <= p <= hi:
        c = cls[p]
        if c in _CONTEXT_OK:
            chars.append(a[p])
        elif c != "D":
            break
        p += step
    if not chars:
        return None
    return "".join(chars if step > 0 else reversed(chars))


def _peel(allele: str, left: str | None, right: str | None, kmax: int,
          ambiguity: bool) -> tuple[int, int, int, int]:
    """Peel repeat extensions off an allele: (left_n, right_n, left_motif, right_motif)."""
    n = len(allele)
    if n == 0 or kmax < 1:
        return 0, 0, 0, 0

    def run(chunks_from_left: bool, ctx: str, start: int, stop: int) -> tuple[int, int]:
        for m in range(min(kmax, len(ctx)), 0, -1):
            motif = ctx[-m:] if chunks_from_left else ctx[:m]
            if len(set(motif)) == 1:          # AA is really a homopolymer
                motif, m = motif[0], 1
            used = 0
            if chunks_from_left:
                p = start
                while p + m <= stop and all(_equivalent(x, y, ambiguity)
                                            for x, y in zip(allele[p:p + m], motif)):
                    used += m; p += m
            else:
                p = stop
                while p - m >= start and all(_equivalent(x, y, ambiguity)
                                             for x, y in zip(allele[p - m:p], motif)):
                    used += m; p -= m
            if used:
                return used, m
        return 0, 0

    ln = lm = rn = rm = 0
    if left:
        ln, lm = run(True, left, 0, n)
    if right:
        rn, rm = run(False, right, ln, n)
    return ln, rn, lm, rm


def _hp_run_len(row: str, s: int, e: int, base: str) -> int:
    left = row[:s].replace("-", "")
    right = row[e + 1:].replace("-", "")
    return (len(left) - len(left.rstrip(base)) + row[s:e + 1].count(base)
            + len(right) - len(right.lstrip(base)))


def _score_core(core_a: str, core_b: str, shape: str, events: bool,
                ambiguity: bool | str) -> tuple[int, int]:
    """Edits and scored positions for two unpeeled cores that both hold bases."""
    short, long_ = sorted((core_a, core_b), key=len)
    ns = sum(not _equivalent(x, y, ambiguity) for x, y in zip(core_a, core_b))
    d = len(long_) - len(short)
    ind = (1 if d else 0) if events else d
    return ns + ind, len(short) + ind


def score_alignment(a: str, b: str, params: IdentityParams | None = None,
                    len_a: int | None = None, len_b: int | None = None) -> IdentityResult:
    """Score two aligned rows of equal length ('-' for gaps)."""
    p = (params or IdentityParams()).effective()
    if len(a) != len(b):
        raise ValueError("aligned rows differ in length")
    cls = _classify(a, b, p.ambiguity)
    both = [i for i, c in enumerate(cls) if c not in (GAP_A, GAP_B, "D")]
    lo, hi = (both[0], both[-1]) if both else (0, len(a) - 1)

    n_ignored = 0
    if p.n_policy == "ignore":
        for i in range(lo, hi + 1):
            if cls[i] == EQUIV and "N" in (a[i], b[i]):
                cls[i] = "D"          # behaves like an empty column
                n_ignored += 1

    matches = sum(1 for i in range(lo, hi + 1) if cls[i] in _MATCHLIKE)
    amb = sum(1 for i in range(lo, hi + 1) if cls[i] in (SAME_AMBIG, EQUIV))
    kmax = p.repeat_motif_max if p.homopolymer else 0
    events = p.indel_cost != "length"

    ranges: list[VariantRange] = []
    edits = scored = subs = 0
    alt_edits = alt_scored = 0       # the same, with boundary substitutions counted
    i = lo
    first_match = next((j for j in range(lo, hi + 1) if cls[j] in _MATCHLIKE), hi + 1)
    while i <= hi:
        if cls[i] in _MATCHLIKE or cls[i] == "D":
            i += 1
            continue
        s = i
        while i <= hi and cls[i] not in _MATCHLIKE and cls[i] != "D":
            i += 1
        e = i - 1
        al_a, al_b = a[s:e + 1].replace("-", ""), b[s:e + 1].replace("-", "")
        left = _context(cls, a, s - 1, -1, max(kmax, 1), lo, hi) if first_match < s else None
        right = _context(cls, a, e + 1, +1, max(kmax, 1), lo, hi) if e < hi else None
        la, ra, lma, rma = _peel(al_a, left, right, kmax, p.ambiguity)
        lb, rb, lmb, rmb = _peel(al_b, left, right, kmax, p.ambiguity)
        core_a, core_b = al_a[la:len(al_a) - ra], al_b[lb:len(al_b) - rb]

        # option: only forgive homopolymer runs up to hp_max_len
        if p.hp_max_len is not None and (not core_a or not core_b):
            hp_bases = {x[0] for x, m, c in ((al_a, lma, la), (al_b, lmb, lb)) if m == 1 and c} | \
                       {x[-1] for x, m, c in ((al_a, rma, ra), (al_b, rmb, rb)) if m == 1 and c}
            if any(min(_hp_run_len(a, s, e, h), _hp_run_len(b, s, e, h)) > p.hp_max_len
                   for h in hp_bases):
                core_a, core_b = al_a, al_b

        cols = set(cls[s:e + 1]) - {"D"}
        shape = ("substitution" if cols <= {MISMATCH} else
                 "indel" if MISMATCH not in cols else "complex")
        subs += cls[s:e + 1].count(MISMATCH)
        # Both sides fully peeled although they hold different bases: a substitution
        # read as two repeat-length shifts (CC|T vs C|TT).
        boundary = bool(al_a and al_b and not core_a and not core_b and MISMATCH in cols)
        if boundary:
            ced, csc = _score_core(al_a, al_b, shape, events, p.ambiguity)
            alt_edits += ced
            alt_scored += csc
            if p.count_boundary_substitutions:
                core_a, core_b = al_a, al_b
        if boundary and not p.count_boundary_substitutions:
            ed, sc, kind, note = 0, 0, "repeat_boundary", (
                f"{al_a} vs {al_b} sits between two repeats, so it can be read as each repeat "
                "being one base longer, which is a common sequencing error. Not counted "
                "(MycoBLAST's rule). If it is a real substitution, it would count as one difference.")
        elif not core_a and not core_b:
            ed, sc, kind, note = 0, 0, "repeat_length", (
                "Only the length of a repeat differs (e.g. AAA vs AAAA); not counted.")
        elif not core_a or not core_b:
            core = core_a or core_b
            ed = sc = 1 if events else len(core)
            kind = shape
            if shape == "substitution":
                note = ("A substitution next to a repeat: one side extends the repeat, the other "
                        "carries the extra base; counted.")
            else:
                note = (f"{len(core)} base(s) present in one sequence only; "
                        + ("counted as one event." if events else "each base counted."))
        elif core_a == core_b:
            ed, sc, kind, note = 0, len(core_a), "repeat_length", (
                "Same bases once repeat-length differences are set aside; not counted.")
        else:
            short, long_ = sorted((core_a, core_b), key=len)
            ns = sum(not _equivalent(x, y, p.ambiguity) for x, y in zip(core_a, core_b))
            d = len(long_) - len(short)
            ed, sc = _score_core(core_a, core_b, shape, events, p.ambiguity)
            kind = shape
            note = (f"{ns} differing base(s)" + (f" plus a {d}-base length difference" if d else "")
                    + "; counted.")
            if boundary:
                note += " (A substitution between two repeats, counted because the option is on.)"
        edits += ed
        scored += sc
        if not boundary:
            alt_edits += ed
            alt_scored += sc
        ranges.append(VariantRange(s, e, al_a, al_b, core_a, core_b, ed, sc, kind, note))

    scored += matches
    alt_scored += matches
    identity = 1.0 - edits / scored if scored else 1.0
    n_boundary = sum(r.kind == "repeat_boundary" for r in ranges)
    identity_boundary_counted = ((1.0 - alt_edits / alt_scored if alt_scored else 1.0)
                                 if n_boundary else None)
    region_a, region_b = a[lo:hi + 1], b[lo:hi + 1]
    overlap = hi - lo + 1 if both else 0
    ident = sum(1 for x, y in zip(region_a, region_b) if x == y and x in STANDARD)
    la_ = len_a or len(a.replace("-", ""))
    lb_ = len_b or len(b.replace("-", ""))
    return IdentityResult(
        identity=identity, raw_identity=ident / overlap if overlap else 0.0,
        coverage_a=len(region_a.replace("-", "")) / la_ if la_ else 0.0,
        coverage_b=len(region_b.replace("-", "")) / lb_ if lb_ else 0.0,
        overlap=overlap, edits=edits, scored_positions=scored, matches=matches,
        substitutions=subs, ambiguity_matches=amb, n_ignored=n_ignored, ranges=ranges,
        aligned_a=a, aligned_b=b, params=asdict(p),
        identity_boundary_counted=identity_boundary_counted,
    )


def align_and_score(seq_a: str, seq_b: str,
                    params: IdentityParams | None = None) -> IdentityResult:
    """Align two raw sequences and score the overlap."""
    p = (params or IdentityParams()).effective()
    sa, sb = _clean(seq_a), _clean(seq_b)
    aln = align_affine(sa, sb) if p.aligner == "affine" else align_edlib(sa, sb)
    if aln is None:
        return IdentityResult(0.0, 0.0, 0.0, 0.0, 0, 0, 0, 0, 0, 0, 0, params=asdict(p))
    return score_alignment(aln[0], aln[1], p, len(sa), len(sb))
