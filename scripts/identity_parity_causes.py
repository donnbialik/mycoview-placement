"""Why rules 0.1 identity differed from adjusted-identity on the 21 Ramaria pairs.

Reproduces docs/identity_parity_causes.tsv (first recorded with the Claude Science
tools on 2026-12-05). For each pair it splits the gap between our rules 0.1 identity and
adjusted-identity 0.2.11 into: alignment (rules 0.1 scoring on adjusted-identity's
alignment), then each scoring rule, applied cumulatively in the order of ORDER.

Usage: python scripts/identity_parity_causes.py <rules-0.1 identity.py> [out.tsv]
  (get rules 0.1 with: git show 79d1881:src/mycoview_placement/identity.py > /tmp/identity_old.py)
Needs: pip install adjusted-identity==0.2.11
"""
import csv, os, sys, types
from pathlib import Path
import adjusted_identity as ai
from mycoview_placement import identity as new

ROOT = Path(__file__).resolve().parents[1]
OUT = sys.argv[2] if len(sys.argv) > 2 else ROOT / "docs" / "identity_parity_causes.tsv"
old = types.ModuleType("identity_old"); sys.modules["identity_old"] = old
exec(compile(open(sys.argv[1]).read(), "identity_old.py", "exec"), old.__dict__)

data = []
with open(ROOT / "tests" / "data" / "compat_pairs.tsv", newline="") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        a, b = r["seq_a"], r["seq_b"]
        al = ai.align_edlib_bidirectional(a, b); t = ai.align_and_score(a, b); o = old.align_and_score(a, b)
        data.append(dict(pair=r["pair_id"], ai_aln=[al["aligned_seq1"], al["aligned_seq2"]],
                         old_aln=[o.aligned_a, o.aligned_b], ai_identity=t.identity,
                         ai_edits=t.mismatches, ai_scored=t.scored_positions))
P = {"data": data}

import re
ORDER = ["n_as_match", "boundary_substitution_forgiven", "complex_range_scored_once",
         "homopolymer_gap_rule", "dinucleotide_repeat_forgiven", "substitution_run_peeled", "other"]

def range_category(r, cls, a, b):
    cols = set(cls[r.start:r.end + 1])
    gaps = bool(cols & {"I", "J"}); subs = "X" in cols
    if r.kind == "repeat_length" and not gaps:
        return "boundary_substitution_forgiven"     # e.g. CC|T vs C|TT: two homopolymer shifts
    if gaps and subs:
        return "complex_range_scored_once"
    if r.kind == "repeat_length" and gaps:
        hp_motif = all(len(set(x)) <= 1 for x in (r.allele_a, r.allele_b))
        return "homopolymer_gap_rule" if hp_motif else "dinucleotide_repeat_forgiven"
    if r.kind == "substitution":
        return "substitution_run_peeled"   # adjacent substitutions: bases extending a neighbouring repeat are peeled off first
    if r.kind == "indel":
        return "homopolymer_gap_rule"
    return "other"

def old_range_cost(r, a, b):
    """What rules 0.1 charged for the same columns: one per substituted column, one per
    gap run unless its base appears in the flanking columns of either sequence."""
    seg_a, seg_b = a[r.start:r.end + 1], b[r.start:r.end + 1]
    e = sum(x != "-" and y != "-" for x, y in zip(seg_a, seg_b))
    for row, other in ((a, b), (b, a)):
        for m in re.finditer(r"-+", row[r.start:r.end + 1]):
            s0, e0 = r.start + m.start(), r.start + m.end()
            if not old._is_homopolymer_gap(row, other, s0, e0, None):
                e += 1
    return e, e   # (edits, denominator)

rows = []
for d in P["data"]:
    oa, ob = d["old_aln"]; aa, ab = d["ai_aln"]
    s0 = old.score_alignment(oa, ob).identity                 # what rules 0.1 reported
    s1r = old.score_alignment(aa, ab)                         # rules 0.1 scoring on adjusted-identity's alignment
    s1 = s1r.identity
    full = new.score_alignment(aa, ab)
    assert full.edits == d["ai_edits"] and full.scored_positions == d["ai_scored"], d["pair"]
    cls = new._classify(aa, ab, True)
    E = s1r.substitutions + s1r.other_indels
    D = s1r.matches + s1r.substitutions + s1r.other_indels
    delta = {k: [0, 0, 0] for k in ORDER}      # dE, dD, count
    delta["n_as_match"] = [0, s1r.n_ignored, s1r.n_ignored]
    for r in full.ranges:
        oe, od = old_range_cost(r, aa, ab)
        k = range_category(r, cls, aa, ab)
        delta[k][0] += r.edits - oe; delta[k][1] += r.scored - od
        delta[k][2] += 1 if (r.edits, r.scored) != (oe, od) else 0
    assert E + sum(v[0] for v in delta.values()) == full.edits, d["pair"]
    assert D + sum(v[1] for v in delta.values()) == full.scored_positions, d["pair"]
    row = dict(pair=d["pair"], rules_0_1=round(s0 * 100, 3),
               adjusted_identity=round(d["ai_identity"] * 100, 3),
               gap_points=round((d["ai_identity"] - s0) * 100, 3),
               alignment=round((s1 - s0) * 100, 3))
    cur = 1 - E / D
    for k in ORDER:
        E += delta[k][0]; D += delta[k][1]
        row[k] = round(((1 - E / D) - cur) * 100, 3); cur = 1 - E / D
        row["n_" + k] = delta[k][2]
    row["rules_0_2"] = round(full.identity * 100, 3)
    row["exact_match"] = (full.edits, full.scored_positions) == (d["ai_edits"], d["ai_scored"])
    rows.append(row)
with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
import statistics as st
print(f"{sum(r['exact_match'] for r in rows)}/21 pairs now match adjusted-identity exactly")
print("contribution to the gap, percentage points (cumulative, in the order listed):")
for k in ["gap_points", "alignment"] + ORDER:
    v = [r[k] for r in rows]
    c = sum(r.get("n_" + k, 0) for r in rows)
    print(f"  {k:32s} mean {st.mean(v):+.3f}  range {min(v):+.3f} to {max(v):+.3f}" + (f"  ({c} ranges)" if k in ORDER else ""))
cols = ["pair", "rules_0_1", "adjusted_identity", "gap_points", "alignment"] + ORDER
print("\t".join(cols)); [print("\t".join(str(r[c]) for c in cols)) for r in rows]
