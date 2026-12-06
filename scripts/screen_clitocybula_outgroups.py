"""Identity screen of the Clitocybula refset against the outgroup candidates.

For every refset row: identity to the C. lacerata neotype (MK713541.1), to the
nearest Megacollybia candidate (M. rodmanii holotype EU623761.1, M. platyphylla
EU623712.1) and to Hydropus fuliginarius (OP643427.1). Default identity
(rules 0.2.0, matches adjusted-identity 0.2.11; needs PR #1's identity module).

This is a pairwise screen, not a phylogeny. It answers one question: which rows
look closer to a candidate outgroup than to the type of the genus, so a curator
can decide before the tree is rooted.

Run: python scripts/screen_clitocybula_outgroups.py
"""
from __future__ import annotations

import csv
from pathlib import Path

from mycoview_placement.identity import IdentityParams, align_and_score

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / "reference-data/clitocybula"


def main() -> None:
    refs = list(csv.DictReader(open(D / "refset.tsv"), delimiter="\t"))
    og = {r["seq_id"]: r for r in csv.DictReader(open(D / "outgroup_candidates.tsv"), delimiter="\t")}
    neo = next(r["sequence"] for r in refs if r["seq_id"] == "genbank:MK713541.1")
    mega = [og["genbank:EU623761.1"]["sequence"], og["genbank:EU623712.1"]["sequence"]]
    hyd = og["genbank:OP643427.1"]["sequence"]
    p = IdentityParams()
    with open(D / "outgroup_screen.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["seq_id", "name", "length", "id_lacerata_neotype", "id_megacollybia", "id_hydropus",
                    "closer_to_outgroup", "short"])
        for r in refs:
            s = r["sequence"]
            a = align_and_score(neo, s, p).identity
            m = max(align_and_score(x, s, p).identity for x in mega)
            h = align_and_score(hyd, s, p).identity
            w.writerow([r["seq_id"], r["name"], len(s), f"{a:.4f}", f"{m:.4f}", f"{h:.4f}",
                        "yes" if max(m, h) >= a else "", "yes" if len(s) < 450 else ""])


if __name__ == "__main__":
    main()
