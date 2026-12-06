"""Command line for the MycoView placement tool.

    mycoview-placement version
    mycoview-placement identity QUERY.fasta REFS.fasta [--top 5] [--count-boundary-substitutions]

`identity` gives the adjusted identity (rules as in docs/methods.md, matching
MycoBLAST/adjusted-identity by default) of the first sequence in QUERY.fasta to every
sequence in REFS.fasta, best first, as tab-separated text.

The tree, placement and benchmark steps are still scripts (scripts/*.py) while the
pipeline is a prototype.
"""
from __future__ import annotations

import argparse
import sys

from . import RULES_VERSION, __version__
from .identity import IdentityParams, align_and_score


def read_fasta(path: str) -> list[tuple[str, str]]:
    out, name, buf = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    out.append((name, "".join(buf)))
                name, buf = line[1:].split()[0] if line[1:].strip() else "", []
            elif line:
                buf.append(line)
    if name is not None:
        out.append((name, "".join(buf)))
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="mycoview-placement", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("version", help="package and rules versions")
    p = sub.add_parser("identity", help="adjusted identity of a query to reference sequences")
    p.add_argument("query")
    p.add_argument("refs")
    p.add_argument("--top", type=int, default=0, help="show only the best N (default: all)")
    p.add_argument("--count-boundary-substitutions", action="store_true",
                   help="count substitutions between two repeats instead of forgiving them (off by default)")
    a = ap.parse_args(argv)

    if a.cmd == "version":
        print(f"mycoview-placement {__version__} (identity rules {RULES_VERSION})")
        return 0

    q = read_fasta(a.query)
    if not q:
        print(f"no sequence in {a.query}", file=sys.stderr)
        return 1
    qname, qseq = q[0]
    params = IdentityParams(count_boundary_substitutions=a.count_boundary_substitutions)
    rows = []
    for name, seq in read_fasta(a.refs):
        r = align_and_score(qseq, seq, params)
        rows.append((r.identity, r.coverage_a, name, r))
    rows.sort(key=lambda x: (-x[0], -x[1]))
    if a.top:
        rows = rows[:a.top]
    print("query\treference\tadjusted_identity\traw_identity\tquery_covered\tedits\tscored_positions\tforgiven_boundary_identity")
    for ident, cov, name, r in rows:
        b = "" if r.identity_boundary_counted is None else f"{r.identity_boundary_counted:.4f}"
        print(f"{qname}\t{name}\t{ident:.4f}\t{r.raw_identity:.4f}\t{cov:.3f}\t{r.edits}\t{r.scored_positions}\t{b}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
