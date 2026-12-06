"""Borrow labelled neighbours (and an outgroup row) for a new genus from a genus already built.

A reference tree needs close relatives from other genera, so that look-alike samples land
beside their real relatives (spec, Tree building). Once one genus is built, its curated data
can supply them for the next:

- one reference per documented described species of the source genus (types first, then
  published, vouchered expert, unvouchered expert; longest ITS breaks ties);
- every row of the source genus's own neighbour files (e.g. Gerronema/Trogia for Clitocybula).

They go to reference-data/<genus>/neighbour_lineages.tsv, each with a note saying where it
came from. The outgroup row(s) named in the new genus's genus.json are copied to
outgroup_candidates.tsv and left out of the neighbours. Neighbours never count as support.

Run: python scripts/make_neighbours.py --genus megacollybia --source clitocybula
"""
from __future__ import annotations

import argparse
import csv
import sys
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from mycoview_placement.genus import load_genus  # noqa: E402
from mycoview_placement.provenance import Provenance, counts_as_support  # noqa: E402

COLUMNS = ["seq_id", "name", "provenance", "specimen", "source_url", "curator", "note", "sequence"]
RANK = {"type": 0, "published": 1, "expert_vouchered": 2, "expert_unvouchered": 3}


def read_tsv(p):
    return list(csv.DictReader(open(p, newline=""), delimiter="\t"))


def firm(name):
    w = name.split()
    return len(w) == 2 and "'" not in name and w[1] not in ("sp.", "cf.", "aff.")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genus", required=True)
    ap.add_argument("--source", required=True, help="a genus already built (has tree/tips.tsv)")
    ap.add_argument("--decided-by", default=f"Claude, {date.today()}, pending curator review")
    a = ap.parse_args()
    G, S = load_genus(a.genus), load_genus(a.source)

    refs = {r["seq_id"]: r for r in read_tsv(S.path("refset.tsv"))}
    for f in S.neighbour_paths() + [S.path("outgroup_candidates.tsv")]:
        for r in read_tsv(f):
            refs.setdefault(r["seq_id"], r)
    corr = ({r["seq_id"]: r["corrected_name"] for r in read_tsv(S.path("name_corrections.tsv"))}
            if S.path("name_corrections.tsv").exists() else {})
    its = {}
    key = None
    for line in open(S.path("tree", "its.fasta")):
        line = line.strip()
        if line.startswith(">"):
            key = line[1:]
        elif key:
            its[key] = its.get(key, "") + line
    tips = read_tsv(S.path("tree", "tips.tsv"))

    best = {}
    for t in tips:
        name = corr.get(t["seq_id"], t["name"])
        if t["role"] != "ingroup" or not firm(name) or not counts_as_support(Provenance(t["provenance"])):
            continue
        k = (RANK.get(t["provenance"], 9), -len(its.get(t["tip_label"], "")), t["seq_id"])
        if name not in best or k < best[name][0]:
            best[name] = (k, t)

    outgroup = set(G.outgroup)
    rows, og_rows = [], []
    for name, (_, t) in sorted(best.items()):
        r = dict(refs[t["seq_id"]], name=name)
        r["curator"] = a.decided_by
        r["note"] = (f"neighbour from the {S.name} reference set: one documented reference per species "
                     f"({t['provenance']}); " + r["note"])
        (og_rows if r["seq_id"] in outgroup else rows).append(r)
    for f in S.neighbour_paths():
        for r in read_tsv(f):
            r = dict(r, curator=r.get("curator") or a.decided_by)
            r["note"] = f"neighbour carried over from {S.name}'s neighbour list ({f.name}); " + r["note"]
            (og_rows if r["seq_id"] in outgroup else rows).append(r)
    missing = outgroup - {r["seq_id"] for r in og_rows}
    for sid in sorted(missing):
        if sid in refs:
            og_rows.append(dict(refs[sid], curator=a.decided_by))
        else:
            sys.exit(f"outgroup {sid} not found in {S.name}'s data")
    for path, data in ((G.path("neighbour_lineages.tsv"), rows), (G.path("outgroup_candidates.tsv"), og_rows)):
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n", extrasaction="ignore")
            w.writeheader()
            w.writerows(data)
        print(f"{path.relative_to(ROOT)}: {len(data)} rows")


if __name__ == "__main__":
    main()
