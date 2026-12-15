"""Find which genus a sequence belongs to, then place it on that genus's tree.

This is the front door Donn asked for: plug in any ITS sequence and the tool works out
where it sits, instead of a person choosing the genus first.

Step 1, screen (fast): adjusted identity (the same rules as everywhere else, matching
MycoBLAST/adjusted-identity) of each query to every reference in every genus the tool has
built (reference-data/*/tree/its.fasta), including each genus's labelled neighbours.
The genus whose own references are closest is the candidate. Shown for every query:
the best identity in each genus and the closest single reference.

Step 2, place (slow): the queries are placed on the candidate genus's tree with
place_queries.py --query, which gives the full verdict with its evidence (placement,
mPTP, ASAP, identity within the genus's calibrated range). Placement is what decides;
the screen only chooses which tree to use. If the closest reference is a labelled
neighbour from another genus, or nothing is within SCREEN_FLOOR, the screen says so.
References a genus's membership file lists as misfiled (filed under the wrong name: NCBI's curated
set puts them in another family; scripts/build_membership.py) are left out (rules 0.13.0).

Run:
    python scripts/find_genus.py my_sequences.fasta --out results/run1 --asap /opt/asap-src/asap
    python scripts/find_genus.py my_sequences.fasta --out results/run1 --screen-only
"""
from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from mycoview_placement import membership  # noqa: E402
from mycoview_placement.genus import list_genera, load_genus  # noqa: E402
from mycoview_placement.identity import IdentityParams, align_and_score  # noqa: E402

# A coarse pre-filter only, not a genus cutoff: below this to every built genus, no curated tree is considered.
# Whether a sequence is in a genus is decided per genus by the membership check (membership.py, rules 0.13.0),
# because published genus cutoffs for ITS vary too much between groups for one number to do it: Vu et al. 2019
# (Stud. Mycol. 92: 135-154) found 94.3% best across ~9,000 fungal barcodes but with a low F-measure (0.64);
# Vu, Nilsson & Verkley 2022 (Mol. Ecol. Resour. 22: 2793-2809, doi:10.1111/1755-0998.13651) found local genus
# cutoffs from 83% to 99% (median 93.5%) and call a single universal cutoff unrealistic. Clitocybula's own
# species sit as far as 86.8% from their nearest other species (tree/membership.json).
SCREEN_FLOOR = 0.85


def read_fasta(path):
    seqs, key = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            key = line[1:].split()[0]
            seqs[key] = []
        elif key and line:
            seqs[key].append(line)
    return {k: "".join(v).replace("-", "").upper() for k, v in seqs.items()}


def read_tsv(p):
    return list(csv.DictReader(open(p, newline=""), delimiter="\t"))


def load_refs():
    """Every built genus: tip -> (genus, role, name, provenance, sequence)."""
    refs = []
    for slug in list_genera():
        G = load_genus(slug)
        if not G.path("tree", "tips.tsv").exists():
            continue
        its = read_fasta(G.path("tree", "its.fasta"))
        misfiled = membership.misfiled_tips(slug)    # records filed under the wrong name (rules 0.13.0)
        for t in read_tsv(G.path("tree", "tips.tsv")):
            if t["tip_label"] in its and t["tip_label"] not in misfiled:
                refs.append(dict(genus=G.name, slug=slug, role=t["role"], tip=t["tip_label"], name=t["name"],
                                 provenance=t["provenance"], seq=its[t["tip_label"]]))
    return refs


def screen(queries, refs):
    params = IdentityParams()
    rows = []
    for q, s in queries.items():
        best_own = {}          # genus -> (identity, ref) over that genus's own (ingroup) references
        best_any = None
        seen = {}
        for r in refs:
            key = r["seq"]
            if key not in seen:
                seen[key] = align_and_score(s, key, params)
            res = seen[key]
            # ties go to a genus's own (ingroup) reference over an outgroup or neighbour copy
            rec = (res.identity, res.coverage_a, r["role"] == "ingroup", r)
            if best_any is None or rec[:3] > best_any[:3]:
                best_any = rec
            if r["role"] == "ingroup" and (r["genus"] not in best_own or rec[:2] > best_own[r["genus"]][:2]):
                best_own[r["genus"]] = rec
        ranked = sorted(best_own.items(), key=lambda kv: -kv[1][0])
        top_genus, top = ranked[0] if ranked else (None, (0.0, 0.0, False, None))
        r = best_any[3]
        if top[0] < SCREEN_FLOOR:
            call, slug = (f"none: closest reference is {top[0]:.1%} ({top[3]['name'] if top[3] else '-'}), "
                          f"below {SCREEN_FLOOR:.0%}; the tool has no tree for this group yet"), ""
        elif r["role"] != "ingroup" and best_any[0] > top[0]:
            call, slug = (f"unclear: closest is {r['name']} ({best_any[0]:.1%}), a neighbour kept in the "
                          f"{r['genus']} tree, not a {r['genus']}; placing on the {top_genus} tree to check"), \
                load_genus_slug(top_genus)
        else:
            call, slug = f"{top_genus}", load_genus_slug(top_genus)
        rows.append(dict(
            query=q, length=len(s), candidate_genus=call, tree=slug,
            closest_reference=f"{r['name']} {r['tip']} [{r['provenance']}; {r['role']} in {r['genus']} tree] "
                              f"{best_any[0]:.2%} (query covered {best_any[1]:.0%})",
            by_genus=" | ".join(f"{g} {v[0]:.2%} ({v[3]['name']})" for g, v in ranked)))
    return rows


def load_genus_slug(name):
    return next(s for s in list_genera() if load_genus(s).name == name)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("fasta")
    ap.add_argument("--out", required=True)
    ap.add_argument("--screen-only", action="store_true")
    ap.add_argument("--threads", default="4")
    ap.add_argument("--asap", default="")
    ap.add_argument("--bin", default="")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    queries = read_fasta(a.fasta)
    rows = screen(queries, load_refs())
    with open(out / "genus_screen.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(f"{r['query']}: {r['candidate_genus']}  | closest: {r['closest_reference']}")
    if a.screen_only:
        return
    by_tree = defaultdict(dict)
    for r in rows:
        if r["tree"]:
            by_tree[r["tree"]][r["query"]] = queries[r["query"]]
    summary = {}
    for slug, qs in by_tree.items():
        gdir = out / slug
        gdir.mkdir(exist_ok=True)
        qfa = gdir / "queries.fasta"
        qfa.write_text("".join(f">{k}\n{v}\n" for k, v in qs.items()))
        cmd = [sys.executable, str(ROOT / "scripts" / "place_queries.py"), "--genus", slug, "--query", str(qfa),
               "--out", str(gdir), "--threads", a.threads]
        if a.asap:
            cmd += ["--asap", a.asap]
        if a.bin:
            cmd += ["--bin", a.bin]
        subprocess.run(cmd, check=True, stdout=open(gdir / "place.out", "w"), stderr=subprocess.STDOUT)
        for row in read_tsv(gdir / "results.tsv"):
            summary[row["seq_id"].split(":", 1)[1]] = dict(genus=load_genus(slug).name, verdict=row["leaning"])
            print(f"{row['seq_id'].split(':', 1)[1]} on the {load_genus(slug).name} tree: {row['leaning']}")
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
