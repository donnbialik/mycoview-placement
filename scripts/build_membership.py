"""Write reference-data/<genus>/tree/membership.json: what it takes to belong to a curated genus (rules 0.13.0).

Explained in src/mycoview_placement/membership.py and docs/reading-a-result.md ("Is it this genus at all?").

For each distinct sequence among the genus's own (ingroup) references in tree/tips.tsv + tree/its.fasta:
  1. Orientation with NCBI's curated fungal ITS set (orient.py, the same step every job starts with):
     which family (and genus) it names, by the Vu et al. 2019 thresholds and agreement rules.
  2. The genus's family is the family the references are given, when NCBI's set can name a family for at least
     half of them and at least 80% of those agree; otherwise the same for the order (Panaeolus: NCBI's set names
     a family for almost none). A reference given another family (or order) is "misfiled" (a record filed under
     the wrong name) and is listed with the evidence. Family corrections in reference-data/orientation/
     genus_rules.tsv apply first (rules 0.14.0: Panaeolus is in Galeropsidaceae, Hydropus in Porotheleaceae).
  3. Nearest other species: adjusted identity (identity.py, MycoBLAST/adjusted-identity rules) to the closest
     distinct sequence of the genus filed under another name (prefilter: the 60 sharing the most 8-base words).
     The lowest of these, misfiled records left out, is the floor of the genus's known range: the most isolated
     known species of the genus is that far from its nearest other species.

Run (a few minutes for a genus of a few hundred references; Pluteus about 15 minutes on 4 cores):
    python scripts/build_membership.py --genus megacollybia
    python scripts/build_membership.py --all
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from mycoview_placement import RULES_VERSION, membership, orient  # noqa: E402
from mycoview_placement.genus import list_genera, load_genus  # noqa: E402
from mycoview_placement.identity import IdentityParams, align_and_score  # noqa: E402

NEAR_CANDIDATES = 60
_DB = None


def read_fasta(p):
    out, k = {}, None
    for line in open(p):
        line = line.strip()
        if line.startswith(">"):
            k = line[1:].split()[0]
            out[k] = []
        elif k and line:
            out[k].append(line)
    return {k: "".join(v).replace("-", "").upper() for k, v in out.items()}


def _orient(s):
    global _DB
    if _DB is None:
        _DB = orient.load_db()
    o = orient.orient_one(_DB, s)
    best = (o.get("top") or [{}])[0]
    return dict(family=membership.family_of(o),
                order=(o["ranks"].get("order") or {}).get("name", "") if o.get("ranks") else "",
                genus=(o["ranks"].get("genus") or {}).get("name", "") if o.get("ranks") else "",
                best_identity=round(o.get("best_identity", 0.0), 4),
                best=dict(name=best.get("name", ""), accession=best.get("accession", ""),
                          type_material=bool(best.get("type_material"))),
                summary=o["summary"])


def _mini_index(seqs):
    words = [orient.kmers(s) for s in seqs]
    nw = np.array([len(w) for w in words], dtype=np.int32)
    allw = np.concatenate(words) if words else np.array([], dtype=np.int32)
    owner = np.repeat(np.arange(len(words), dtype=np.int32), nw)
    order = np.argsort(allw, kind="stable")
    allw, owner = allw[order], owner[order]
    ptr = np.searchsorted(allw, np.arange((1 << (2 * orient.K)) + 1, dtype=np.int64)).astype(np.int64)
    return orient.OrientDB(list(range(len(seqs))), [{}] * len(seqs), list(seqs), ptr, owner, nw, {})


def _nearest(args):
    """(i, (identity, j)): the closest distinct sequence j filed under none of i's names."""
    i, seqs, keep, names = args
    idx = _nearest.idx
    cands, strand = orient._candidates(idx, seqs[i], NEAR_CANDIDATES + 1)
    best = (0.0, None)
    for j in cands:
        if j == i or j not in keep or names[i] & names[j]:
            continue
        r = align_and_score(strand, seqs[j], IdentityParams())
        if r.identity > best[0]:
            best = (r.identity, j)
    return i, best


def build(slug, workers=4, log=print):
    G = load_genus(slug)
    tips = list(csv.DictReader(open(G.path("tree", "tips.tsv"), newline=""), delimiter="\t"))
    its = read_fasta(G.path("tree", "its.fasta"))
    ing = [t for t in tips if t["role"] == "ingroup" and t["tip_label"] in its]
    distinct = {}
    for t in ing:
        distinct.setdefault(its[t["tip_label"]], []).append(t)
    seqs = list(distinct)
    log(f"{G.name}: {len(ing)} ingroup references, {len(seqs)} distinct sequences; orienting each")
    t0 = time.time()
    with ProcessPoolExecutor(workers) as ex:
        ors = list(ex.map(_orient, seqs, chunksize=4))
    log(f"  oriented in {time.time() - t0:.0f} s")
    votes, rank, taxon = {}, "", ""
    for rk in ("family", "order"):
        c = Counter()
        for s, o in zip(seqs, ors):
            if o[rk]:
                c[o[rk]] += len(distinct[s])
        votes[rk] = dict(c.most_common())
        named = sum(c.values())
        if not rank and c and named >= 0.5 * len(ing) and c.most_common(1)[0][1] >= 0.8 * named:
            rank, taxon = rk, c.most_common(1)[0][0]
    corrected = membership._rules()[1].get(G.name)
    if corrected:            # a family correction for the genus itself (Panaeolus: Galeropsidaceae; rules 0.14.0)
        rank, taxon = "family", corrected
    bad = {i for i, o in enumerate(ors) if taxon and o[rank] and o[rank] != taxon}
    misfiled = []
    for i in sorted(bad):
        for t in distinct[seqs[i]]:
            o = ors[i]
            misfiled.append(dict(tip=t["tip_label"], seq_id=t["seq_id"], name=t["name"], family=o["family"],
                                 order=o["order"], rank=rank, given=o[rank],
                                 genus=o["genus"], best=o["best"], best_identity=o["best_identity"],
                                 orientation=o["summary"]))
    keep = set(range(len(seqs))) - bad
    _nearest.idx = _mini_index(seqs)
    t0 = time.time()
    names = [{t["name"] for t in distinct[s]} for s in seqs]
    near = dict(_nearest((i, seqs, keep, names)) for i in sorted(keep))
    log(f"  nearest relatives in {time.time() - t0:.0f} s")
    vals = sorted((v[0], i, v[1]) for i, v in near.items() if v[1] is not None)
    floor = vals[0] if vals else None
    lowest = [dict(tip=distinct[seqs[i]][0]["tip_label"], name=distinct[seqs[i]][0]["name"], identity=round(v, 4),
                   nearest_tip=distinct[seqs[j]][0]["tip_label"], nearest_name=distinct[seqs[j]][0]["name"])
              for v, i, j in vals[:10]]
    out = dict(
        genus=G.name, rules=RULES_VERSION, built=time.strftime("%Y-%m-%d"),
        orientation_db=dict(built=_orient_info().get("built", ""), records=_orient_info().get("records", 0),
                            citation=_orient_info().get("citation", "")),
        ingroup_references=len(ing), distinct_sequences=len(seqs),
        rank=rank, taxon=taxon, family=taxon if rank == "family" else "", order_votes=votes["order"],
        family_votes=votes["family"],
        not_named=dict(family=sum(len(distinct[s]) for s, o in zip(seqs, ors) if not o["family"]),
                       order=sum(len(distinct[s]) for s, o in zip(seqs, ors) if not o["order"])),
        misfiled=misfiled,
        range_floor=(math.floor(floor[0] * 1000) / 1000) if floor else None,
        floor_tip=lowest[0]["tip"] if lowest else "", floor_tip_name=lowest[0]["name"] if lowest else "",
        floor_nearest=(lowest[0]["nearest_tip"] + " " + lowest[0]["nearest_name"]) if lowest else "",
        lowest_nearest=lowest,
        method=("Each distinct ingroup sequence: orientation with NCBI's curated fungal ITS set (orient.py) and adjusted "
                "identity to its closest distinct ingroup sequence filed under another name (60 candidates by shared 8-base "
                "words). rank/taxon = the family the references are given (named for >= 50% of them, >= 80% agreeing), "
                "else the order by the same rule; misfiled = given another taxon at that rank (left out of the floor and of "
                "the genus check); range_floor = lowest nearest-other-species identity, rounded down to 0.1%."))
    p = G.path(*("tree", "membership.json"))
    p.write_text(json.dumps(out, indent=1) + "\n")
    log(f"  {rank or 'family/order'} {taxon or '(none agreed)'}; {len(misfiled)} misfiled; floor "
        f"{out['range_floor']} ({out['floor_tip']} {out['floor_tip_name']} to {out['floor_nearest']}) -> {p}")
    return out


def _orient_info():
    return json.loads((orient.DB_DIR / "build_info.json").read_text())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genus", action="append", default=[])
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    slugs = [s for s in list_genera() if load_genus(s).path("tree", "tips.tsv").exists()] if a.all else a.genus
    for s in slugs:
        build(s, a.workers)


if __name__ == "__main__":
    main()
