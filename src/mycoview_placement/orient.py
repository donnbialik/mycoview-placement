"""Orientation: which family and genus a sequence belongs to, before any genus tree is chosen.

This is what lets the tool start from nothing but a sequence. Each sequence is compared with NCBI's
curated fungal ITS RefSeq set (reference-data/orientation/, built by scripts/build_orientation_db.py;
many records are from type material). The ranks are decided by agreement among the closest matches,
not by the single best hit, because one mislabelled record should not decide where a sequence goes.

How (rules 0.5.0):
  1. Prefilter: the 300 references sharing the most 8-base words with the query (either strand).
  2. Adjusted identity (the same MycoBLAST rules as everywhere else in the tool) to each of them.
  3. Pool: matches covering at least 60% of the query, within 1 percentage point of the best.
     A record from type material counts twice.
  4. A rank (genus, family, order) is named when at least 70% of the pool agrees on it, the best
     identity reaches that rank's threshold from Vu et al. 2019 (Stud. Mycol. 92: 135-154): genus 94.3%,
     family 88.5%, order 81.2%, AND the closest record of any other name at that rank is at least 2
     points further away (rules 0.6.0: on 12 Dec 2026 a sequence 95.6% to one Agrocybe and 94.2% to
     three Hebeloma was called "genus Agrocybe, 100% agree"). Otherwise the result says which names
     are too close to separate, or that the sequence is too far from every reference to name that rank.

The orientation never names a species and never decides a verdict on its own: it chooses where to
look, and it is shown as evidence with every result.
"""
from __future__ import annotations

import csv
import gzip
import json
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .genus import DATA_ROOT
from .identity import IdentityParams, align_and_score

DB_DIR = DATA_ROOT / "orientation"
K = 8
PREFILTER = 300
MIN_COVER = 0.60
POOL_WINDOW = 0.01
AGREE = 0.70
TYPE_WEIGHT = 2.0
HINT_WINDOW = 0.02
MARGIN = 0.02        # a named rank must beat the closest record of any other name at that rank by 2 points
NEAR_WINDOW = 0.03   # candidate genera for an on-the-fly reference set: within 3 points of the best match   # say which name a rank leans to only when the best match is within 2 points of its threshold
THRESHOLDS = {"genus": 0.943, "family": 0.885, "order": 0.812}   # Vu et al. 2019
RANKS = ("genus", "family", "order")
VU2019 = ("Vu D. et al. 2019. Large-scale generation and analysis of filamentous fungal DNA barcodes boosts "
          "coverage for kingdom fungi and reveals thresholds for fungal species and higher taxon delimitation. "
          "Stud. Mycol. 92: 135-154. doi:10.1016/j.simyco.2018.05.001")

_ENC = {"A": 0, "C": 1, "G": 2, "T": 3}
_COMP = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")


def revcomp(s: str) -> str:
    return s.translate(_COMP)[::-1]


def kmers(s: str) -> np.ndarray:
    """Unique 8-base words of s as integers; words holding an ambiguity code are skipped."""
    out, v, run = set(), 0, 0
    mask = (1 << (2 * K)) - 1
    for c in s:
        x = _ENC.get(c)
        if x is None:
            run, v = 0, 0
            continue
        v = ((v << 2) | x) & mask
        run += 1
        if run >= K:
            out.add(v)
    return np.fromiter(out, dtype=np.int32, count=len(out))


@dataclass
class OrientDB:
    accessions: list
    meta: list                      # dicts from the TSV
    seqs: list
    post_ptr: np.ndarray            # CSR postings: word -> reference indices
    post_idx: np.ndarray
    nwords: np.ndarray
    info: dict = field(default_factory=dict)

    @property
    def version(self) -> str:
        return (f"NCBI RefSeq fungal ITS, {self.info.get('records', len(self.seqs))} records, built "
                f"{str(self.info.get('built', '?'))[:10]}, "
                f"sha {self.info.get('files', {}).get('refseq_its_fungi.fasta.gz', '?')[:16]}")


def _read_fasta_gz(p: Path) -> dict:
    out, key = {}, None
    with gzip.open(p, "rt") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                key = line[1:].split()[0]
                out[key] = []
            elif key:
                out[key].append(line)
    return {k: "".join(v) for k, v in out.items()}


def load_db(db_dir: Path = DB_DIR) -> OrientDB:
    info = json.loads((db_dir / "build_info.json").read_text())
    seqs = _read_fasta_gz(db_dir / "refseq_its_fungi.fasta.gz")
    with gzip.open(db_dir / "refseq_its_fungi.tsv.gz", "rt") as fh:
        meta = [r for r in csv.DictReader(fh, delimiter="\t") if r["accession"] in seqs]
    accs = [r["accession"] for r in meta]
    sq = [seqs[a] for a in accs]
    cache = db_dir / f".index_k{K}_{info.get('files', {}).get('refseq_its_fungi.fasta.gz', 'x')[:16]}.npz"
    if cache.exists():
        z = np.load(cache)
        ptr, idx, nw = z["ptr"], z["idx"], z["nw"]
    else:
        words = [kmers(s) for s in sq]
        nw = np.array([len(w) for w in words], dtype=np.int32)
        allw = np.concatenate(words)
        owner = np.repeat(np.arange(len(words), dtype=np.int32), nw)
        order = np.argsort(allw, kind="stable")
        allw, owner = allw[order], owner[order]
        ptr = np.searchsorted(allw, np.arange((1 << (2 * K)) + 1, dtype=np.int64)).astype(np.int64)
        idx = owner
        try:
            np.savez(cache, ptr=ptr, idx=idx, nw=nw)
        except OSError:
            pass
    return OrientDB(accs, meta, sq, ptr, idx, nw, info)


def _candidates(db: OrientDB, s: str, n: int) -> tuple[list[int], str]:
    """(indices of the n references sharing the most words, the query on the strand that matched best)."""
    best = None
    for strand in (s, revcomp(s)):
        w = kmers(strand)
        if not len(w):
            continue
        hits = np.concatenate([db.post_idx[db.post_ptr[x]:db.post_ptr[x + 1]] for x in w])
        shared = np.bincount(hits, minlength=len(db.seqs)).astype(float)
        score = shared / np.maximum(1, np.minimum(len(w), db.nwords))
        top = score.max() if len(score) else 0
        if best is None or top > best[0]:
            best = (top, score, strand)
    if best is None:
        return [], s
    score = best[1]
    k = min(n, int((score > 0).sum()))
    return list(np.argsort(-score)[:k]), best[2]


def orient_one(db: OrientDB, s: str, params: IdentityParams | None = None) -> dict:
    params = params or IdentityParams()
    hits = []
    cands, s = _candidates(db, s, PREFILTER)
    for i in cands:
        r = align_and_score(s, db.seqs[i], params)
        m = db.meta[i]
        hits.append(dict(accession=m["accession"], name=m["name"], identity=r.identity, query_covered=r.coverage_a,
                         type_material=m["type_material"] == "yes",
                         **{rk: m.get(rk, "") for rk in ("genus", "family", "order", "class", "phylum")}))
    covered = [h for h in hits if h["query_covered"] >= MIN_COVER]
    covered.sort(key=lambda h: (-h["identity"], -h["type_material"]))
    if not covered:
        return dict(best_identity=0.0, pool=[], ranks={}, top=hits[:10], summary=(
            "No reference in NCBI's curated fungal ITS set covers enough of this sequence to say where it "
            "belongs (it may not be a fungal ITS sequence, or it may be very short)."))
    best = covered[0]["identity"]
    pool = [h for h in covered if h["identity"] >= best - POOL_WINDOW][:50]
    ranks = {}
    for rk in RANKS:
        votes = defaultdict(float)
        for h in pool:
            votes[h[rk] or "(not named)"] += TYPE_WEIGHT if h["type_material"] else 1.0
        total = sum(votes.values())
        ordered = sorted(votes.items(), key=lambda kv: -kv[1])
        name, w = ordered[0]
        share = w / total if total else 0.0
        reaches = best >= THRESHOLDS[rk]
        rival = next((h for h in covered if h[rk] and h[rk] != name), None)
        clear = rival is None or best - rival["identity"] >= MARGIN
        n_rec = sum(1 for h in pool if h[rk] == name)
        named = reaches and share >= AGREE and name != "(not named)" and clear
        ranks[rk] = dict(name=name if named else "", leading=name, share=round(share, 3), records=n_rec,
                         reaches_threshold=reaches, threshold=THRESHOLDS[rk], clear_of_rival=clear,
                         rival=(dict(name=rival[rk], identity=rival["identity"]) if rival else None),
                         split=[(n, round(v / total, 3)) for n, v in ordered[:4]])
    near = [h for h in covered if h["identity"] >= best - NEAR_WINDOW][:80]
    return dict(best_identity=best, pool=pool, ranks=ranks, top=covered[:10], near=near, top_all=covered, _query=s,
                summary=summary_text(best, pool, ranks))


def _rank_text(rk: str, r: dict, best: float) -> str:
    if r["name"]:
        rec = r.get("records", 0)
        agree = (f"1 record, {r['share']:.0%} of the closest matches" if rec == 1
                 else f"{r['share']:.0%} of the {rec} closest matches agree")
        rv = r.get("rival")
        return f"{rk} {r['name']} ({agree}" + (f"; nearest other {rk}: {rv['name']} {rv['identity']:.1%})" if rv else ")")
    if r.get("reaches_threshold") and r.get("clear_of_rival") is False and r.get("rival"):
        return (f"{rk} not named: {r['leading']} ({best:.1%}) and {r['rival']['name']} "
                f"({r['rival']['identity']:.1%}) are too close to separate (less than {MARGIN:.0%} apart)")
    if not r["reaches_threshold"]:
        lean = r["split"][0] if r["split"] else None
        hint = (f"; the closest matches are {'all' if lean[1] >= 0.999 else f'{lean[1]:.0%}'} in {lean[0]}"
                if lean and lean[0] != "(not named)" and lean[1] >= AGREE and best >= r["threshold"] - HINT_WINDOW else "")
        return f"{rk} not named: the best match ({best:.1%}) is below the {rk} threshold ({r['threshold']:.1%}){hint}"
    split = ", ".join(f"{n} {v:.0%}" for n, v in r["split"])
    return f"{rk} not named: the closest matches are split ({split})"


def summary_text(best: float, pool: list, ranks: dict) -> str:
    n_type = sum(h["type_material"] for h in pool)
    head = (f"Best match {best:.2%}; {len(pool)} match(es) within 1 point of it"
            + (f", {n_type} from type material" if n_type else "") + ". ")
    return head + "; ".join(_rank_text(rk, ranks[rk], best) for rk in RANKS) + "."


def orient(seqs: dict, db: OrientDB | None = None) -> dict:
    """{key: orientation} for {key: sequence}."""
    db = db or load_db()
    return {k: orient_one(db, s.upper().replace("U", "T")) for k, s in seqs.items()}


def named_genus(o: dict) -> str:
    return (o.get("ranks", {}).get("genus") or {}).get("name", "")


def named_family(o: dict) -> str:
    return (o.get("ranks", {}).get("family") or {}).get("name", "")
