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

Since rules 0.18.0 (NCBI curated-set review, 15 Dec 2026, approved by Donn):
  - MycoView's type supplement (type_supplement.*, scripts/build_type_supplement.py) is read beside NCBI's set: our
    type sequences for names NCBI lacks, always labelled as ours, never as NCBI's.
  - Records on the caution list (caution_list.tsv) never vote; the summary names any that were close.
  - Each summary says how often, in NCBI's set, the closest type at that identity was in the right genus
    (genus_reliability.tsv, made by scripts/refseq_review/).
  - Option, off by default: per-family genus cut-offs (genus_cutoffs_by_family.tsv) in place of Vu's 94.3%,
    with genus_cutoffs="per_family" or MYCOVIEW_GENUS_CUTOFFS=per_family.

The orientation never names a species and never decides a verdict on its own: it chooses where to
look, and it is shown as evidence with every result.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import os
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


NCBI_SOURCE = "NCBI RefSeq"
SUPPLEMENT_SOURCE = "MycoView type supplement"
CUTOFF_MODES = ("vu2019", "per_family")


@dataclass
class OrientDB:
    accessions: list
    meta: list                      # dicts from the TSV (+ "source": NCBI_SOURCE or SUPPLEMENT_SOURCE)
    seqs: list
    post_ptr: np.ndarray            # CSR postings: word -> reference indices
    post_idx: np.ndarray
    nwords: np.ndarray
    info: dict = field(default_factory=dict)
    caution: dict = field(default_factory=dict)        # accession without version -> caution_list.tsv row
    reliability: list = field(default_factory=list)    # genus_reliability.tsv rows
    family_cutoffs: dict = field(default_factory=dict)  # family -> genus_cutoffs_by_family.tsv row

    @property
    def version(self) -> str:
        v = (f"NCBI RefSeq fungal ITS, {self.info.get('records', len(self.seqs))} records, built "
             f"{str(self.info.get('built', '?'))[:10]}, "
             f"sha {self.info.get('files', {}).get('refseq_its_fungi.fasta.gz', '?')[:16]}")
        n_sup = sum(1 for m in self.meta if m.get("source") == SUPPLEMENT_SOURCE)
        if n_sup:
            sup = self.info.get("type_supplement") or {}
            v += (f"; + MycoView type supplement, {n_sup} records, "
                  f"sha {sup.get('files', {}).get('type_supplement.fasta.gz', '?')[:16]}")
        if self.caution:
            v += f"; caution list {len(self.caution)} records"
        return v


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


def _tsv(path: Path) -> list:
    if not path.exists():
        return []
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_db(db_dir: Path = DB_DIR, supplement: bool = True) -> OrientDB:
    """NCBI's set, plus MycoView's type supplement when it is there (supplement=False: NCBI's set alone)."""
    info = json.loads((db_dir / "build_info.json").read_text())
    seqs = _read_fasta_gz(db_dir / "refseq_its_fungi.fasta.gz")
    with gzip.open(db_dir / "refseq_its_fungi.tsv.gz", "rt") as fh:
        meta = [dict(r, source=NCBI_SOURCE) for r in csv.DictReader(fh, delimiter="\t") if r["accession"] in seqs]
    key = info.get('files', {}).get('refseq_its_fungi.fasta.gz', 'x')[:16]
    sup_fa = db_dir / "type_supplement.fasta.gz"
    if supplement and sup_fa.exists():
        sseqs = _read_fasta_gz(sup_fa)
        with gzip.open(db_dir / "type_supplement.tsv.gz", "rt") as fh:
            srows = [dict(r, source=SUPPLEMENT_SOURCE) for r in csv.DictReader(fh, delimiter="\t")
                     if r["accession"] in sseqs and r["accession"] not in seqs]
        seqs.update(sseqs)
        meta += srows
        key += "_" + hashlib.sha256(sup_fa.read_bytes()).hexdigest()[:12]
    accs = [r["accession"] for r in meta]
    sq = [seqs[a] for a in accs]
    cache = db_dir / f".index_k{K}_{key}.npz"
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
    caution = {r["accession"].split(".")[0]: r for r in _tsv(db_dir / "caution_list.tsv")}
    reliability = _tsv(db_dir / "genus_reliability.tsv")
    cutoffs = {r["family"]: r for r in _tsv(db_dir / "genus_cutoffs_by_family.tsv")}
    return OrientDB(accs, meta, sq, ptr, idx, nw, info, caution, reliability, cutoffs)


def reliability_note(db: OrientDB, best: float, order: str) -> dict | None:
    """How often, in NCBI's set, the closest record at this identity was in the right genus (NCBI curated-set
    review, 15 Dec 2026: each record tested with its own species left out)."""
    for r in db.reliability:
        if float(r["low"]) <= best < float(r["high"]):
            ag = order == "Agaricales" and r.get("agaricales_pct")
            pct, n = (r["agaricales_pct"], r["agaricales_n"]) if ag else (r["all_pct"], r["all_n"])
            group = "mushrooms of the order Agaricales" if ag else "all fungi in the set"
            return dict(band=f"{float(r['low']):.1%} to {min(float(r['high']), 1):.1%}", percent=float(pct),
                        records=int(n), group=group,
                        text=(f"In NCBI's curated set, when the closest record was {float(r['low']):.1%} to "
                              f"{min(float(r['high']), 1):.1%} identical, it was in the right genus "
                              f"{float(pct):.0f}% of the time ({group}, {int(n)} records tested)"))
    return None


def cutoff_mode(mode: str | None = None) -> str:
    m = mode or os.environ.get("MYCOVIEW_GENUS_CUTOFFS") or "vu2019"
    if m not in CUTOFF_MODES:
        raise ValueError(f"genus_cutoffs must be one of {CUTOFF_MODES}, not {m!r}")
    return m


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


def orient_one(db: OrientDB, s: str, params: IdentityParams | None = None, genus_cutoffs: str | None = None) -> dict:
    params = params or IdentityParams()
    mode = cutoff_mode(genus_cutoffs)
    hits = []
    cands, s = _candidates(db, s, PREFILTER)
    for i in cands:
        r = align_and_score(s, db.seqs[i], params)
        m = db.meta[i]
        hits.append(dict(accession=m["accession"], name=m["name"], identity=r.identity, query_covered=r.coverage_a,
                         type_material=m["type_material"] == "yes", source=m.get("source", NCBI_SOURCE),
                         **{rk: m.get(rk, "") for rk in ("genus", "family", "order", "class", "phylum")}))
    covered_all = [h for h in hits if h["query_covered"] >= MIN_COVER]
    covered_all.sort(key=lambda h: (-h["identity"], -h["type_material"]))
    cautioned = [dict(h, caution=db.caution[h["accession"].split(".")[0]]) for h in covered_all
                 if h["accession"].split(".")[0] in db.caution]
    covered = [h for h in covered_all if h["accession"].split(".")[0] not in db.caution]
    if not covered:
        return dict(best_identity=0.0, pool=[], ranks={}, top=hits[:10], summary=(
            "No reference in NCBI's curated fungal ITS set covers enough of this sequence to say where it "
            "belongs (it may not be a fungal ITS sequence, or it may be very short)."))
    best = covered[0]["identity"]
    pool = [h for h in covered if h["identity"] >= best - POOL_WINDOW][:50]
    ranks = {}
    thresholds = dict(THRESHOLDS)
    lead_family = max(((sum(1 for h in pool if h["family"] == f), f) for f in {h["family"] for h in pool if h["family"]}),
                      default=(0, ""))[1]
    cut = db.family_cutoffs.get(lead_family) if mode == "per_family" else None
    if cut and cut.get("usable", "yes") != "yes":
        cut = None
    if cut:
        thresholds["genus"] = float(cut["cutoff"])
    for rk in RANKS:
        votes = defaultdict(float)
        for h in pool:
            votes[h[rk] or "(not named)"] += TYPE_WEIGHT if h["type_material"] else 1.0
        total = sum(votes.values())
        ordered = sorted(votes.items(), key=lambda kv: -kv[1])
        name, w = ordered[0]
        share = w / total if total else 0.0
        reaches = best >= thresholds[rk]
        rival = next((h for h in covered if h[rk] and h[rk] != name), None)
        clear = rival is None or best - rival["identity"] >= MARGIN
        n_rec = sum(1 for h in pool if h[rk] == name)
        named = reaches and share >= AGREE and name != "(not named)" and clear
        ranks[rk] = dict(name=name if named else "", leading=name, share=round(share, 3), records=n_rec,
                         reaches_threshold=reaches, threshold=thresholds[rk], clear_of_rival=clear,
                         threshold_source=(f"per-family cut-off for {lead_family} (F-measure {cut['f_measure']}, "
                                           f"{cut['records']} records; Vu et al. 2022 method)"
                                           if rk == "genus" and cut else "Vu et al. 2019"),
                         rival=(dict(name=rival[rk], identity=rival["identity"]) if rival else None),
                         split=[(n, round(v / total, 3)) for n, v in ordered[:4]])
    near = [h for h in covered if h["identity"] >= best - NEAR_WINDOW][:80]
    rel = reliability_note(db, best, covered[0].get("order", ""))
    close_caution = [h for h in cautioned if h["identity"] >= best - NEAR_WINDOW]
    summary = summary_text(best, pool, ranks)
    if rel:
        summary += " " + rel["text"] + "."
    if close_caution:
        summary += " Left out (on the caution list, so they don't vote): " + "; ".join(
            f"{h['accession']} {h['name']} {h['identity']:.1%} ({h['caution'].get('problem', 'suspect record')})"
            for h in close_caution[:3]) + "."
    n_sup = sum(1 for h in pool if h.get("source") == SUPPLEMENT_SOURCE)
    if n_sup:
        summary += (f" {n_sup} of the closest matches come from MycoView's type supplement (our own type sequences "
                    f"for names NCBI's set lacks), not from NCBI.")
    return dict(best_identity=best, pool=pool, ranks=ranks, top=covered[:10], near=near, top_all=covered, _query=s,
                summary=summary, reliability=rel, cautioned=close_caution, genus_cutoffs=mode)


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


def orient(seqs: dict, db: OrientDB | None = None, genus_cutoffs: str | None = None) -> dict:
    """{key: orientation} for {key: sequence}."""
    db = db or load_db()
    return {k: orient_one(db, s.upper().replace("U", "T"), genus_cutoffs=genus_cutoffs) for k, s in seqs.items()}


def named_genus(o: dict) -> str:
    return (o.get("ranks", {}).get("genus") or {}).get("name", "")


def named_family(o: dict) -> str:
    return (o.get("ranks", {}).get("family") or {}).get("name", "")
