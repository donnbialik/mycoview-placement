"""Per-family genus cut-offs from NCBI's curated ITS set (rule 8 of the NCBI curated-set review; an option, off by
default). The idea and the F-measure are those of Vu, Nilsson & Verkley 2022 (dnabarcoder, Mol. Ecol. Resour.
22: 2793-2809, doi:10.1111/1755-0998.13651); this is our own simpler version, not dnabarcoder: for each family, every
pair of its records that the all-against-all comparison (allhits.py) scored is called "same genus" when its
identity reaches the cut-off, and the cut-off with the best F-measure against NCBI's genus labels (renamed genera in
reference-data/orientation/genus_rules.tsv counted as one) is kept.

    python scripts/refseq_review/family_cutoffs.py hits.tsv.gz    # writes reference-data/orientation/genus_cutoffs_by_family.tsv
Only families with at least 10 records, 2 genera and 30 same-genus pairs get a cut-off. A cut-off is marked usable
only when its F-measure is at least 0.80 and it is not at the edge of the range searched (85.0%), where the
F-measure is still rising because one big genus dominates the family's pairs; otherwise the tool keeps 94.3%.
Check: Agaricaceae comes out at 0.890, as dnabarcoder's own value for Agaricaceae (0.893) in Vu et al. 2022.
"""
import csv, gzip, sys
from collections import defaultdict
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from mycoview_placement import orient as o

def main(hits_path):
    db = o.load_db(supplement=False)
    meta = db.meta
    same = {r["genus"]: r["value"] for r in csv.DictReader(open(o.DB_DIR / "genus_rules.tsv"), delimiter="\t") if r["kind"] == "same_genus"}
    G = [same.get(m["genus"], m["genus"]) for m in meta]
    pairs = defaultdict(dict)
    with gzip.open(hits_path, "rt") as fh:
        for line in fh:
            if not line.strip():
                continue
            i, j, idn, cq, cs = line.split("\t")
            i, j = int(i), int(j)
            if float(cq) < o.MIN_COVER or float(cs) < o.MIN_COVER:
                continue
            f = meta[i]["family"]
            if not f or f != meta[j]["family"] or not G[i] or not G[j]:
                continue
            k = (min(i, j), max(i, j))
            pairs[f][k] = max(pairs[f].get(k, 0), float(idn))
    nrec = defaultdict(set)
    for i, m in enumerate(meta):
        if m["family"] and G[i]:
            nrec[m["family"]].add(G[i])
    out = []
    for f, pr in sorted(pairs.items()):
        recs = {x for k in pr for x in k}
        gen = {G[x] for x in recs}
        sg = [(v, G[a] == G[b]) for (a, b), v in pr.items()]
        n_same = sum(s for _, s in sg)
        if len(recs) < 10 or len(gen) < 2 or n_same < 30:
            continue
        best = (0, 0, 0, 0, 0)
        for t in [x / 1000 for x in range(850, 1000)]:
            tp = sum(1 for v, s in sg if s and v >= t); fp = sum(1 for v, s in sg if not s and v >= t)
            fn = n_same - tp
            F = 2 * tp / (2 * tp + fp + fn) if tp else 0
            if F > best[0]:
                best = (F, t, tp, fp, fn)
        out.append(dict(family=f, records=len(recs), genera=len(gen), pairs=len(sg), same_genus_pairs=n_same,
                        cutoff=f"{best[1]:.3f}", f_measure=f"{best[0]:.3f}",
                        usable="yes" if best[0] >= 0.80 and best[1] > 0.850 else "no"))
    p = o.DB_DIR / "genus_cutoffs_by_family.tsv"
    with open(p, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(out[0]), delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(out)
    print(f"{len(out)} families -> {p}")

if __name__ == "__main__":
    main(sys.argv[1])
