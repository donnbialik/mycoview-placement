"""Every RefSeq ITS record vs its 400 nearest (8-mer prefilter) other records, adjusted identity as the tool computes it.
Output: hits.tsv.gz  query, subject, identity, cover_q, cover_s."""
import gzip, sys, time
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[2] / "src"))
from multiprocessing import Pool
from mycoview_placement import orient as o
from mycoview_placement.identity import IdentityParams, align_and_score
db = None
def init():
    global db, P
    db = o.load_db(supplement=False); P = IdentityParams()
def run(i):
    c, s = o._candidates(db, db.seqs[i], 401)
    out = []
    for j in c:
        if j == i: continue
        r = align_and_score(s, db.seqs[j], P)
        out.append(f"{i}\t{j}\t{r.identity:.5f}\t{r.coverage_a:.3f}\t{r.coverage_b:.3f}")
    return out
if __name__ == "__main__":
    n = len(o.load_db(supplement=False).seqs)
    t = time.time()
    with Pool(4, init) as p, gzip.open("hits.tsv.gz", "wt") as fh:
        for k, rows in enumerate(p.imap(run, range(n), chunksize=20)):
            fh.write("\n".join(rows) + "\n")
            if k % 1000 == 0: print(k, round(time.time()-t), flush=True)
