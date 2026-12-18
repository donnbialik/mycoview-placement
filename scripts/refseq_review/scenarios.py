"""Replay the tool's orientation rules (orient.py rules 0.6.0) on precomputed hits, leaving out
(a) the record itself and every record of the same species name  -> 'species not in the set'
(b) every record of the same genus                               -> 'genus not in the set'
Writes per_query.tsv.gz (one row per record and scenario)."""
import gzip, csv, sys
from collections import defaultdict
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parents[2] / 'src'))
from mycoview_placement import orient as o
meta = list(csv.DictReader(gzip.open(o.DB_DIR/'refseq_its_fungi.tsv.gz','rt'), delimiter='\t'))
seqs = o._read_fasta_gz(o.DB_DIR/'refseq_its_fungi.fasta.gz')
meta = [m for m in meta if m['accession'] in seqs]          # same order as load_db
H = defaultdict(list)
for line in gzip.open(sys.argv[1], 'rt'):
    if not line.strip(): continue
    i, j, idn, cq, cs = line.split('\t')
    H[int(i)].append((int(j), float(idn), float(cq)))
def sp(m): return ' '.join(m['name'].split()[:2])
def decide(hits):
    cov = sorted([h for h in hits if h[2] >= o.MIN_COVER], key=lambda h: (-h[1], meta[h[0]]['type_material'] != 'yes'))
    if not cov: return None
    best = cov[0][1]; pool = [h for h in cov if h[1] >= best - o.POOL_WINDOW][:50]
    out = dict(best=best, best_genus=meta[cov[0][0]]['genus'], best_family=meta[cov[0][0]]['family'], npool=len(pool))
    for rk in ('genus', 'family'):
        v = defaultdict(float)
        for h in pool: v[meta[h[0]][rk] or '(not named)'] += o.TYPE_WEIGHT if meta[h[0]]['type_material']=='yes' else 1
        name, w = max(v.items(), key=lambda kv: kv[1]); share = w/sum(v.values())
        rival = next((h for h in cov if meta[h[0]][rk] and meta[h[0]][rk] != name), None)
        clear = rival is None or best - rival[1] >= o.MARGIN
        reaches = best >= o.THRESHOLDS[rk]
        named = reaches and share >= o.AGREE and name != '(not named)' and clear
        out[rk] = name if named else ''
        out[rk+'_leading'] = name
        out[rk+'_why'] = 'named' if named else ('below threshold' if not reaches else ('too close to rival' if not clear else 'split'))
    return out
fh = gzip.open('per_query.tsv.gz','wt'); w = csv.writer(fh, delimiter='\t')
w.writerow(['acc','name','genus','family','order','phylum','scenario','n_left','best','best_genus','best_family','genus_named','genus_leading','genus_why','family_named','family_leading','family_why'])
for i, m in enumerate(meta):
    hs = H.get(i, [])
    for sc, keep in (('species_out', lambda j: sp(meta[j]) != sp(m)),
                     ('genus_out', lambda j: not m['genus'] or meta[j]['genus'] != m['genus'])):
        k = [h for h in hs if keep(h[0])]
        d = decide(k)
        if d is None:
            w.writerow([m['accession'], m['name'], m['genus'], m['family'], m['order'], m['phylum'], sc, len(k)] + ['']*9); continue
        w.writerow([m['accession'], m['name'], m['genus'], m['family'], m['order'], m['phylum'], sc, len(k), f"{d['best']:.5f}", d['best_genus'], d['best_family'],
                    d['genus'], d['genus_leading'], d['genus_why'], d['family'], d['family_leading'], d['family_why']])
fh.close()
