"""Spot check: run the tool's orientation (RefSeq ITS, orient.py rules) on documented references from our curated
genus sets, leaving out each reference's own RefSeq copy (so a type does not just find itself).
Up to 400 unique sequences per set (random, seed 1). Writes curated_check.tsv."""
import csv, gzip, random, re, sys
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parents[2] / 'src'))
from mycoview_placement import orient as o
csv.field_size_limit(10**9)
R = str(__import__('pathlib').Path(__file__).resolve().parents[2] / 'reference-data') + '/'
db = o.load_db(supplement=False)
src = defaultdict = {}
for r in csv.DictReader(gzip.open(o.DB_DIR/'refseq_sources.tsv.gz','rt'), delimiter='\t'):
    src.setdefault(r['source'].split('.')[0], set()).add(r['refseq'].split('.')[0])
EXCL = set()
_orig = o._candidates
def _cand(db_, s, n):
    c, s2 = _orig(db_, s, n + len(EXCL))
    return [i for i in c if db_.accessions[i].split('.')[0] not in EXCL][:n], s2
o._candidates = _cand
DOC = {'type', 'published', 'expert_vouchered', 'expert_unvouchered', 'specialist_unvouchered'}
out = csv.writer(open('curated_check.tsv', 'w'), delimiter='\t')
out.writerow(['set','seq_id','name','provenance','own_copy_left_out','best','top_name','genus_named','genus_leading','family_named','family_leading','order_named','summary'])
for f in ['clitocybula','megacollybia','pluteus','panaeolus','genus-checks/camarophyllopsis-va01']:
    rows = [r for r in csv.DictReader(open(R+f+'/refset.tsv'), delimiter='\t') if r['provenance'] in DOC and len(r['sequence']) > 300]
    seen, uniq = set(), []
    for r in rows:
        s = r['sequence'].upper()
        if s not in seen: seen.add(s); uniq.append(r)
    random.Random(1).shuffle(uniq)
    for r in uniq[:400]:
        acc = r['seq_id'].split(':')[-1].split('.')[0]
        EXCL.clear(); EXCL.update(set(re.findall(r'NR_\d+', r['note'])) | src.get(acc, set()))
        res = o.orient_one(db, r['sequence'].upper().replace('U', 'T'))
        top = (res.get('top_all') or [{}])[0]
        rk = res.get('ranks', {}); g, fa, od = rk.get('genus', {}), rk.get('family', {}), rk.get('order', {})
        out.writerow([f, r['seq_id'], r['name'], r['provenance'], ','.join(sorted(EXCL)), f"{res.get('best_identity',0):.4f}", top.get('name',''),
                      g.get('name',''), g.get('leading',''), fa.get('name',''), fa.get('leading',''), od.get('name',''), res.get('summary','')])
