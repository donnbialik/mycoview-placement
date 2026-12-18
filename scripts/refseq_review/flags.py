"""Flag RefSeq ITS records whose closest relatives disagree with their own label.
A: nearly identical (>=99%, both covering >=80% of each other) to a record of another genus;
B: same, other family; C: genus 'stranded': no record of its own genus within 88.5% but another genus >=94.3%.
Writes flags.tsv."""
import gzip, csv, sys
from collections import defaultdict
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parents[2] / 'src'))
from mycoview_placement import orient as o
meta = list(csv.DictReader(gzip.open(o.DB_DIR/'refseq_its_fungi.tsv.gz','rt'), delimiter='\t'))
seqs = o._read_fasta_gz(o.DB_DIR/'refseq_its_fungi.fasta.gz'); meta = [m for m in meta if m['accession'] in seqs]
H = defaultdict(list)
for line in gzip.open(sys.argv[1], 'rt'):
    if line.strip():
        i, j, idn, cq, cs = line.split('\t'); H[int(i)].append((int(j), float(idn), float(cq), float(cs)))
w = csv.writer(open('flags.tsv','w'), delimiter='\t')
w.writerow(['flag','acc','name','family','order','other_acc','other_name','other_family','identity','n_same_genus_in_set'])
gcount = defaultdict(int)
for m in meta: gcount[m['genus']] += 1
for i, m in enumerate(meta):
    hs = sorted([h for h in H[i] if h[2] >= .8 and h[3] >= .8], key=lambda h: -h[1])
    for j, idn, _, _ in hs:
        if idn < .99: break
        n = meta[j]
        if n['genus'] and m['genus'] and n['genus'] != m['genus']:
            fl = 'B_other_family' if (n['family'] and m['family'] and n['family'] != m['family']) else 'A_other_genus'
            w.writerow([fl, m['accession'], m['name'], m['family'], m['order'], n['accession'], n['name'], n['family'], f'{idn:.4f}', gcount[m['genus']]])
    cov = [h for h in H[i] if h[2] >= .6]
    same = max([h[1] for h in cov if meta[h[0]]['genus'] == m['genus']], default=0)
    other = max(cov, key=lambda h: h[1] if meta[h[0]]['genus'] != m['genus'] else -1, default=None)
    if gcount[m['genus']] > 1 and other and same < .885 and other[1] >= .943 and meta[other[0]]['genus'] != m['genus']:
        n = meta[other[0]]
        w.writerow(['C_stranded', m['accession'], m['name'], m['family'], m['order'], n['accession'], n['name'], n['family'], f'{other[1]:.4f}', gcount[m['genus']]])
