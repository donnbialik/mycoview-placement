"""Build the Clavariaceae genus-check input FASTA + metadata (iNat 375587948, Camarophyllopsis sp. 'VA01')."""
import csv, gzip, json, re, sys
REPO = "/home/user/mycoview-placement/reference-data/orientation/"
QUERY = ("GTCGTAACAAGGTTTCCGTAGGTGAACCTGCGGAWGGATCATTACTGTGATGGATGTGCTAGTCTCGACTTCTTAATCCTCCCTTCAATTTCGTTGCTGGGTGGGGGCCTGACGGCTCAAGAAGAAGGGAAATAAAAGCCTGTTTGGGTGTGCACTCCGATACCAATCCTCTTTTCATACCTTGTGCATCTCTGCCTGCTGGGCAAGAAAAGGACGTTTAAATAATGTTCTTGATTGCTTACGCAGGACATTTTGTATCACAATTTTCAAAGAATGTCTTGATGGCTTAAAAGCAAAATGTAATACAACTTTCAACAATGGATCTCTTGGCTCTCGCATCGATGAAGAACGCAGCGAATTGCGATATGTAATGTGAATTGCAGAATTCAGTGAATCATCGAATCTTTGAACGCATATTGCGCCCTCTGGTTATTCCAGAGGGTATGCCTGTTTGAGTGTCATTAATTTGTCAAACCAACCAACTTGTTTGATTGGTCTTGGATGTTGAGGGTTGCTGGATTTTTTTGATCAGCTCCCTTTAAATATATTAGCTTGGAACACATGAGCCACTTTAGCTTAGGCTGATATGAATATGTCTTGAATGCTTTTGCTGATGTGCTGCTTGTCTAGGCTTATAACTGTCCTATCTCAGGACTGCCTTTAGGCATCATCTTGATCATGACCTCAAATCAGGTAGGATTACCCGCTGAAC")
meta = list(csv.DictReader(gzip.open(REPO + "refseq_its_fungi.tsv.gz", "rt"), delimiter="\t"))
seqs = {}
name = None
for line in gzip.open(REPO + "refseq_its_fungi.fasta.gz", "rt"):
    if line.startswith(">"):
        name = line[1:].split()[0]; seqs[name] = []
    else:
        seqs[name].append(line.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}
rows = []
OUT_GENERA = {"Hygrophorus", "Hygrocybe", "Cuphophyllus", "Gliophorus", "Humidicutis"}
picked_out = {}
for m in meta:
    if m["family"] == "Clavariaceae":
        rows.append(dict(id=m["accession"], name=m["name"], source="NCBI RefSeq", type=m["type_material"], role="ingroup", country="", ref="RefSeq", seq=seqs[m["accession"]]))
    elif m["family"] == "Hygrophoraceae" and m["genus"] in OUT_GENERA and m["type_material"] == "yes" and picked_out.get(m["genus"], 0) < 2:
        picked_out[m["genus"]] = picked_out.get(m["genus"], 0) + 1
        rows.append(dict(id=m["accession"], name=m["name"], source="NCBI RefSeq", type="yes", role="outgroup", country="", ref="RefSeq", seq=seqs[m["accession"]]))
gb = json.load(open(sys.argv[1]))
for r in gb["rows"]:
    if r["org"].startswith("uncultured") or len(r["seq"]) < 500:
        continue
    rows.append(dict(id=r["acc"], name=r["org"], source="GenBank", type="yes" if r["type"] else "", role="ingroup", country=r["country"].split(":")[0], ref=r["refs"][:120], seq=r["seq"]))
rows.append(dict(id="QUERY_iNat375587948", name="Camarophyllopsis sp. 'VA01' (the query)", source="iNat 375587948", type="", role="query", country="USA", ref="", seq=QUERY))
with open("data/input.fasta", "w") as fa, open("data/input_meta.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=[k for k in rows[0] if k != "seq"], delimiter="\t", extrasaction="ignore")
    w.writeheader()
    for r in rows:
        fa.write(f">{r['id']}\n{r['seq']}\n"); w.writerow(r)
from collections import Counter
print(len(rows), Counter(r["role"] for r in rows), Counter(r["name"].split()[0] for r in rows))
