"""Write refset.tsv, tree/tips.tsv, tree/tree.named.treefile and tree/build_info.json for this genus check.

Run from the repository root:  python reference-data/genus-checks/camarophyllopsis-va01/scripts/make_tables.py
Inputs: input_meta.tsv and tree/its.fasta in this folder, raw/sources_2026-12-14.json.gz (GenBank), and the
NCBI RefSeq ITS set in reference-data/orientation/ (for RefSeq titles).

Provenance, rule-based (Claude, 2026-12-14; not yet checked by a person):
  NCBI RefSeq ITS records            type      (RefSeq Targeted Loci holds type material only)
  GenBank record citing a journal    published (the record's reference is a paper, not "Unpublished")
  every other GenBank record         unknown   (no publication, no named identifier)
  the query (iNat 375587948)         unknown   (provisional name from its own DNA; the record under review)
"""
import csv, gzip, json, re
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE.parents[2]
CURATOR = "Claude, rule-based (2026-12-14); not yet checked by a person"

meta = list(csv.DictReader(open(HERE / "input_meta.tsv"), delimiter="\t"))
seqs, name = {}, None
for line in open(HERE / "tree" / "its.fasta"):
    line = line.strip()
    if line.startswith(">"):
        name = line[1:].split()[0]; seqs[name] = []
    elif name:
        seqs[name].append(line)
seqs = {k: "".join(v) for k, v in seqs.items()}
refseq = {r["accession"]: r for r in csv.DictReader(gzip.open(ROOT / "reference-data/orientation/refseq_its_fungi.tsv.gz", "rt"), delimiter="\t")}
gb = {r["acc"]: r for r in json.load(gzip.open(HERE / "raw" / "sources_2026-12-14.json.gz"))["rows"]}

refset, tips = [], []
for m in meta:
    acc = m["id"]
    if m["role"] == "query":
        seq_id, url = "inat:375587948", "https://www.inaturalist.org/observations/375587948"
        name, prov, specimen, label = "Camarophyllopsis sp. 'VA01'", "unknown", "iNat 375587948", acc
        note = ("provenance: the query of this genus check; provisional name, filed from its own DNA; "
                "iNat https://www.inaturalist.org/observations/375587948")
        role, why = "ingroup", "the sequence this check is about"
    elif m["source"] == "NCBI RefSeq":
        r = refseq[acc]
        seq_id, url, name, prov, label = f"genbank:{acc}", f"https://www.ncbi.nlm.nih.gov/nuccore/{acc}", r["name"], "type", acc
        specimen = re.sub(r"\s*(internal transcribed spacer|ITS region|small subunit|18S).*$", "", r["title"]).replace(r["name"], "").strip(" ,;")
        note = f"provenance: TYPE MATERIAL: NCBI RefSeq ITS (Targeted Loci); {r['title']}; family {r['family']}"
        if m["role"] == "outgroup":
            role, why = "outgroup", "root of the tree (Hygrophoraceae type)"
        else:
            role, why = "neighbour", f"{r['genus']} (Clavariaceae), NCBI RefSeq type"
    else:
        g = gb[acc]
        seq_id, url, name, specimen, label = f"genbank:{acc}", f"https://www.ncbi.nlm.nih.gov/nuccore/{acc}", g["org"], g["voucher"], acc
        title, _, journal = g["refs"].partition(" | ")
        where = f"; {g['country']}" if g["country"] else ""
        if journal and not journal.startswith("Unpublished"):
            prov = "published"
            note = f"provenance: GenBank cites: {title}, {journal}{where}; ref: {title}"
        else:
            prov = "unknown"
            note = (f"provenance: GenBank record with no publication and no named identifier{where}"
                    + (f"; ref: {title}" if title else ""))
        role, why = "ingroup", ""
    refset.append(dict(seq_id=seq_id, name=name, provenance=prov, specimen=specimen, source_url=url,
                       curator=CURATOR, note=note, sequence=seqs[acc]))
    tips.append(dict(tip_label=label, seq_id=seq_id, name=name, provenance=prov, specimen=specimen, role=role,
                     role_reason=why, source_url=url))

def write(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(rows)
write(HERE / "refset.tsv", refset)

# GenBank still files Hodophilus phaeophyllus under its old name Camarophyllopsis phaeophylla. Every such record sits
# in the Hodophilus clade of this tree (with the 17 Hodophilus types), so the viewer shows the current genus.
REASON = ("GenBank keeps the old name Camarophyllopsis phaeophylla; Birkebak et al. 2016 (Mycologia 108: 860-868) "
          "placed phaeophylla in Hodophilus, the 2020 paper on these records calls it Hodophilus phaeophyllus "
          "(Mycol. Prog. 19: 111-125), and this tree puts the record in the Hodophilus clade. Which species of the "
          "H. phaeophyllus complex it is was not checked")
write(HERE / "name_corrections.tsv",
      [dict(seq_id=r["seq_id"], filed_name=r["name"], corrected_name="Hodophilus phaeophyllus", reason=REASON,
            decided_by="Claude, 2026-12-14; not yet checked by a person")
       for r in refset if r["name"] == "Camarophyllopsis phaeophylla"])
write(HERE / "tree" / "tips.tsv", tips)

tree = (HERE / "tree" / "tree.treefile").read_text()
by_label = {t["tip_label"]: t for t in tips}
def named(mo):
    t = by_label[mo.group(1)]
    pre = "OUTGROUP_" if t["role"] == "outgroup" else ""
    return f"{mo.group(0)[0]}{pre}{re.sub(r'[^A-Za-z0-9.-]+', '_', t['name']).strip('_')}|{t['tip_label']}|{t['provenance']}:"
(HERE / "tree" / "tree.named.treefile").write_text(re.sub(r"[(,]([A-Za-z0-9_.]+):", named, tree))

report = (HERE / "tree" / "tree.iqtree").read_text()
def columns(path):
    lines = open(path).read().split(">")[1].splitlines()
    return len("".join(lines[1:]))
info = dict(
    built="2026-12-14T06:50:25Z",
    what="Genus check for one sequence (iNat 375587948, Camarophyllopsis sp. 'VA01'): a Clavariaceae ITS tree. "
         "Not a pipeline build and not used for verdicts.",
    refset_rows=len(refset), tips=len(tips),
    outgroups=[t["seq_id"] for t in tips if t["role"] == "outgroup"],
    its_region="ITSx full ITS1+5.8S+ITS2 (scripts/concat_regions.py)",
    alignment_columns=columns(HERE / "tree" / "alignment.fasta"),
    trimmed_columns=columns(HERE / "tree" / "alignment.trimmed.fasta"),
    best_model_bic=re.search(r"Best-fit model according to BIC: (\S+)", report).group(1),
    seed="20261214",
    support="SH-aLRT 1000 / UFBoot 1000",
    programs={"ITSx": "1.1.3", "MAFFT": "v7.526", "trimAl": "trimAl v1.5.rev0 build[2024-05-27]",
              "IQ-TREE": "IQ-TREE 3.0.1 built Jul 9 2025"},
    commands="see README.md and tree/tree.log",
    raw="raw/sources_2026-12-14.json.gz + reference-data/orientation (main 39a2a8a)",
)
(HERE / "tree" / "build_info.json").write_text(json.dumps(info, indent=2) + "\n")
from collections import Counter
print(len(tips), Counter(t["role"] for t in tips), Counter(t["provenance"] for t in tips))
