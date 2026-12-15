"""Turn a genus's multi-locus tree (reference-data/<genus>/multilocus/) into the input export_tree_review.py reads.

The six-locus tree names its tips by specimen (name, voucher, accession); the reviewer viewer wants one row per tip
in a tips.tsv like the ITS tree's, a newick with SH-aLRT/UFBoot node labels, and a build_info.json. This writes
reference-data/<genus>/multilocus/viewer/:

  tree.treefile      concat.treefile, tips renamed to an accession (the specimen's ITS record, else its first
                     record), node labels SH-aLRT/UFBoot as IQ-TREE wrote them
  tips.tsv           tip_label, seq_id, name, provenance, specimen, role, role_reason, source_url, bp, ambiguous,
                     loci, other_records, records (locus:accession the tree used for each locus). Name: as curated (the multi-locus build applies name_corrections.tsv).
                     Provenance: the specimen's ITS record in refset.tsv (curation applied), else "unknown".
                     bp / ambiguous: over all of the specimen's loci in the concatenated alignment.
  concordance.json   for each branch (key: the tips on its smaller side, sorted, joined by "|"), the gene concordance factor (gCF,
                     Minh et al. 2020) and site concordance factor (sCF, Mo et al. 2022, likelihood version)
                     from concord_gcf.cf.stat and concord_scf.cf.stat
  build_info.json    built, tips, model, outgroups, programs, loci, alignment lengths
  alignment.fasta    concatenated.fasta (trimmed, loci end to end in the order of loci) under the tips' names, for
                     the website's alignment view

Then: python scripts/export_tree_review.py --genus panaeolus --tree-dir multilocus/viewer --current-names --out ...
Run:  python scripts/multilocus_viewer_input.py --genus panaeolus
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from io import StringIO
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from Bio import Phylo  # noqa: E402
from mycoview_placement.genus import load_genus  # noqa: E402

TIP_COLUMNS = ["tip_label", "seq_id", "name", "provenance", "specimen", "role", "role_reason", "source_url",
               "bp", "ambiguous", "loci", "other_records", "records"]


def read_tsv(p: Path) -> list[dict]:
    lines = [l for l in p.read_text(encoding="utf-8").splitlines() if not l.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def read_fasta(p: Path) -> dict[str, str]:
    d, k = {}, None
    for line in p.read_text().splitlines():
        if line.startswith(">"):
            k = line[1:].split()[0]
            d[k] = ""
        elif k:
            d[k] += line.strip()
    return d


def clade_support(treefile: Path) -> dict[frozenset, list[str]]:
    """{tips of a branch: the node label's '/'-separated numbers}."""
    tree = Phylo.read(treefile, "newick")
    out = {}
    for c in tree.get_nonterminals():
        label = c.name if c.name else (str(c.confidence) if c.confidence is not None else "")
        if label:
            out[frozenset(t.name for t in c.get_terminals())] = label.split("/")
    return out


def branch_key(side: frozenset, all_tips: frozenset) -> str:
    """A branch's key, whichever way the tree is rooted: its smaller side's tips, sorted, joined by '|'
    (on a tie, the side whose joined string sorts first). The viewer computes the same key."""
    a, b = "|".join(sorted(side)), "|".join(sorted(all_tips - side))
    if len(side) != len(all_tips - side):
        return a if len(side) < len(all_tips - side) else b
    return min(a, b)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genus", required=True)
    a = ap.parse_args()
    G = load_genus(a.genus)
    ml = G.path("multilocus")
    out = ml / "viewer"
    out.mkdir(exist_ok=True)
    info = json.loads((ml / "build_info.json").read_text())
    spec = read_tsv(ml / "specimens.tsv")
    refset = {r["seq_id"]: r for r in read_tsv(G.path("refset.tsv"))}
    concat = read_fasta(ml / "concatenated.fasta")

    ids, rows = {}, []
    for s in spec:
        recs = [r for r in s["all_records"].split("; ") if r]
        its = next((r for r in recs if r.split(":")[-1] == s["ITS"]), None) if s["ITS"] else None
        main_rec = its or (recs[0] if recs else f"genbank:{s['tip_label'].rsplit('_', 1)[-1]}")
        src, acc = main_rec.split(":", 1)
        tid = acc if src == "genbank" else f"{src}_{acc.split('/')[0]}"     # inat:184933883/ITS -> inat_184933883
        if tid in ids.values():
            tid = f"{tid}_{len(ids)}"
        ids[s["tip_label"]] = tid
        seq = concat.get(s["tip_label"], "").upper().replace("-", "")
        loci = [x for x in ("ITS", "LSU", "SSU", "tef1", "rpb1", "rpb2") if s.get(x)]
        prov = refset.get(main_rec, {}).get("provenance", "unknown") if its else "unknown"
        if s.get("type"):
            prov = "type" if prov == "unknown" else prov
        rows.append(dict(
            tip_label=tid, seq_id=main_rec, name=s["name"], provenance=prov or "unknown", specimen=s["voucher"],
            role="ingroup" if s["role"] == "ingroup" else "outgroup",
            role_reason="" if s["role"] == "ingroup" else "outside Panaeolus (root and relatives)",
            source_url=(f"https://www.ncbi.nlm.nih.gov/nuccore/{acc}" if src == "genbank" else
                        f"https://www.inaturalist.org/observations/{acc.split('/')[0]}" if src == "inat" else ""),
            bp=len(seq), ambiguous=sum(c not in "ACGT" for c in seq), loci=",".join(loci),
            other_records="; ".join(r for r in recs if r != main_rec),
            records="; ".join(f"{x}:{s[x]}" for x in loci)))
    with open(out / "tips.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=TIP_COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    # the concatenated, trimmed alignment the tree was built from, under the viewer's tip names, for the alignment view
    with open(out / "alignment.fasta", "w") as f:
        for s in spec:
            f.write(f">{ids[s['tip_label']]}\n{concat[s['tip_label']]}\n")

    tree = Phylo.read(ml / "concat.treefile", "newick")
    for t in tree.get_terminals():
        t.name = ids[t.name]
    buf = StringIO()
    Phylo.write(tree, buf, "newick", format_branch_length="%.10f")
    (out / "tree.treefile").write_text(buf.getvalue().strip() + "\n")

    def renamed(sup):
        return {frozenset(ids[x] for x in k): v for k, v in sup.items()}
    gcf = renamed(clade_support(ml / "concord_gcf.cf.tree"))
    scf = renamed(clade_support(ml / "concord_scf.cf.tree"))
    conc = {}
    all_tips = frozenset(ids.values())
    for c in tree.get_nonterminals():
        k = frozenset(t.name for t in c.get_terminals())
        g = gcf.get(k) or gcf.get(all_tips - k)
        s = scf.get(k) or scf.get(all_tips - k)
        entry = {}
        if g and len(g) >= 3:
            entry["gCF"] = float(g[2])
        if s and len(s) >= 3:
            entry["sCF"] = float(s[2])
        if entry and k != all_tips:
            conc[branch_key(k, all_tips)] = entry
    (out / "concordance.json").write_text(json.dumps(dict(
        about="gCF: % of single-locus trees (ITS, LSU, SSU, tef1, rpb1, rpb2) that contain the branch (Minh et al. 2020); "
              "sCF: % of informative alignment sites that agree with it (likelihood sCF, Mo et al. 2022). From IQ-TREE 3 "
              "--gcf and --scfl. gCF and sCF near or below 33 mean the data are split three ways about this branch.",
        branches=conc), indent=0) + "\n")

    (out / "build_info.json").write_text(json.dumps(dict(
        built=info["built"], genus=G.name, tips=len(rows),
        best_model_bic="partitioned: " + info.get("best_partition_model", ""),
        outgroups=[f"genbank:{ids[t]}" for t in info.get("outgroup_tips", [])],
        programs={"ITSx": info["versions"].get("ITSx", ""), "MAFFT": info["versions"].get("mafft", ""),
                  "trimAl": info["versions"].get("trimal", ""), "IQ-TREE": info["versions"].get("iqtree", "")},
        loci=info["loci"], alignment_lengths=info["alignment_lengths"], ufboot_converged=info.get("ufboot_converged"),
        source="reference-data/" + G.dir.name + "/multilocus (concat.treefile, specimens.tsv, concord_*.cf.stat)"),
        indent=1) + "\n")
    print(f"wrote {out}: {len(rows)} tips, {len(conc)} branches with concordance")


if __name__ == "__main__":
    main()
