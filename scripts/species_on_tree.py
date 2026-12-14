"""Does each documented species form its own clade? A check of species boundaries on a genus's trees.

For every described name with at least 2 documented records (provenance that counts as support, names as curated,
doubtful_names.tsv left out), on the ITS tree (tree/) and on the multi-locus tree (multilocus/viewer/, written by
scripts/multilocus_viewer_input.py), it finds the smallest clade holding all of that name's documented tips and
reports which other documented names fall inside it, and the clade's support (SH-aLRT/UFBoot; on the multi-locus
tree also gCF/sCF). A name is "separate" on a tree when no other documented name falls inside its clade, and
"separate, supported" when that clade also has SH-aLRT >= 80 and UFBoot >= 95.

This is what look-alike groups (genus.json inseparable_pairs) should agree with: names that are not separate on
any tree are candidates for a group; names separate on the multi-locus tree but not on ITS are where the other
loci add information. Writes reference-data/<genus>/multilocus/species_on_tree.tsv.

Run: python scripts/species_on_tree.py --genus panaeolus
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from Bio import Phylo  # noqa: E402
from mycoview_placement.genus import load_genus  # noqa: E402
from mycoview_placement.provenance import Provenance, counts_as_support  # noqa: E402

COLUMNS = ["name", "its_documented", "its_status", "its_others_inside", "its_support",
           "ml_documented", "ml_status", "ml_others_inside", "ml_support", "ml_gcf", "ml_scf", "loci_add"]


def read_tsv(p: Path) -> list[dict]:
    lines = [l for l in p.read_text(encoding="utf-8").splitlines() if not l.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def firm(n: str) -> bool:
    w = n.split()
    return len(w) == 2 and "'" not in n and w[1] not in ("sp.", "cf.", "aff.")


def check(treefile: Path, tips: list[dict], outgroup: list[str], conc: dict | None = None) -> dict:
    tree = Phylo.read(treefile, "newick")
    og = [t for t in tree.get_terminals() if t.name in outgroup]
    if og:
        try:
            tree.root_with_outgroup(*og)
        except ValueError:
            tree.root_with_outgroup(og[0])
    doc = defaultdict(list)
    name_of = {}
    for t in tips:
        name_of[t["tip_label"]] = t["name"]
        if t["_doc"]:
            doc[t["name"]].append(t["tip_label"])
    present = {t.name for t in tree.get_terminals()}
    all_tips = frozenset(present)
    out = {}
    for n, ids in doc.items():
        ids = [i for i in ids if i in present]
        if len(ids) < 2:
            continue
        clade = tree.common_ancestor(*ids)
        inside = [t.name for t in clade.get_terminals()]
        others = sorted({name_of[i] for i in inside if i in name_of and name_of[i] != n
                         and i in {x for v in doc.values() for x in v}})
        label = clade.name or (str(clade.confidence) if clade.confidence is not None else "")
        parts = label.split("/") if label else []
        try:
            sh, uf = float(parts[0]), float(parts[1])
        except (IndexError, ValueError):
            sh = uf = None
        status = ("separate, supported" if not others and sh is not None and sh >= 80 and uf >= 95 else
                  "separate" if not others else "shares a clade")
        row = dict(documented=len(ids), status=status, others=others, support=label)
        if conc is not None:
            k = frozenset(inside)
            a, b = "|".join(sorted(k)), "|".join(sorted(all_tips - k))
            key = (a if len(k) < len(all_tips - k) else b) if len(k) != len(all_tips - k) else min(a, b)
            c = conc.get(key, {})
            row.update(gcf=c.get("gCF", ""), scf=c.get("sCF", ""))
        out[n] = row
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genus", required=True)
    a = ap.parse_args()
    G = load_genus(a.genus)
    corr = {r["seq_id"]: r["corrected_name"] for r in read_tsv(G.path("name_corrections.tsv"))} \
        if G.path("name_corrections.tsv").exists() else {}
    prov = {r["seq_id"]: r["provenance"] for r in read_tsv(G.path("refset.tsv"))}
    doubtful = {r["seq_id"] for r in read_tsv(G.path("doubtful_names.tsv"))} \
        if G.path("doubtful_names.tsv").exists() else set()

    its_tips = read_tsv(G.path("tree/tips.tsv"))
    for t in its_tips:
        t["name"] = corr.get(t["seq_id"], t["name"])
        t["provenance"] = prov.get(t["seq_id"], t["provenance"])
        t["_doc"] = (t["role"] == "ingroup" and firm(t["name"]) and t["seq_id"] not in doubtful
                     and counts_as_support(Provenance(t["provenance"])))
    its_og = [o.split(":", 1)[-1] for o in json.loads(G.path("tree/build_info.json").read_text()).get("outgroups", [])]
    its = check(G.path("tree/tree.treefile"), its_tips, its_og)

    v = G.path("multilocus/viewer")
    ml_tips = read_tsv(v / "tips.tsv")
    for t in ml_tips:
        t["_doc"] = (t["role"] == "ingroup" and firm(t["name"]) and t["seq_id"] not in doubtful
                     and counts_as_support(Provenance(t["provenance"])))
    ml_og = [o.split(":", 1)[-1] for o in json.loads((v / "build_info.json").read_text()).get("outgroups", [])]
    conc = json.loads((v / "concordance.json").read_text())["branches"]
    ml = check(v / "tree.treefile", ml_tips, ml_og, conc)

    rows = []
    for n in sorted(set(its) | set(ml)):
        i, m = its.get(n, {}), ml.get(n, {})
        add = ("" if not i or not m else
               "separates it" if m["status"] != "shares a clade" and i["status"] == "shares a clade" else
               "loses it" if m["status"] == "shares a clade" and i["status"] != "shares a clade" else
               "same")
        rows.append(dict(name=n, its_documented=i.get("documented", ""), its_status=i.get("status", "fewer than 2 documented"),
                         its_others_inside="; ".join(i.get("others", [])), its_support=i.get("support", ""),
                         ml_documented=m.get("documented", ""), ml_status=m.get("status", "fewer than 2 documented"),
                         ml_others_inside="; ".join(m.get("others", [])), ml_support=m.get("support", ""),
                         ml_gcf=m.get("gcf", ""), ml_scf=m.get("scf", ""), loci_add=add))
    out = G.path("multilocus/species_on_tree.tsv")
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {out}: {len(rows)} names")


if __name__ == "__main__":
    main()
