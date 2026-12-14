"""Place a specimen with several loci on a genus's six-locus tree (reference-data/<genus>/multilocus/).

Why: ITS alone can't split some species (Panaeolus: different species share identical ITS, so the ITS
verdict stays "Unresolved" or "A or B"). When a query also has LSU, SSU, tef1, rpb1 or rpb2, its position on
the concatenated, partitioned multi-locus tree is a second, independent reading. It is an exploratory
reading: the multi-locus tree has no leave-one-out calibration like the ITS verdict's, so it never changes
the ITS verdict; it is reported next to it, with its support.

Method:
  1. Each query sequence is assigned to a locus: by a "locus=<name>" word in its FASTA header, else by its best
     adjusted identity (src/mycoview_placement/identity.py) to that locus's reference sequences.
  2. Each is added to its locus alignment with MAFFT --add --keeplength (Katoh & Standley 2013), so the
     reference columns stay as built; the loci are concatenated in partitions.nex order, missing loci as gaps.
  3. IQ-TREE 3 (Wong et al. 2025) searches for the query's best position with the reference tree as a
     topological constraint (-g; the references keep their relationships, only the query moves), under the
     partition models chosen for the tree (concat.best_model.nex), with SH-aLRT (Guindon et al. 2010) support.
  4. The reading: going up from the query, the smallest clade with SH-aLRT >= 80 that holds a documented
     specimen (its ITS record's provenance counts as support in refset.tsv; names as curated in
     name_corrections.tsv; records listed in doubtful_names.tsv don't count), and the documented names in it.
     The smallest clade with any documented specimen, supported or not, is kept as "nearest".

--hide <tip> takes a reference specimen off the tree first (leave-one-out tests: scripts/benchmark_multilocus.py).

Run: python scripts/place_multilocus.py --genus panaeolus --query specimen.fasta --out out_dir
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
from io import StringIO
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from Bio import Phylo  # noqa: E402
from mycoview_placement.genus import load_genus  # noqa: E402
from mycoview_placement.identity import IdentityParams, align_and_score  # noqa: E402
from mycoview_placement.provenance import Provenance, counts_as_support  # noqa: E402

SUPPORTED = 80.0              # SH-aLRT >= 80: the usual threshold for a supported branch (Guindon et al. 2010)
LOCUS_MIN_IDENTITY = 0.70     # below this to every reference of every locus, a sequence is not used


def read_tsv(p: Path) -> list[dict]:
    lines = [l for l in p.read_text(encoding="utf-8").splitlines() if not l.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def read_fasta(p: Path) -> dict[str, str]:
    d, k = {}, None
    for line in Path(p).read_text().splitlines():
        if line.startswith(">"):
            k = line[1:].strip()
            d[k] = ""
        elif k is not None:
            d[k] += line.strip()
    return d


def write_fasta(p: Path, seqs: dict[str, str]) -> None:
    p.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))


def partitions(ml: Path) -> list[tuple[str, int, int]]:
    out = []
    for line in (ml / "partitions.nex").read_text().splitlines():
        line = line.strip()
        if line.startswith("charset"):
            name, rng = line[len("charset"):].strip().rstrip(";").split("=")
            a, b = rng.strip().split("-")
            out.append((name.strip(), int(a), int(b)))
    return out


BIN = os.environ.get("MYCOVIEW_BIN", "")   # --bin: the folder of the programs (the Mac's mamba env), else PATH


def tool(name: str) -> str:
    return (shutil.which(name, path=BIN) if BIN else None) or shutil.which(name) or name


def assign_loci(query: dict[str, str], locus_refs: dict[str, dict[str, str]], sample: int = 25) -> dict[str, tuple]:
    """{header: (locus, best identity)}: the header's locus=<name> word if any, else the best-matching locus."""
    out = {}
    for h, s in query.items():
        named = [w.split("=", 1)[1] for w in h.split() if w.startswith("locus=")]
        if named and named[0] in locus_refs:
            out[h] = (named[0], None)
            continue
        best = (None, 0.0)
        for locus, refs in locus_refs.items():
            for r in list(refs.values())[:sample]:
                v = align_and_score(s.upper(), r, IdentityParams()).identity
                if v > best[1]:
                    best = (locus, v)
        if best[1] >= LOCUS_MIN_IDENTITY:
            out[h] = best
    return out


# Loci a query is placed with. The tree is built from all six; LSU and SSU are left out of the query by default
# because the 2026-12-14 Panaeolus comparison (README "Which loci help") found they add wrong readings:
# ITS alone 106/15/33, ITS + tef1/rpb1/rpb2 110/19/25, all six 105/20/29 (right/group/wrong, 154 specimens).
DEFAULT_LOCI = ("ITS", "tef1", "rpb1", "rpb2")


def place(genus: str, query: dict[str, str], out: Path, hide: str = "", threads: int = 1,
          seed: int = 20261214, use_loci: tuple[str, ...] | None = DEFAULT_LOCI) -> dict:
    G = load_genus(genus)
    ml = G.path("multilocus")
    out.mkdir(parents=True, exist_ok=True)
    parts = partitions(ml)
    aln = {locus: read_fasta(ml / "alignments" / f"{locus}.fasta") for locus, _, _ in parts}
    for locus in aln:
        aln[locus] = {k.split()[0]: v for k, v in aln[locus].items() if k.split()[0] != hide}
    locus_refs = {locus: {k: v.replace("-", "").upper() for k, v in a.items() if v.replace("-", "")}
                  for locus, a in aln.items()}
    loci = assign_loci(query, locus_refs)
    if use_loci:
        skipped = sorted({lc for lc, _v in loci.values() if lc not in use_loci})
        loci = {h: lv for h, lv in loci.items() if lv[0] in use_loci}
    else:
        skipped = []
    if not loci:
        note = "no query sequence matched any locus of the multi-locus tree"
        if skipped:
            note = f"only {', '.join(skipped)} given; queries are placed with {', '.join(use_loci)}"
        return dict(status="no_locus", note=note, skipped_loci=skipped)
    qname = "QUERY"
    qcols = {}
    for h, (locus, _v) in loci.items():
        if locus in qcols:
            continue                                   # one sequence per locus: the first one given
        ref_f, add_f = out / f"{locus}.ref.fasta", out / f"{locus}.add.fasta"
        write_fasta(ref_f, aln[locus])
        write_fasta(add_f, {qname: query[h].replace("-", "").upper()})
        res = subprocess.run([tool("mafft"), "--quiet", "--thread", str(threads), "--add", str(add_f),
                              "--keeplength", str(ref_f)], capture_output=True, text=True, check=True)
        added = {}
        k = None
        for line in res.stdout.splitlines():
            if line.startswith(">"):
                k = line[1:].split()[0]
                added[k] = ""
            elif k:
                added[k] += line.strip()
        qcols[locus] = added[qname].upper()
    taxa = sorted({t for a in aln.values() for t in a})
    concat = {}
    for t in taxa + [qname]:
        row = []
        for locus, a, b in parts:
            n = b - a + 1
            if t == qname:
                row.append(qcols.get(locus, "-" * n))
            else:
                row.append(aln[locus].get(t, "-" * n))
        concat[t] = "".join(row)
    write_fasta(out / "concat.fasta", concat)
    ref_tree = Phylo.read(ml / "concat.treefile", "newick")
    if hide:
        ref_tree.prune(hide)
    for c in ref_tree.find_clades():
        c.branch_length = None
        c.confidence = None
        if not c.is_terminal():
            c.name = None
    buf = StringIO()
    Phylo.write(ref_tree, buf, "newick")
    (out / "constraint.tree").write_text(buf.getvalue().replace(":0.00000", ""))
    cmd = [tool("iqtree3"), "-s", str(out / "concat.fasta"), "-p", str(ml / "concat.best_model.nex"),
           "-g", str(out / "constraint.tree"), "--alrt", "1000", "-T", str(threads), "--seed", str(seed),
           "--prefix", str(out / "placed"), "-redo", "--quiet"]
    subprocess.run(cmd, check=True, capture_output=True)
    return dict(status="placed", loci=sorted(qcols), skipped_loci=skipped, cmd=" ".join(cmd),
                **reading(G, out / "placed.treefile", qname))


def reading(G, treefile: Path, qname: str) -> dict:
    ml = G.path("multilocus")
    spec = {r["tip_label"]: r for r in read_tsv(ml / "specimens.tsv")}
    prov = {r["seq_id"]: r["provenance"] for r in read_tsv(G.path("refset.tsv"))}
    doubtful = {r["seq_id"] for r in read_tsv(G.path("doubtful_names.tsv"))} \
        if G.path("doubtful_names.tsv").exists() else set()
    outgroup = json.loads((ml / "build_info.json").read_text()).get("outgroup_tips", [])

    def documented(tip):
        s = spec.get(tip)
        if not s or s.get("role") != "ingroup":
            return False
        recs = [r for r in s["all_records"].split("; ") if r]
        its = [r for r in recs if r.split(":")[-1] == s.get("ITS")] or recs
        return any(counts_as_support(Provenance(prov.get(r, "unknown"))) and r not in doubtful for r in its)

    tree = Phylo.read(treefile, "newick")
    og = [t for t in tree.get_terminals() if t.name in outgroup]
    if og:
        try:
            tree.root_with_outgroup(*og) if len(og) > 1 else tree.root_with_outgroup(og[0])
        except ValueError:
            pass
    q = next(t for t in tree.get_terminals() if t.name == qname)
    path = tree.get_path(q)                  # root -> ... -> q

    def support(clade):
        if clade.confidence is not None:
            return float(clade.confidence)
        try:
            return float(str(clade.name).split("/")[0]) if clade.name else None
        except ValueError:
            return None

    def summary(clade):
        tips = [t.name for t in clade.get_terminals() if t.name != qname]
        docs = [t for t in tips if documented(t)]
        return dict(names=sorted({spec[t]["name"] for t in docs}), documented_in_clade=len(docs),
                    clade_size=len(tips), sh_alrt=support(clade), documented_tips=sorted(docs)[:12])
    nearest = supported = None
    for clade in reversed(path[:-1]):
        sm = summary(clade)
        if not sm["documented_in_clade"]:
            continue
        nearest = nearest or sm
        if (sm["sh_alrt"] or 0) >= SUPPORTED or clade is path[0]:
            supported = sm
            break
    if not nearest:
        return dict(names=[], documented_in_clade=0, clade_size=0, sh_alrt=None, pendant=None)
    return dict(**supported, nearest=nearest, pendant=round(q.branch_length or 0.0, 5))


def describe(r: dict) -> str:
    if r.get("status") != "placed":
        return "Six-locus reading: " + r.get("note", "not placed")
    if not r["names"]:
        return "Six-locus reading: no documented specimen near it on the multi-locus tree"
    sup = f"SH-aLRT {r['sh_alrt']:g}" if r.get("sh_alrt") is not None else "no support value"
    loci = ", ".join(r["loci"])
    if r.get("skipped_loci"):
        loci += f"; {', '.join(r['skipped_loci'])} not used"
    if len(r["names"]) == 1:
        return (f"Six-locus reading (exploratory, {loci}): the smallest supported clade around it holds documented "
                f"{r['names'][0]} only ({r['documented_in_clade']} documented of {r['clade_size']} specimens; {sup})")
    return (f"Six-locus reading (exploratory, {loci}): the smallest supported clade around it holds documented "
            f"{', '.join(r['names'])} ({r['documented_in_clade']} documented of {r['clade_size']} specimens; {sup})")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genus", required=True)
    ap.add_argument("--query", required=True, help="FASTA: the specimen's sequences, any of the tree's loci")
    ap.add_argument("--out", required=True)
    ap.add_argument("--hide", default="", help="tip of the multi-locus tree to leave out first")
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--bin", default="", help="folder holding mafft and iqtree3 (default: $MYCOVIEW_BIN, then PATH)")
    ap.add_argument("--loci", default=",".join(DEFAULT_LOCI),
                    help="query loci to place with, comma-separated, or 'all' (default: ITS,tef1,rpb1,rpb2)")
    a = ap.parse_args()
    global BIN
    BIN = a.bin or BIN
    use = None if a.loci == "all" else tuple(x.strip() for x in a.loci.split(",") if x.strip())
    r = place(a.genus, read_fasta(Path(a.query)), Path(a.out), a.hide, a.threads, use_loci=use)
    r["text"] = describe(r)
    (Path(a.out) / "reading.json").write_text(json.dumps(r, indent=1))
    print(r["text"])


if __name__ == "__main__":
    main()
