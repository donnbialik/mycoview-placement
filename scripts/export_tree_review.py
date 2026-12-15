"""Export a genus's reference tree for the reviewer tree viewer on mycoview.com (contract mv-tree-review/1).

What it is for: an expert opens the tree in the browser, sees in red the GenBank sequences the tool cannot
decide on ("needs review": GenBank records whose name rests on nothing independent, provenance "unknown"),
clicks one, and reads why it was flagged, what the tree says about it, and links to check it. Their answer
(use it / the name is wrong / don't use it) is recorded on the website; the owner downloads the answers
(contract mv-tree-answers/1) from the Explorer's set-up page to bring the decisions back here.

One JSON file holds everything the viewer needs, so the page never has to call back to this repository:
  newick       the tree exactly as built (tree/tree.treefile; tips are tip labels such as HM562195.1)
  tips         one row per tip: label, name, provenance, role, specimen, identical copies sharing the tip, and where
               the specimen was collected (country, region, year; src/mycoview_placement/origin.py)
  review       for each tip that needs review: why, what its part of the tree holds, a suggestion, links
  provenance   what each provenance means, in plain words (shown in the viewer's legend)

  python scripts/export_tree_review.py --genus pluteus --out /tmp/pluteus-tree-review.json

The file contains nothing that is not already public in this repository (no iNat logins, no coordinates; places only to country and state/province).
Upload it on the Explorer's set-up page (owner), then send reviewers the link /explorer/tree/?id=<id>.
"""
from __future__ import annotations

import argparse
import base64
import csv
import gzip
import hashlib
import io
import json
import re
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from mycoview_placement import __version__  # noqa: E402
from mycoview_placement.provenance import EXPLANATION, Provenance  # noqa: E402
from mycoview_placement.origin import origin_of, origins_from_sources  # noqa: E402
from mycoview_placement.treemethods import tree_methods  # noqa: E402
from mycoview_placement.treepublish import content_sha256, revision_id  # noqa: E402

CONTRACT = "mv-tree-review/1"
# "Tree agrees": a GenBank tip the tree supports strongly enough to show pale green and confirm in batches. It is a hint
# for reviewers, never support: the record keeps provenance "unknown" until a person answers. All three must hold:
TREE_AGREES_MAX_DISTANCE = 0.01   # nearest documented sequence of the same name, substitutions per site
TREE_AGREES_MIN_DOCUMENTED = 2    # documented sequences of that name in the tip's part of the tree
TREE_AGREES_RULE = (f"Tree agrees (pale green): the only documented name in the tip's part of the tree is its own name, "
                    f"at least {TREE_AGREES_MIN_DOCUMENTED} documented sequences carry it, and the nearest one is at most "
                    f"{TREE_AGREES_MAX_DISTANCE} substitutions per site away. A hint for reviewers, not support: the record "
                    f"stays 'needs review' until a person answers.")


def tree_agrees(verdict: str, name: str, ctx: dict) -> bool:
    docs, near = ctx.get("documented") or {}, ctx.get("nearest_documented")
    return (verdict == "agrees" and list(docs) == [name] and docs[name] >= TREE_AGREES_MIN_DOCUMENTED
            and bool(near) and near["name"] == name and near["distance"] <= TREE_AGREES_MAX_DISTANCE)
DOCUMENTED = {"type", "published", "expert_vouchered", "specialist_unvouchered", "expert_unvouchered"}
# How far up the tree to look for documented neighbours: the smallest clade holding at least this many.
CONTEXT_MIN_DOCUMENTED = 3
TIP_FIELDS = ["id", "name", "provenance", "role", "specimen", "source", "copies", "bp", "ambiguous", "country", "region", "year"]

# Approximate ages in the viewer: tree distance (substitutions per site, from a node down to its tips) divided by an ITS
# substitution rate. Ryberg & Matheny (2012) estimated ITS1-5.8S-ITS2 rates for six Agaricales lineages: means from 1.42
# (Hydnangiaceae) to 5.84 (Cortinarius) substitutions per site per billion years, median 3.1. No rate has been measured
# for this genus, so the viewer shows the median with the lowest and highest lineage means as the range.
CLOCK = dict(
    marker="ITS", rate_per_site_per_myr=0.0031, rate_low=0.00142, rate_high=0.00584,
    source="Ryberg M, Matheny PB (2012) Asynchronous origins of ectomycorrhizal clades of Agaricales. Proc R Soc B "
           "279:2003-2011, Table 3 (ITS1-5.8S-ITS2 rates in six Agaricales lineages)",
    url="https://doi.org/10.1098/rspb.2011.2428",
    caveat="A rough guide, not a dated tree. The rate was measured in other Agaricales, not in this genus; this is a "
           "maximum-likelihood tree without a clock, so its branches do not line up in time; and the oldest branching "
           "points are the least reliable: ITS is hard to line up across a whole genus (which adds differences) and changes "
           "pile up on old branches (which hides them), so deep ages can be off several-fold either way.")
SUPPORT = dict(
    format="SH-aLRT/UFBoot", program="IQ-TREE",
    thresholds="A branch is well supported at SH-aLRT >= 80 and UFBoot >= 95 (IQ-TREE documentation; Guindon et al. 2010, "
               "Hoang et al. 2018).",
    url="https://iqtree.github.io/doc/Frequently-Asked-Questions#how-do-i-interpret-ultrafast-bootstrap-ufboot-support-values")


SUPPORT_MULTI = dict(
    SUPPORT,
    thresholds="A branch is well supported at SH-aLRT >= 80 and UFBoot >= 95 (IQ-TREE documentation; Guindon et al. 2010, "
               "Hoang et al. 2018). On this six-locus tree each branch also shows gCF (% of the single-locus trees that "
               "contain it) and sCF (% of informative sites that agree with it); values near or below 33 mean the loci "
               "or sites are split about the branch even when SH-aLRT and UFBoot are high (Minh et al. 2020; Mo et al. "
               "2022). UFBoot did not fully converge on this tree, so read UFBoot with that in mind.")


def read_tsv(p: Path):
    with p.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


class Node:
    __slots__ = ("name", "length", "label", "children", "parent")

    def __init__(self, parent=None):
        self.name, self.length, self.label, self.children, self.parent = "", 0.0, "", [], parent


def parse_newick(text: str) -> Node:
    """Iterative Newick parser (deep, ladder-like trees of thousands of tips break recursive ones)."""
    text = text.strip().rstrip(";")
    root = cur = Node()
    i, n = 0, len(text)
    tok = re.compile(r"([^:,();\[\]]*)(?::([0-9.eE+-]+))?")
    while i < n:
        c = text[i]
        if c == "(":
            child = Node(cur)
            cur.children.append(child)
            cur = child
            i += 1
        elif c == ",":
            sib = Node(cur.parent)
            cur.parent.children.append(sib)
            cur = sib
            i += 1
        elif c == ")":
            cur = cur.parent
            i += 1
            m = tok.match(text, i)
            cur.label, cur.length = m.group(1), float(m.group(2) or 0)
            i = m.end()
        else:
            m = tok.match(text, i)
            cur.name, cur.length = m.group(1), float(m.group(2) or 0)
            i = m.end()
    return root


def tips_below(node: Node):
    out, stack = [], [node]
    while stack:
        x = stack.pop()
        if x.children:
            stack.extend(x.children)
        else:
            out.append(x)
    return out


def depth_map(root: Node):
    d, stack = {id(root): 0.0}, [root]
    while stack:
        x = stack.pop()
        for c in x.children:
            d[id(c)] = d[id(x)] + c.length
            stack.append(c)
    return d


def source_path(gdir: Path) -> str:
    """The folder's path in this repository (reference-data/<genus>, or deeper for genus checks)."""
    try:
        return gdir.resolve().relative_to(ROOT).as_posix()
    except ValueError:
        return f"reference-data/{gdir.name}"


def name_kind(name: str, genus: str) -> str:
    w = name.split()
    if len(w) < 2 or w[1] in ("sp.", "sp") and len(w) == 2:
        return "genus_only"
    if "'" in name or "sp." in w or "cf." in w or "aff." in w:
        return "provisional"
    return "named"


URL = re.compile(r"https://[^\s,;()]+")
SH = re.compile(r"\b(SH\d+\.\d+FU)\b")


def links_for(row: dict, tip: dict) -> list[list[str]]:
    acc = row["seq_id"].split(":", 1)[1]
    out = [["GenBank record", row["source_url"] or f"https://www.ncbi.nlm.nih.gov/nuccore/{acc}"]]
    for u in dict.fromkeys(URL.findall(row.get("note", ""))):
        u = u.rstrip(".")
        if "inaturalist.org/observations/" in u:
            out.append([f"iNaturalist observation {u.rsplit('/', 1)[1]}", u])
        elif "doi.org" in u:
            out.append(["Paper (DOI)", u])
    for sh in dict.fromkeys(SH.findall(row.get("note", ""))):
        out.append([f"UNITE species hypothesis {sh}", f"https://doi.org/10.15156/BIO/{sh}"])
    q = f'"{acc.split(".")[0]}"' + (f' OR "{tip["specimen"]}"' if tip.get("specimen") else "")
    out.append(["Search the literature (Google Scholar)", "https://scholar.google.com/scholar?q=" + q.replace(" ", "+")])
    return out


def why_unknown(note: str) -> str:
    m = re.match(r"provenance:\s*([^;]+(?:;[^;]*publication)?)", note or "")
    return (m.group(1).strip() if m else "nothing in the record says what the name rests on").rstrip(".")


def context(tipnode: Node, info: dict, depth: dict, max_clade: int):
    """The smallest clade above the tip with enough documented tips (but no bigger than max_clade tips), the nearest
    documented tip in it, and the closest relatives of any kind (to catch a sequence sitting with another genus)."""
    node, docs, sisters = tipnode, [], []
    while node.parent is not None:
        up = node.parent
        below = tips_below(up)
        if len(below) > max_clade and docs:
            break
        node = up
        if not sisters:
            sisters = [t for t in below if t is not tipnode]
        docs = [t for t in below if t is not tipnode and info.get(t.name, {}).get("provenance") in DOCUMENTED]
        if len(docs) >= CONTEXT_MIN_DOCUMENTED or len(below) > max_clade:
            break
    names = Counter(info[t.name]["name"] for t in docs)
    # Path length tip -> nearest documented tip, through their common ancestor `node` or below.
    anc_depth = {}
    x = tipnode
    while x is not None:
        anc_depth[id(x)] = depth[id(x)]
        x = x.parent
    best = None
    for t in docs:
        y = t
        while id(y) not in anc_depth:
            y = y.parent
        dist = depth[id(tipnode)] + depth[id(t)] - 2 * depth[id(y)]
        if best is None or dist < best[0]:
            best = (dist, t.name)
    size = len(tips_below(node))
    outside = sorted({info[t.name]["name"] for t in sisters if info[t.name]["role"] != "ingroup"})
    return dict(clade_tips=size, clade_support=node.label or "", documented=dict(names.most_common(15)),
                closest_relatives=[[t.name, info[t.name]["name"], info[t.name]["role"]] for t in sisters[:6]],
                sits_with_other_genus=outside,
                nearest_documented=dict(tip=best[1], name=info[best[1]]["name"], provenance=info[best[1]]["provenance"],
                                        distance=round(best[0], 5)) if best else None)


def assess(name: str, kind: str, ctx: dict, genus: str):
    docs = ctx["documented"]
    if ctx.get("sits_with_other_genus"):
        return ("other_genus", f"It sits right next to {', '.join(ctx['sits_with_other_genus'][:3])}, which the tree holds as outside {genus} "
                f"(root or neighbour genus). It may not be {genus} at all.", f"Check whether it is {genus}; if not, say \"don't use it\" (wrong genus).")
    top = next(iter(docs), None)
    near = ctx["nearest_documented"]
    if kind == "genus_only":
        return ("genus_only", f"Filed only as {genus}. " + (f"The tree puts it nearest documented {near['name']}." if near else ""),
                "Name it if you can, or leave it unused.")
    if kind == "provisional":
        return ("provisional", f"A provisional name ({name}). " + (f"Its nearest documented neighbour is {near['name']}." if near else ""),
                "Say whether it is a described species, or keep it as a provisional group.")
    if not docs:
        return ("no_neighbours", f"No documented sequence sits near it in the tree (within {ctx['clade_tips']} tips), so the tree cannot check its name.",
                "Use it only if you know this species from other evidence.")
    if name == top and near and near["name"] == name:
        return ("agrees", f"Its name matches the documented sequences around it ({docs[name]} documented {name}, nearest one {'with no difference on the tree' if near['distance'] < 0.00005 else '%.4f substitutions/site away' % near['distance']}).",
                "Probably usable: check the record and say \"use it\".")
    if name in docs:
        return ("mixed", f"Its part of the tree holds documented {', '.join(f'{k} ({v})' for k, v in list(docs.items())[:4])}; {name} is among them but not the main name.",
                "Look closely: the name may be right, or this may be one of the look-alikes.")
    return ("conflicts", f"Named {name}, but no documented {name} sits near it: the documented sequences around it are "
            f"{', '.join(f'{k} ({v})' for k, v in list(docs.items())[:4])}.",
            f"Possibly misnamed: is it {top}?")


def record_link(locus: str, rec: str) -> list[str]:
    """[locus, label, url] for one record a multi-locus specimen used: a GenBank accession or an iNat observation."""
    if rec.startswith("inat:"):
        obs = rec[5:].split("/")[0]
        return [locus, f"iNat {obs}", f"https://www.inaturalist.org/observations/{obs}"]
    acc = rec.split(":", 1)[-1]
    return [locus, acc, f"https://www.ncbi.nlm.nih.gov/nuccore/{acc}"]


def locus_ranges(bundle: dict):
    """(locus, first column, last column) of each locus in the concatenation, 1-based."""
    out, at = [], 1
    for l in bundle.get("loci", []):
        n = bundle.get("alignment_lengths", {}).get(l, 0)
        out.append((l, at, at + n - 1))
        at += n
    return out


def add_alignment(tdir: Path, bundle: dict, tip_labels: list, gdir: Path, embed: bool = True,
                  multi: bool = False) -> tuple[str, bytes | None]:
    """Name the tree's alignment in the bundle and return it gzip-compressed (main() writes it beside the tree file as
    <id>.alignment.fasta.gz once the id is final), so the website's alignment view can show the bases behind the tree.
    With embed (the default) the compressed file also travels INSIDE the tree file (alignment.data_gz_base64), so a
    tree is one upload; the separate file is kept for trees uploaded the old way. It is alignment.fasta as built (MAFFT, before trimAl),
    so every base of every reference is there; the tree itself was inferred from alignment.trimmed.fasta. Compressed
    with a fixed timestamp, so the same alignment always gives the same file and fingerprint. Trees with no
    alignment.fasta get none. A multi-locus tree's alignment.fasta (scripts/multilocus_viewer_input.py) is the
    trimmed concatenation the tree was inferred from, loci end to end."""
    src = tdir / "alignment.fasta"
    if not src.exists():
        return "no alignment.fasta beside this tree: no alignment file written", None
    raw = src.read_bytes()
    names, cols = [], set()
    seq = []
    for line in raw.decode().splitlines() + [">"]:
        if line.startswith(">"):
            if names:
                cols.add(len("".join(seq)))
            if line != ">":
                names.append(line[1:].split()[0])
            seq = []
        else:
            seq.append(line.strip())
    missing = sorted(set(tip_labels) - set(names))
    if missing:
        return f"alignment.fasta lacks {len(missing)} tips (e.g. {', '.join(missing[:3])}): no alignment file written", None
    if len(cols) != 1:
        return "alignment.fasta rows differ in length: no alignment file written", None
    buf = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=buf, mtime=0, compresslevel=9) as gz:
        gz.write(raw)
    gzb = buf.getvalue()
    bundle["alignment"] = dict(
        file=f"{bundle['id']}.alignment.fasta.gz", sha256=hashlib.sha256(gzb).hexdigest(), fasta_sha256=hashlib.sha256(raw).hexdigest(),
        sequences=len(names), columns=cols.pop(),
        source="https://github.com/donnbialik/mycoview-placement/tree/main/" + source_path(gdir) + "/" + tdir.relative_to(gdir).as_posix() + "/alignment.fasta",
        about=(("The alignment the tree was built from: each locus aligned with MAFFT and trimmed with trimAl, then joined end "
                "to end in this order: " + "; ".join(f"{l} columns {a}-{b}" for l, a, b in locus_ranges(bundle)) +
                ". A specimen without a locus has gaps there.") if multi else
               "The alignment the tree was built from: MAFFT output before trimAl, so every base of every reference is "
               "shown. The tree was inferred from the trimAl-trimmed columns (alignment.trimmed.fasta)."))
    if embed:
        bundle["alignment"]["data_gz_base64"] = base64.b64encode(gzb).decode()
    bundle["credits"].append("Alignment view: Dikarya Alignment Viewer by Alan Rockefeller (MIT)")
    return (f"alignment: {len(gzb):,} bytes compressed, {len(names)} sequences, {bundle['alignment']['columns']} columns"
            + (", inside the tree file" if embed else "")), gzb


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genus", required=True, help="genus folder name, e.g. pluteus")
    ap.add_argument("--data", type=Path, default=ROOT / "reference-data", help="reference-data folder (default: this repo's)")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--current-names", action="store_true",
                    help="show each tip under its curated name (<genus>/name_corrections.tsv) instead of the name GenBank "
                         "files it under; the filed name and the reason go in the tip's note (used for Panaeolus, where "
                         "the reviewer checks the tree against Voto's names)")
    ap.add_argument("--revision", type=int, default=1,
                    help="bump when re-exporting the same tree build with new review notes (id gets -r<N>); "
                         "the website refuses a second upload under the same id")
    ap.add_argument("--title", help="title shown in the viewer (default: '<Genus> reference tree (N tips, built DATE)'); "
                                    "set it for trees that are not a genus's reference tree, such as a genus check")
    ap.add_argument("--tree-dir", default="tree",
                    help="folder under the genus holding tree.treefile, tips.tsv and build_info.json (default: tree, the "
                         "ITS reference tree). multilocus/viewer: the multi-locus tree, written by "
                         "scripts/multilocus_viewer_input.py, with gene and site concordance per branch")
    ap.add_argument("--series",
                    help="the tree's permanent name on the website (default: the genus folder, plus -multilocus for a "
                         "multi-locus tree); /explorer/tree/?id=<series> always opens its newest revision")
    ap.add_argument("--content-id", action="store_true",
                    help="name this revision <series>-<build date>-<content fingerprint> (what scripts/publish_trees.py "
                         "uses), instead of <genus>-<build date>[-r<N>]")
    ap.add_argument("--no-embed-alignment", action="store_true",
                    help="keep the alignment only in the separate .alignment.fasta.gz file, not inside the tree file")
    a = ap.parse_args()

    gdir = a.data / a.genus
    tdir = gdir / a.tree_dir
    multi = (tdir / "concordance.json").exists()     # a multi-locus tree (scripts/multilocus_viewer_input.py)
    genus = json.loads((gdir / "genus.json").read_text())["genus"]
    build = json.loads((tdir / "build_info.json").read_text())
    tree_text = (tdir / "tree.treefile").read_text().strip()
    tips = read_tsv(tdir / "tips.tsv")
    refset = {r["seq_id"]: r for r in read_tsv(gdir / "refset.tsv")}
    # Where each specimen was collected (country, region, year) from the raw source snapshots the refset was built from.
    origins = {}
    for f in sorted((gdir / "raw").glob("*sources_*.json.gz")):
        origins.update(origins_from_sources(json.loads(gzip.decompress(f.read_bytes()))))
    def origin(seq_id, records=""):
        return origin_of(seq_id, origins, refset.get(seq_id, {}).get("note", ""), records)
    copies_file = tdir / "identical_copies.tsv"
    copies = {}
    if copies_file.exists():
        for r in read_tsv(copies_file):
            copies.setdefault(r["copy_of_tip"], []).append([r["seq_id"], r["name"], r["provenance"],
                                                            origin(r["seq_id"]).get("country", "")])

    # The tree's tips.tsv keeps the provenance as it was when the tree was built; curation since then (identifier
    # registry, corrections) lives in refset.tsv. Review the current curation, and say how many tips it changed.
    refreshed = 0
    for t in tips:
        r = refset.get(t["seq_id"])
        if r and r["provenance"] and r["provenance"] != t["provenance"]:
            t["provenance"] = r["provenance"]
            refreshed += 1

    renamed = {}
    corr_file = gdir / "name_corrections.tsv"
    if a.current_names and corr_file.exists():
        corr = {r["seq_id"]: r for r in read_tsv(corr_file)}
        for t in tips:
            c = corr.get(t["seq_id"])
            if c and c["corrected_name"] != t["name"]:
                renamed[t["tip_label"]] = (f"Shown under its current name {c['corrected_name']}; GenBank files it as "
                                           f"{t['name']}. Source: {c['reason']} ({c['decided_by']}).")
                t["name"] = c["corrected_name"]
        for cs in copies.values():
            for cp in cs:
                c = corr.get(cp[0])
                if c:
                    cp[1] = c["corrected_name"]

    # GenBank often keeps "Unpublished" on records whose paper came out later. reference-data/published_titles.tsv
    # lists GenBank reference titles checked against the published paper; those records count as published.
    titles_file = a.data / "published_titles.tsv"
    if not titles_file.exists():
        titles_file = ROOT / "reference-data" / "published_titles.tsv"
    published_titles = {r["genbank_title"]: r for r in read_tsv(titles_file)} if titles_file.exists() else {}
    tip_notes, via_title = {}, 0
    for t in tips:
        if t["provenance"] != "unknown" or not t["seq_id"].startswith("genbank:"):
            continue
        m = re.search(r"ref: (.*)$", refset.get(t["seq_id"], {}).get("note", ""))
        hit = published_titles.get(m.group(1).strip()) if m else None
        if hit:
            t["provenance"] = "published"
            via_title += 1
            tip_notes[t["tip_label"]] = (f"Published: {hit['citation']} ({hit['doi_or_url']}). GenBank still lists this "
                                         f"record as unpublished; matched by its reference title ({hit['match']}).")

    # Sequence tables from published papers (reference-data/published_tables/): an expert used this record in a tree.
    tables_dir = a.data / "published_tables"
    if not tables_dir.exists():
        tables_dir = ROOT / "reference-data" / "published_tables"
    used_in = {}
    for f in sorted(tables_dir.glob("*.tsv")) if tables_dir.exists() else []:
        lines = f.read_text(encoding="utf-8").splitlines()
        cite = lines[0].lstrip("# ").strip()
        url = lines[1].lstrip("# ").strip()
        for r in csv.DictReader([l for l in lines if not l.startswith("#")], delimiter="\t"):
            used_in.setdefault(r["accession"], []).append((r["name_in_paper"], cite, url))
    paper_name = {}
    norm = lambda n: " ".join(n.replace("P. ", f"{genus} ", 1).split()).lower()
    for t in tips:
        if t["provenance"] != "unknown" or not t["seq_id"].startswith("genbank:"):
            continue
        uses = used_in.get(t["seq_id"].split(":")[1].split(".")[0], [])
        named = [u for u in uses if name_kind(u[0], genus) == "named"]
        if named and all(norm(u[0]) == norm(t["name"]) for u in named):
            t["provenance"] = "published"
            via_title += 1
            tip_notes[t["tip_label"]] = "Used under this name in " + "; ".join(f"{c} ({u})" for _, c, u in named) + "."
        elif named:
            paper_name[t["tip_label"]] = named[0]

    # Paper links for blue tips (type or published): the paper the GenBank record cites, with its DOI when
    # reference-data/paper_dois.tsv has one (Crossref title match), plus what kind of type it is.
    dois_file = a.data / "paper_dois.tsv"
    if not dois_file.exists():
        dois_file = ROOT / "reference-data" / "paper_dois.tsv"
    dois = {r["genbank_citation"]: r for r in read_tsv(dois_file)} if dois_file.exists() else {}
    papers = {}
    for t in tips:
        if t["provenance"] not in ("type", "published"):
            continue
        note = refset.get(t["seq_id"], {}).get("note", "")
        entry = {}
        m = re.search(r"GenBank cites: (.*?)(;|$)", note)
        if m:
            cite = m.group(1).strip()
            entry["cite"] = cite
            d = dois.get(cite)
            if d and d["doi"]:
                entry["url"] = "https://doi.org/" + d["doi"]
        elif re.search(r"ref: (.*)$", note) and "ref: Direct Submission" not in note:
            title = re.search(r"ref: (.*)$", note).group(1).strip()
            d = dois.get(title) or next((r for c, r in dois.items() if c.startswith(title + ",")), None)
            entry["cite"] = d["genbank_citation"] if d else title
            if d and d["doi"]:
                entry["url"] = "https://doi.org/" + d["doi"]
        if "url" not in entry and t["tip_label"] in tip_notes:
            hit = re.search(r"\((https://[^)\s]+)\)", tip_notes[t["tip_label"]])
            if hit:
                entry["url"] = hit.group(1)
        ty = re.search(r"TYPE MATERIAL: ([^;(]+)", note)
        if ty:
            entry["type"] = ty.group(1).strip()
        if entry:
            papers[t["tip_label"]] = entry

    sections_file = gdir / "sections.tsv"
    sections = []
    if sections_file.exists():
        for r in read_tsv(sections_file):
            sections.append(dict(name=r["section"], indicators=[n.strip() for n in r["indicator_species"].split(",")],
                                 source=r["source"], url=r["url"]))

    info = {t["tip_label"]: t for t in tips}
    root = parse_newick(tree_text)
    nodes = {t.name: t for t in tips_below(root)}
    missing = set(info) ^ set(nodes)
    if missing:
        raise SystemExit(f"tips.tsv and the tree disagree on {len(missing)} tips, e.g. {sorted(missing)[:3]}")
    depth = depth_map(root)

    documented_count = Counter(t["name"] for t in tips if t["provenance"] in DOCUMENTED)
    # Open curator questions (<genus>/curator_questions.tsv, e.g. the benchmark's wrong calls checked against papers):
    # the record goes up for review with the question's evidence and recommendation, whatever its provenance.
    questions_file = gdir / "curator_questions.tsv"
    questions = {}
    if questions_file.exists():
        tip_of = {t["seq_id"]: t["tip_label"] for t in tips}
        for tip, cs in copies.items():
            for c in cs:
                tip_of.setdefault(c[0], tip)
        for r in read_tsv(questions_file):
            if r["status"].startswith("open") and r["seq_id"] in tip_of:
                questions.setdefault(tip_of[r["seq_id"]], []).append(r)
    for k, v in renamed.items():
        tip_notes[k] = v + (" " + tip_notes[k] if k in tip_notes else "")
    review = {}
    for t in tips:
        if not (t["seq_id"].startswith("genbank:") and t["role"] == "ingroup"):
            continue
        documented = t["provenance"] in DOCUMENTED
        if not documented and t["provenance"] != "unknown":
            continue
        row = refset.get(t["seq_id"], {"seq_id": t["seq_id"], "source_url": t["source_url"], "note": ""})
        ctx = context(nodes[t["tip_label"]], info, depth, max_clade=max(60, len(tips) // 20))
        kind = name_kind(t["name"], genus)
        verdict, concern, suggestion = assess(t["name"], kind, ctx, genus)
        # A documented record (type, publication, expert) is trusted unless the tree catches a likely error:
        # it sits with another genus, or no documented sequence of its name is anywhere near it.
        # A type or the only documented sequence of its name cannot disagree with "its own" name elsewhere.
        question = questions.get(t["tip_label"])
        if documented and not question and not (verdict == "other_genus" or (kind == "named" and verdict == "conflicts"
                                                           and t["provenance"] != "type"
                                                           and documented_count[t["name"]] > 1)):
            continue
        why = (f"Documented record ({t['provenance'].replace('_', ' ')}), but the tree disagrees with its name, so it may be a "
               f"mix-up or a name that has since changed." if documented else
               f"GenBank record whose name rests on nothing independent: {why_unknown(row.get('note', ''))}.")
        if t["tip_label"] in paper_name:
            pn, pc, pu = paper_name[t["tip_label"]]
            why += f" Note: {pc} used this sequence as {pn} ({pu})."
            suggestion = f"The paper calls it {pn}. If you agree, say \"the name is wrong: it is {pn}\"."
        if question:
            q = question[0]
            acc = q["seq_id"].split(":", 1)[1]
            said = (f"the benchmark said \"{q['benchmark_said']}\"" if q.get("benchmark_said")
                    else f"the tree: {q['tree_said']}" if q.get("tree_said") else "")
            why = (f"Curator question ({q['kind']}): {acc} is filed as {q['name_as_filed']}" + (f"; {said}" if said else "")
                   + f". Evidence: {q['evidence']}. Likely: {q['likely_explanation']}."
                   + (f" Source: {q['source']}." if q["source"] else ""))
            suggestion = q["recommendation"]
        review[t["tip_label"]] = dict(
            seq_id=t["seq_id"], name=t["name"], specimen=t["specimen"], assessment=verdict, documented=documented,
            curator_question=bool(question),
            why_flagged=why,
            concern=concern, suggestion=suggestion, context=ctx, links=links_for(row, t),
            copies=copies.get(t["tip_label"], []), tree_agrees=not question and tree_agrees(verdict, t["name"], ctx))

    def seq_stats(t):
        if t.get("bp"):                                   # multi-locus tips.tsv: counted over all the specimen's loci
            return int(t["bp"]), int(t["ambiguous"] or 0)
        seq = refset.get(t["seq_id"], {}).get("sequence", "").upper().replace("-", "")
        return len(seq), sum(c not in "ACGT" for c in seq)
    tip_rows = [[t["tip_label"], t["name"], t["provenance"], t["role"], t["specimen"], t["seq_id"].split(":")[0],
                 len(copies.get(t["tip_label"], [])), *seq_stats(t),
                 *(origin(t["seq_id"], t.get("records", "")).get(k, "") for k in ("country", "region", "year"))] for t in tips]
    extra = {}
    if multi:
        conc = json.loads((tdir / "concordance.json").read_text())
        extra = dict(
            loci=build.get("loci", []), alignment_lengths=build.get("alignment_lengths", {}),
            concordance=dict(about=conc["about"], key="the tips on the branch's smaller side, sorted, joined by '|'",
                             branches=conc["branches"],
                             url="https://iqtree.github.io/doc/Concordance-Factor"),
            tip_loci={t["tip_label"]: t["loci"] for t in tips if t.get("loci")},
            # which record the tree used for each locus of a specimen, so a reviewer can check the pairing
            tip_records={t["tip_label"]: [record_link(*r.split(":", 1)) for r in t["records"].split("; ") if ":" in r]
                         for t in tips if t.get("records")},
            specimen_rule=("Records are one specimen when their voucher, strain, culture or isolate numbers match "
                           "(letters and digits compared; at least 4 characters with letters and digits; voucher and "
                           "culture-collection numbers win when both records have one), or when a published table lists "
                           "them on the same row. Records of different names are never joined unless one is only "
                           "'<genus> sp.'. One sequence per locus: fewest ambiguous bases, then longest."))
    tree_sha = hashlib.sha256((tdir / "tree.treefile").read_bytes()).hexdigest()
    built = build["built"][:10]
    bundle = dict(
        contract=CONTRACT,
        id=f"{a.genus}-{'multilocus-' if multi else ''}{built}" + (f"-r{a.revision}" if a.revision > 1 else ""),
        series=a.series or (a.genus + ("-multilocus" if multi else "")),
        genus=genus,
        title=a.title or (f"{genus} six-locus tree ({', '.join(build.get('loci', []))}; {build['tips']:,} specimens, "
                          f"built {built})" if multi else f"{genus} reference tree ({build['tips']:,} tips, built {built})"),
        built=build["built"], tree_sha256=tree_sha, model=build.get("best_model_bic", ""),
        outgroups=build.get("outgroups", []), programs=build.get("programs", {}),
        exported=datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        exporter=f"mycoview-placement {__version__} scripts/export_tree_review.py",
        source="https://github.com/donnbialik/mycoview-placement/tree/main/" + source_path(gdir),
        status="computationally generated",
        counts=dict(tips=len(tips), needs_review=len(review), documented_but_disagrees=sum(r["documented"] for r in review.values()),
                    curator_questions=sum(1 for r in review.values() if r["curator_question"]),
                    provenance_refreshed_from_refset=refreshed, published_via_papers=via_title, tree_agrees=sum(r["tree_agrees"] for r in review.values()),
                    by_assessment=dict(Counter(r["assessment"] for r in review.values()).most_common())),
        provenance={p.value: EXPLANATION[p] for p in Provenance},
        rule="Needs review: GenBank records in the tree whose name rests on nothing independent (provenance unknown), and "
             "documented records (type, publication, expert) that the tree disagrees with (no documented sequence of their "
             "name near them, or sitting with another genus). Only names backed by independent evidence count as support.",
        rule_tree_agrees=TREE_AGREES_RULE,
        tip_fields=TIP_FIELDS, tips=tip_rows, review=review, tip_notes=tip_notes, papers=papers,
        sections=sections, clock=CLOCK, support=SUPPORT_MULTI if multi else SUPPORT, newick=tree_text,
        **extra,
        methods=tree_methods(tdir, build, multi, "https://github.com/donnbialik/mycoview-placement/tree/main/" + source_path(gdir)),
        credits=[
            ("Tree: six loci (ITS, LSU, SSU, tef1, rpb1, rpb2) concatenated and partitioned; ITSx 1.1.3, MAFFT, trimAl, "
             "IQ-TREE 3 with partition models (Chernomor et al. 2016), gCF (Minh et al. 2020) and sCF (Mo et al. 2022); "
             "MycoView placement pipeline (scripts/build_multilocus.py)") if multi else
            "Tree: ITSx 1.1.3, MAFFT, trimAl, IQ-TREE (versions in 'programs'); MycoView placement pipeline",
            "Paper DOIs: Crossref REST API (title match, reference-data/paper_dois.tsv)",
            *([] if multi else ["Ages: ITS rates from Ryberg & Matheny 2012 (doi:10.1098/rspb.2011.2428)"]),
            "Viewer drawing: Dikarya tree viewer by Alan Rockefeller (MIT), built on phylotree.js (MIT) and D3 (ISC)",
        ],
    )
    if multi:
        bundle.pop("clock")       # the ITS clock does not apply to a concatenated six-locus tree
    aln_note, gzb = add_alignment(tdir, bundle, [t["tip_label"] for t in tips], gdir, embed=not a.no_embed_alignment, multi=multi)
    # What the tree says, without the export time or version: equal fingerprints mean nothing changed.
    bundle["content_sha256"] = content_sha256(bundle)
    if a.content_id:
        bundle["id"] = revision_id(bundle["series"], built, bundle["content_sha256"])
        if gzb is not None:
            bundle["alignment"]["file"] = f"{bundle['id']}.alignment.fasta.gz"
    if gzb is not None:
        (a.out.parent / bundle["alignment"]["file"]).write_bytes(gzb)
    a.out.write_text(json.dumps(bundle, ensure_ascii=False, separators=(",", ":")))
    if aln_note:
        print(aln_note)
    print(f"wrote {a.out} ({a.out.stat().st_size:,} bytes): {len(tips)} tips, {len(review)} need review "
          f"({sum(r['tree_agrees'] for r in review.values())} tree agrees) "
          f"{dict(Counter(r['assessment'] for r in review.values()))}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
