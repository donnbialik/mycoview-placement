#!/usr/bin/env python3
"""Place test sequences on a genus's reference tree and run species delimitation.

What it does (explained for learners in reference-data/clitocybula/placement/README.md):

Two test sets, chosen because the spec does not yet name the query sequences:

  Set A, "new sequences": every refset row that could not go into the reference tree
  (too short, partial, or too many uncertain bases), plus the one row a curator kept
  out (iNat 101267044, a suspected non-Clitocybula). These are the kind of sequence a
  user will bring: they are not in the tree, so we can place them directly.

  Set B, "hide one and put it back" (leave one out, as the spec's benchmark does): one
  sequence of every type, every provisional name, and the better-documented described
  species. Each is removed from the tree and placed back. If the tool works, it should
  land with its own kind.

For each query:
  1. Align it to the reference alignment (MAFFT --addfragments --keeplength), then keep
     only the columns trimAl kept for the tree (same column map, re-derived here).
  2. Place it with EPA-ng on the reference tree (model parameters re-estimated on the
     reference tree with RAxML-NG --evaluate, because EPA-ng reads RAxML-NG model files).
  3. Summarise with gappa (EDPL) and our own reading of the placements: the smallest
     well-supported clade that holds 95% of the placement weight.
  4. Adjusted identity to every reference sequence (our identity module, rules 0.3.0).
  5. Graft the best placement onto the tree (gappa examine graft) and run mPTP on it,
     as in EPA-PTP (Zhang et al. 2013), to see which species group the query joins.
  6. ASAP on the aligned sequences (reference + query), if an `asap` binary is given.

Other modes: --benchmark (leave one out over the whole truth set, see score_benchmark.py)
and --query FILE --out DIR (place submitted sequences; find_genus.py calls this after it
has picked the genus).

Needs mafft, trimal, raxml-ng, epa-ng, gappa and mptp on PATH (or --bin); asap optional.

    python scripts/place_queries.py --genus clitocybula --threads 4
    python scripts/place_queries.py --genus clitocybula --query my.fasta --out results/ --asap /path/asap
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import statistics
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from mycoview_placement.identity import IdentityParams, align_and_score, same_sequence  # noqa: E402
from mycoview_placement import RULES_VERSION, __version__  # noqa: E402
from mycoview_placement.provenance import Provenance, apply_shared_tips, counts_as_support  # noqa: E402
from mycoview_placement.genus import load_genus, iqtree_to_raxml  # noqa: E402
from mycoview_placement.hidden_types import corrected_names  # noqa: E402

# genus settings (reference-data/<genus>/genus.json); main() switches them with --genus
G = DATA = TREE = OUTGROUP = None


def set_genus(slug):
    global G, DATA, TREE, OUTGROUP
    G = load_genus(slug)
    DATA, TREE = G.dir, G.dir / "tree"
    OUTGROUP = G.outgroup_labels[0]
    return G


try:
    set_genus("clitocybula")
except FileNotFoundError:      # an on-the-fly reference set (MYCOVIEW_DATA_ROOT) has no clitocybula; --genus sets it
    pass
SEED = "20261206"
SUPPORT_SH, SUPPORT_UF = 80.0, 95.0      # spec: supported at SH-aLRT >= 80 and UFBoot >= 95
CUM_LWR = 0.95                           # placements kept until 95% of the weight is covered


# ----------------------------------------------------------------------------- io

def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, rows, fields):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def read_fasta(path):
    seqs, key = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            key = line[1:].split()[0]
            seqs[key] = []
        elif key:
            seqs[key].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def write_fasta(path, seqs):
    with open(path, "w") as fh:
        for k, v in seqs.items():
            fh.write(f">{k}\n{v}\n")


def label(seq_id):
    s = seq_id.split(":", 1)[1] if seq_id.startswith(("genbank:", "unite:")) else seq_id
    return re.sub(r"[^A-Za-z0-9._-]", "_", s)


class StepFailed(RuntimeError):
    """A program stopped; the message names it and quotes the last lines of its output."""


def run(cmd, log, cwd=None, stdout=None):
    log.write("$ " + " ".join(map(str, cmd)) + "\n")
    log.flush()
    p = subprocess.run(list(map(str, cmd)), cwd=cwd, stdout=stdout if stdout is not None else log, stderr=log)
    if p.returncode:
        log.flush()
        tail = []
        try:
            with open(log.name, errors="replace") as fh:
                tail = [l.strip() for l in fh.read().splitlines() if l.strip() and not l.startswith("$ ")][-3:]
        except (OSError, AttributeError):
            pass
        raise StepFailed(f"{Path(str(cmd[0])).name} stopped (exit {p.returncode})"
                         + (": " + " / ".join(tail)[-400:] if tail else ""))


def run_raxml_evaluate(cmd, log, threads):
    """raxml-ng --evaluate. RAxML-NG stops with "CPU core oversubscription detected" when other work keeps the
    computer's cores busy (Mac, 14 Dec 2026: load 54 on 12 cores). The model it fits does not depend on the
    number of threads, so it is run once more on one thread, which that check does not apply to."""
    try:
        run(cmd + ["--threads", threads], log)
    except StepFailed as e:
        if int(threads) <= 1:
            raise
        log.write(f"raxml-ng stopped on {threads} threads ({e}); running it again on 1 thread\n")
        run(cmd + ["--threads", 1], log)


def first_line(cmd):
    try:
        p = subprocess.run(cmd, capture_output=True, text=True)
        lines = [l.strip() for l in (p.stdout + p.stderr).splitlines() if l.strip()]
        for l in lines:
            if re.search(r"\d+\.\d+", l):
                return l
        return lines[0] if lines else "?"
    except FileNotFoundError:
        return "not found"


# ----------------------------------------------------------------------------- newick

class Node:
    __slots__ = ("name", "length", "label", "edge", "children", "parent")

    def __init__(self):
        self.name, self.length, self.label, self.edge = "", 0.0, "", None
        self.children, self.parent = [], None

    def tips(self):
        if not self.children:
            return [self.name]
        out = []
        for c in self.children:
            out.extend(c.tips())
        return out

    def walk(self):
        yield self
        for c in self.children:
            yield from c.walk()


def parse_newick(text):
    """Newick with optional jplace edge numbers ({n}) after branch lengths."""
    text = text.strip().rstrip(";")
    pos = 0

    def parse():
        nonlocal pos
        n = Node()
        if text[pos] == "(":
            pos += 1
            while True:
                c = parse()
                c.parent = n
                n.children.append(c)
                if text[pos] == ",":
                    pos += 1
                    continue
                if text[pos] == ")":
                    pos += 1
                    break
        m = re.match(r"([^:,(){};\[\]]*)(?::([0-9.eE+-]+))?(?:\{(\d+)\})?", text[pos:])
        tok, ln, ed = m.group(1), m.group(2), m.group(3)
        pos += m.end()
        if n.children:
            n.label = tok
        else:
            n.name = tok
        n.length = float(ln) if ln else 0.0
        n.edge = int(ed) if ed else None
        return n

    return parse()


def to_newick(n):
    if n.children:
        s = "(" + ",".join(to_newick(c) for c in n.children) + ")" + (n.label or "")
    else:
        s = n.name
    return s + (f":{n.length:.10g}" if n.parent is not None else "")


def prune_tip(root, tip):
    """Remove a tip; join the two branches its parent leaves behind."""
    leaf = next(n for n in root.walk() if not n.children and n.name == tip)
    par = leaf.parent
    par.children.remove(leaf)
    if len(par.children) == 1:
        only = par.children[0]
        gp = par.parent
        if gp is None:
            only.parent = None
            return only
        only.length += par.length
        only.parent = gp
        gp.children[gp.children.index(par)] = only
    return root


# ----------------------------------------------------------------------------- reference tree facts

class RefTree:
    """Rooted reference tree with SH-aLRT/UFBoot labels; clades looked up by tip set."""

    def __init__(self, newick_text, exclude=()):
        root = parse_newick(newick_text)
        for t in exclude:
            root = prune_tip(root, t)
        self.root = root
        self.all = frozenset(root.tips())
        self.clades = {}           # frozenset(tips) -> (sh, uf)
        for n in root.walk():
            if n.children and n is not root:
                sh = uf = None
                if "/" in n.label:
                    a, b = n.label.split("/")[:2]
                    sh, uf = float(a), float(b)
                self.clades[frozenset(n.tips())] = (sh, uf)

    def supported(self, clade):
        sh, uf = self.clades.get(clade, (None, None))
        return sh is not None and sh >= SUPPORT_SH and uf >= SUPPORT_UF


def edge_clades(jplace_tree_text, outgroup):
    """jplace edge number -> tips on the side of that edge away from the outgroup."""
    root = parse_newick(re.sub(r"\[[^\]]*\]", "", jplace_tree_text))
    all_tips = frozenset(root.tips())
    out = {}
    for n in root.walk():
        if n.edge is None:
            continue
        below = frozenset(n.tips())
        out[n.edge] = below if outgroup not in below else all_tips - below
    return out


def tree_positions(jp, by_name, queries, tree_tips, tree_sha, aln_sha, aligned_full):
    """query -> where its best placement is on the reference tree, in a form any drawing of the tree can find:
    the branch is named by the tips on its smaller side (side_tips), and side_distance is measured from that end.
    The website's tree viewer grafts the sequence there (explorer/contract/treeposition.js in mycoview-website).
    tree_tips: every tip of tree.treefile; those missing from the placement tree (a reference left out with --hide)
    are listed as absent_tips so the viewer can ignore them when it matches the branch."""
    root = parse_newick(re.sub(r"\[[^\]]*\]", "", jp["tree"]))
    all_tips = frozenset(root.tips())
    edges = {n.edge: n for n in root.walk() if n.edge is not None}
    f = {name: i for i, name in enumerate(jp["fields"])}
    out = {}
    for q in queries:
        pq = by_name.get(q)
        if not pq:
            continue
        best = sorted(pq["p"], key=lambda x: (-x[f["like_weight_ratio"]], x[f["edge_num"]]))[0]
        n = edges[best[f["edge_num"]]]
        below = frozenset(n.tips())
        other = all_tips - below
        ln, distal = n.length, best[f["distal_length"]]
        side, dist = (below, distal) if len(below) <= len(other) else (other, ln - distal)
        out[q] = dict(side_tips=sorted(side), edge_length=round(ln, 8), side_distance=round(min(max(dist, 0.0), ln), 8),
                      pendant_length=round(best[f["pendant_length"]], 8), lwr=round(min(best[f["like_weight_ratio"]], 1.0), 6),
                      absent_tips=sorted(set(tree_tips) - all_tips), tree_sha256=tree_sha,
                      alignment_sha256=aln_sha, aligned_sequence=aligned_full.get(q, ""))
    return out


SPOT_TOL = 0.001   # substitutions per site: a placement this close to a node is at that node
ZERO_BRANCH = 1e-5  # a branch this short is length zero (IQ-TREE writes its minimum, 1e-6, not 0)


def tip_spots(jplace_tree_text):
    """tip -> [(edge, end, length)]: the edges meeting at the point where the tip sits.

    A tip on a branch of length zero sits on the node above it, and that node can be joined to others by
    zero-length branches (copies of one sequence). EPA-ng then splits a query's weight over every edge meeting
    at that point (iNat 417378280 next to the one PNW10 tip: about a third each on three edges), though all of
    it points at that tip. end says which end of the edge touches the point: "child" (the placement must be
    within SPOT_TOL of the edge's lower end; jplace distal_length is measured from that end) or "parent"."""
    root = parse_newick(re.sub(r"\[[^\]]*\]", "", jplace_tree_text))
    nodes = list(root.walk())
    # clusters of nodes joined by zero-length edges
    rep_of = {id(n): n for n in nodes}

    def find(n):
        while rep_of[id(n)] is not n:
            n = rep_of[id(n)]
        return n
    for n in nodes:
        if n.parent is not None and n.length <= ZERO_BRANCH:
            a, b = find(n), find(n.parent)
            if a is not b:
                rep_of[id(a)] = b
    edges_at = {}
    for n in nodes:
        if n.edge is None:
            continue
        edges_at.setdefault(id(find(n)), []).append((n.edge, "child", n.length))
        if n.parent is not None:
            edges_at.setdefault(id(find(n.parent)), []).append((n.edge, "parent", n.length))
    return {n.name: edges_at.get(id(find(n)), []) for n in nodes if not n.children}


# ----------------------------------------------------------------------------- query sets

PROV_RANK = {"type": 0, "published": 1, "expert_vouchered": 2, "specialist_unvouchered": 2.5, "expert_unvouchered": 3,
             "sequence_derived": 4, "unknown": 5}


def choose_queries(tips, log_rows, refset):
    by_id = {r["seq_id"]: r for r in refset}
    set_a = []
    for r in log_rows:
        if r["status"] in ("dropped", "excluded"):
            set_a.append(dict(query=f"Q_{r['tip_label']}", seq_id=r["seq_id"], set="A",
                              name=r["name"], name_as_filed=r.get("name_as_filed", r["name"]), provenance=r["provenance"],
                              specimen=r["specimen"], why_chosen=f"not in the tree: {r['reason']}",
                              sequence=by_id[r["seq_id"]]["sequence"]))
    set_b, seen = [], set()

    def add(t, why):
        if t["tip_label"] in seen:
            return
        seen.add(t["tip_label"])
        set_b.append(dict(query=f"L_{t['tip_label']}", seq_id=t["seq_id"], set="B",
                          name=t["name"], name_as_filed=t.get("name_as_filed", t["name"]), provenance=t["provenance"], specimen=t["specimen"],
                          why_chosen=why, tip_label=t["tip_label"]))

    for t in tips:
        if t["provenance"] == "type" and t["role"] == "ingroup":
            add(t, "type sequence: hide it and see if it lands with its species")
    prov_names = sorted({t["name"] for t in tips if "'" in t["name"]})
    for nm in prov_names:
        t = min((x for x in tips if x["name"] == nm), key=lambda x: PROV_RANK[x["provenance"]])
        add(t, "provisional name: hide one and see if it lands with the rest")
    for nm in G.pilot_extra_species:
        cands = [x for x in tips if x["name"] == nm and x["provenance"] != "type"
                 and counts_as_support(Provenance(x["provenance"]))]
        if cands:
            t = min(cands, key=lambda x: PROV_RANK[x["provenance"]])
            add(t, "described species with documented name: hide one and put it back")
    for nm in G.pilot_neighbours:
        cands = [x for x in tips if x["name"] == nm]
        if cands:
            t = min(cands, key=lambda x: PROV_RANK[x["provenance"]])
            add(t, f"neighbour (not {G.name}): should land outside {G.name}")
    return set_a, set_b


def choose_truth_set(tips):
    """Benchmark truth set (spec, Benchmark step 1): every reference of the genus whose name rests on
    independent evidence (type, vouchered or unvouchered expert, published study) and is a described
    species, plus every neighbour, to test that samples from other genera are recognised."""
    out = []
    for t in tips:
        if t["role"] == "ingroup":
            if not (firm_name(t["name"]) and counts_as_support(Provenance(t["provenance"]))):
                continue
            why = "truth set: documented described species"
        elif t["role"] == G.neighbour_role:
            why = f"truth set: neighbour (not {G.name})"
        else:
            continue
        out.append(dict(query=f"L_{t['tip_label']}", seq_id=t["seq_id"], set="B", name=t["name"],
                        name_as_filed=t.get("name_as_filed", t["name"]), provenance=t["provenance"],
                        specimen=t["specimen"], why_chosen=why, tip_label=t["tip_label"]))
    return out


# ----------------------------------------------------------------------------- summaries

def describe(tipset, tipinfo, limit=4):
    """Plain summary of who is in a group: names with counts, and how many can count as support."""
    names = Counter(tipinfo[t]["name"] for t in tipset if t in tipinfo)
    support = Counter(tipinfo[t]["name"] for t in tipset
                      if t in tipinfo and counts_as_support(Provenance(tipinfo[t]["provenance"])))
    parts = []
    # ties in count are listed alphabetically, so the same group is always described the same way
    for nm, k in sorted(names.items(), key=lambda kv: (-kv[1], kv[0]))[:limit]:
        s = support.get(nm, 0)
        parts.append(f"{nm} ×{k}" + (f" ({s} documented)" if s else " (0 documented)"))
    more = len(names) - limit
    if more > 0:
        parts.append(f"+{more} more names")
    return "; ".join(parts)


FAR_PENDANT = 0.2   # placeholder until a benchmark calibration exists (see load_calibration)
RANGE = "calibrated range"   # wording; "general species threshold" when calibration.json has source "general"
CAL = {}            # {"cut": identity range lower bound, "far": pendant cut-off}, from the benchmark


def load_calibration(path):
    """Read benchmark/calibration.json: the "fits nowhere" cut-off and the identity range."""
    global FAR_PENDANT
    if not path or not Path(path).exists():
        return {}
    c = json.load(open(path))
    FAR_PENDANT = c["pendant"]["cutoff"]
    CAL.update(cut=c["identity"]["range_lower_bound"], far=FAR_PENDANT, file=str(Path(path).name))
    if c.get("source") == "general":         # on-the-fly sets: a general threshold, not a benchmark
        global RANGE, GAP_CHECK
        RANGE = "general species threshold"
        GAP_CHECK = True                      # rules 0.15.0: a clear gap can still name the species
    return CAL


def genus_check(union, ref, tipinfo, among):
    """Does the tree put the query inside its genus? (rules 0.11.0)

    Walks up from the query's likely spots through the well-supported groups (SH-aLRT >= 80, UFBoot >= 95) until
    one holds a documented record (type, publication, expert) of the genus, or a record of another genus:
      confirmed      the first such group holds documented records of the genus and nothing of another genus;
      not_confirmed  it also holds other genera, or no well-supported group holds documented records of the genus;
      not_genus      the query lands among the other genera;
      not_tested     the tree holds no other genus beside the root, so it cannot tell.
    Returns (status, text)."""
    genus = G.name.split(" (")[0].split()[0]
    others = {t for t, i in tipinfo.items() if i["role"] == G.neighbour_role and t in ref.all}
    if not others:
        return "not_tested", (f"Not tested: the tree holds no genus beside {genus} except the root, so it cannot show "
                              f"whether the sequence is {genus} or a neighbouring genus.")
    if among.startswith("neighbours"):
        return "not_genus", f"Not {genus}: it lands among the other genera on the tree."

    def named(t):
        i = tipinfo[t]
        acc = i["seq_id"].split(":", 1)[-1]
        kind = "type sequence" if i["provenance"] == "type" else i["provenance"].replace("_", " ") + " record"
        return f"{i['name']} ({kind}, {acc})"
    for clade, (sh, uf) in sorted(ref.clades.items(), key=lambda kv: len(kv[0])):
        if not (union <= clade and union != clade and ref.supported(clade)):
            continue
        other = clade & others
        docs = [t for t in clade if t in tipinfo and tipinfo[t]["role"] == "ingroup"
                and counts_as_support(Provenance(tipinfo[t]["provenance"]))]
        if other:
            gs = sorted({tipinfo[t]["name"].split()[0] for t in other})
            return "not_confirmed", (f"Not confirmed: the smallest well-supported group around it ({len(clade)} records, "
                                     f"support {sh:g}/{uf:g}) also holds {', '.join(gs)}"
                                     + (f" as well as documented {genus}" if docs else "") + ".")
        if docs:
            docs.sort(key=lambda t: (PROV_RANK.get(tipinfo[t]["provenance"], 9), tipinfo[t]["name"], t))
            n_types = sum(1 for t in docs if tipinfo[t]["provenance"] == "type")
            return "confirmed", (f"Confirmed {genus}: it sits in a well-supported group (support {sh:g}/{uf:g}, "
                                 f"{len(clade)} records) with {len(docs)} documented {genus} record"
                                 f"{'s' if len(docs) != 1 else ''}"
                                 + (f" ({n_types} of them {'a type sequence' if n_types == 1 else 'type sequences'})"
                                    if n_types else "")
                                 + f", e.g. {'; '.join(named(t) for t in docs[:3])}, and no record of the "
                                 f"{len(others)} other-genus references on the tree "
                                 f"({', '.join(sorted({tipinfo[t]['name'].split()[0] for t in others} - {genus})[:6])}"
                                 + (f"; with them, records filed as {genus} that sit among another genus's types"
                                    if any(tipinfo[t]['name'].split()[0] == genus for t in others) else "") + ").")
    return "not_confirmed", (f"Not confirmed: no well-supported group holds it together with documented {genus} "
                             "records.")


def placement_summary(pq, ec, ref, tipinfo, spots=None):
    pl = sorted(pq["p"], key=lambda x: (-x[2], x[0]))     # edge, logL, lwr, distal, pendant; ties by edge
    best = pl[0]
    keep, cum = [], 0.0
    for p in pl:
        keep.append(p)
        cum += p[2]
        if cum >= CUM_LWR:
            break
    best_clade = ec[best[0]]
    # smallest supported clade that strictly contains every kept placement edge
    union = frozenset().union(*(ec[p[0]] for p in keep))
    home = None
    for clade, _ in sorted(ref.clades.items(), key=lambda kv: len(kv[0])):
        if union <= clade and union != clade and ref.supported(clade):
            home = clade
            break
    if len(best_clade) == 1:
        t = next(iter(best_clade))
        where = f"next to {tipinfo.get(t, {}).get('name', '?')} ({t})"
    else:
        where = f"on the branch below a group of {len(best_clade)}: " + describe(best_clade, tipinfo)
    roles = {tipinfo[t]["role"] for t in union if t in tipinfo}
    if roles <= {"ingroup"}:
        among = G.name
    elif roles <= {G.neighbour_role, "outgroup"}:
        among = f"neighbours (not {G.name}): " + describe(union, tipinfo, limit=3)
    else:
        among = f"between {G.name} and its neighbours"
    # Records with identical ITS sit on zero-length branches, so EPA-ng splits the weight among their spots
    # (iNat 417378280: 14% on the best spot, spread over four identical PNW10 tips). The weight on all spots
    # next to references identical to the nearest one is the share that points at that sequence.
    near_tip = min(best_clade, key=lambda t: (t not in ITS_SEQS, t))
    # Also counted: the edges meeting at the point where those tips sit (tip_spots): next to a single tip on a
    # zero-length branch the weight is split over three edges (417378280 next to the one PNW10 tip: 34%).
    same = {t for t, s in ITS_SEQS.items() if near_tip in ITS_SEQS and same_sequence(s, ITS_SEQS[near_tip])} or {near_tip}
    at = {}
    for tip in same:
        for e, end, ln in (spots or {}).get(tip, []):
            at.setdefault(e, set()).add((end, ln))

    def next_to(p):
        if ec[p[0]] <= same:
            return True
        return any(ln <= ZERO_BRANCH or (p[3] <= SPOT_TOL if end == "child" else ln - p[3] <= SPOT_TOL)
                   for end, ln in at.get(p[0], ()))
    same_w = sum(p[2] for p in pl if next_to(p))
    if len(same) < 2 and same_w <= best[2] + 0.005:
        same_w = None            # nothing to add to the best spot's own share
    return dict(
        identical_refs=len(same) if same_w is not None else "",
        identical_refs_weight=round(min(same_w, 1.0), 4) if same_w is not None else "",
        best_edge=best[0], best_lwr=round(best[2], 4), pendant_length=round(best[4], 5),
        far_from_references="yes" if best[4] > FAR_PENDANT else "no",
        placements_for_95pct=len(keep), weight_in_spots=round(min(cum, 1.0), 4), landing=where, lands_among=among,
        home_clade_size=len(home) if home else "",
        home_clade=describe(home, tipinfo) if home else "no supported group holds all likely spots",
        home_clade_support=("/".join(f"{v:g}" for v in ref.clades[home]) if home else ""),
        _in_ingroup=(among == G.name and best[4] <= FAR_PENDANT),
        **dict(zip(("genus_check", "genus_check_text"), genus_check(union, ref, tipinfo, among))),
    )


def firm_name(name):
    """A described species name: genus + epithet, not sp./cf./aff., no quotes."""
    w = name.split()
    return len(w) == 2 and "'" not in name and w[1] not in ("sp.", "cf.", "aff.")


CODED_SP = re.compile(r"\bsp\. ([A-Z]{2,4}\d{2})\b")   # a coded provisional name written without quotes (sp. QUE01)


def _names(mates, tipinfo):
    documented = sorted({tipinfo[t]["name"] for t in mates if firm_name(tipinfo[t]["name"])
                         and counts_as_support(Provenance(tipinfo[t]["provenance"]))})
    provisional = sorted({CODED_SP.sub(r"sp. '\1'", tipinfo[t]["name"])
                          for t in mates if "'" in tipinfo[t]["name"] or CODED_SP.search(tipinfo[t]["name"])})
    return documented, provisional


def _undocumented(mates, tipinfo):
    """Described names in the group whose references have no independent evidence yet."""
    names = {tipinfo[t]["name"] for t in mates if firm_name(tipinfo[t]["name"])}
    return sorted(names - set(_names(mates, tipinfo)[0]))


def _say(method, mates, tipinfo):
    if mates is None:
        return f"{method} not run"
    if not mates:
        return f"{method} keeps it on its own"
    d, p = _names(mates, tipinfo)
    bits = []
    if d:
        bits.append("documented " + ", ".join(d))
    if p:
        bits.append("provisional " + ", ".join(p))
    u = _undocumented(mates, tipinfo)
    if u:
        bits.append("named but not documented " + ", ".join(u))
    return f"{method} groups it with {len(mates)} references" + (" (" + "; ".join(bits) + ")" if bits else
                                                                 " (no documented or provisional name)")


def name_identity(hits, tipinfo):
    """Best adjusted identity per species name: to documented references, and to any reference."""
    doc, anyp, diffs, tips, dbt, every = {}, {}, {}, {}, {}, {}
    for ident, _cov, tip, r in hits:
        t = tipinfo[tip]
        nm = t["name"]
        if t.get("role", "ingroup") == "ingroup" and not t.get("name_doubtful"):
            every.setdefault(nm, []).append((ident, tip))    # every reference of the name, for the gap check
        if t.get("name_doubtful"):
            # doubtful_names.tsv: the documented records contradict this record's name, so it is not a rival
            # (and never support); the verdict lists it (doubtful_note)
            if ident > dbt.get(tip, (None, -1.0))[1]:
                dbt[tip] = (nm, ident)
            continue
        if ident > anyp.get(nm, -1.0):
            tips[nm] = tip                               # the record behind the best identity
            if r is not None:
                diffs[nm] = (r.edits, r.scored_positions)    # adjusted differences behind the best identity
        anyp[nm] = max(anyp.get(nm, 0.0), ident)
        if counts_as_support(Provenance(t["provenance"])):
            doc[nm] = max(doc.get(nm, 0.0), ident)
    return dict(doc=doc, any=anyp, diffs=diffs, tips=tips, doubtful=dbt, every=every)


def doubtful_note(ident, cut):
    """Name the records inside the range whose names doubtful_names.tsv sets aside, so the verdict shows them."""
    if not ident or cut is None:
        return ""
    near = sorted(((v, tip, nm) for tip, (nm, v) in ident.get("doubtful", {}).items() if v >= cut and nm), reverse=True)
    if not near:
        return ""
    listed = ", ".join(f"{tip} filed as {nm} ({_pct(v)})" for v, tip, nm in near[:4])
    more = f" and {len(near) - 4} more" if len(near) > 4 else ""
    return (f". Not counted as rivals: {listed}{more}; the documented records contradict those names "
            f"(doubtful_names.tsv, pending curator review)")


def closest_note(names, ident, show=lambda n: n):
    """Rules 0.8.0: when several names are inside the range, say which is closest and by how many differences
    (iNat 417378280: 1 difference to Ramaria sp. 'PNW10', 8 to 'AZ02', both above the general 98.41%)."""
    diffs = ident.get("diffs") or {}
    have = [n for n in names if n in diffs]
    if len(have) < 2:
        return ""
    have.sort(key=lambda n: (-ident["any"].get(n, 0.0), n))
    x = have[0]
    e, sc = diffs[x]
    rest = ", ".join(f"{show(n)} {diffs[n][0]}" for n in have[1:])
    return (f". Closest is {show(x)}: {e} adjusted difference{'s' if e != 1 else ''} over {sc} compared bases "
            f"(differences to the others: {rest}); the range alone can't separate them, so a curator should judge")


# ----------------------------------------------------------------------------- gap check (rules 0.15.0)
# On-the-fly sets have no benchmark, so the same-species range is the general 98.41% (Vu et al. 2019), and close
# sister species often sit inside it (iNat 395630179, 16 Dec 2026: 100% to Lactarius cinereus, yet "Unresolved"
# because L. blennius was 98.6%). Donn Bialik chose (17 Dec 2026, decision card) to name the species when a clear
# gap separates it. The test is the barcode gap of Meyer & Paulay (2005, PLoS Biol 3:e422) taken between the
# nearest neighbours (as in Meier et al. 2006, Syst Biol 55:715): the largest distance from any reference of the
# closest name X to its nearest fellow X reference must be smaller than the smallest distance from an X reference
# to a reference of the rival name, and the query must sit inside X's spread and outside it for the rival.
GAP_CHECK = False        # set by load_calibration for on-the-fly sets (calibration source "general") only
GAP_MIN_REFS = 3         # X needs this many references to show its spread
GAP_MAX_REFS = 60        # references of each name compared, the nearest to the query first (time: pairs grow fast)


def _dist(a, b, _memo={}):
    k = (a, b) if a < b else (b, a)
    if k not in _memo:
        _memo[k] = 1.0 - align_and_score(ITS_SEQS[a], ITS_SEQS[b], IDENTITY_PARAMS).identity
    return _memo[k]


def gap_check(x, others, ident):
    """Is the closest name x separated from each name in others by a clear gap? Returns (ok, facts):
    facts has x's spread, and per rival the nearest x-to-rival distance and the query's distance to it."""
    every = ident.get("every") or {}
    xs = [t for _v, t in sorted(every.get(x, []), reverse=True) if t in ITS_SEQS][:GAP_MAX_REFS]
    if len(xs) < GAP_MIN_REFS:
        return False, dict(reason=f"only {len(xs)} {x} reference{'s' if len(xs) != 1 else ''} with ITS, too few "
                                  f"to show how far apart {x} records can be (needs {GAP_MIN_REFS})")
    spread = max(min(_dist(a, b) for b in xs if b != a) for a in xs)
    q_x = 1.0 - ident["any"].get(x, 0.0)
    facts = dict(x=x, n_x=len(xs), spread=spread, query_to_x=q_x, rivals=[])
    ok = q_x <= spread
    if not ok:
        facts["reason"] = (f"the query is {_pct(q_x)} from its nearest {x}, farther than {x} references are from "
                           f"their nearest fellow ({_pct(spread)})")
    for r in others:
        rs = [t for _v, t in sorted(every.get(r, []), reverse=True) if t in ITS_SEQS][:GAP_MAX_REFS]
        if not rs:
            return False, dict(facts, reason=f"no {r} reference with ITS to measure")
        between = min(_dist(a, b) for a in xs for b in rs)
        q_r = 1.0 - ident["any"].get(r, 0.0)
        sep = spread < between and q_r > spread
        facts["rivals"].append(dict(name=r, nearest_between=between, query_to=q_r, separated=sep))
        if not sep and "reason" not in facts:
            facts["reason"] = (f"{r} is not separated: its nearest reference is {_pct(between)} from a {x} "
                               f"reference, while {x} references can be {_pct(spread)} from their nearest fellow")
        ok = ok and sep
    return ok, facts


def gap_text(facts, show=lambda n: n):
    x = facts["x"]
    rv = "; ".join(f"nearest {show(r['name'])} {_pct(r['nearest_between'])} from a {x} reference "
                   f"(query {_pct(r['query_to'])})" for r in facts["rivals"])
    return (f"clear gap separates them: no {x} reference (of {facts['n_x']} compared) is more than {_pct(facts['spread'])} from its "
            f"nearest fellow {x}, the query is {_pct(facts['query_to_x'])} from its nearest {x}, and every other "
            f"name in range lies beyond that ({rv})")


def _pct(x):
    return f"{100 * x:.1f}%"


PARTIAL_FRACTION = 0.6   # a query shorter than 60% of the median reference ITS counts as partial


def leaning_with_identity(m_mates, a_mates, tipinfo, ident, cut, partial=None):
    """Spec verdict table with all three lines of evidence: placement + mPTP + ASAP + identity
    within the calibrated range (cut, from the benchmark).

    partial = (query length, median reference length) when the query covers only part of ITS.
    The calibration comes from full-length references; on a short stretch two species can look
    closer than they are (C. abundans and C. lacerata reach 99.5% on ITS2 alone, 98.5% on full ITS).
    So for a partial query any other named species within range, inside its group or not, blocks
    "Same as"."""
    best_doc = max(ident["doc"].items(), key=lambda kv: kv[1], default=(None, 0.0))
    if not m_mates and not a_mates:
        if best_doc[1] >= cut:
            return (f"Unresolved: mPTP and ASAP keep it on its own, but it is {_pct(best_doc[1])} identical "
                    f"to documented {best_doc[0]}, inside the {RANGE} (>= {_pct(cut)})")
        # an undocumented or provisional record inside the range: it can't count as support, but a sequence that
        # close is most likely the same species, so "distinct" would overstate it (14 Dec 2026, job 10: 99.6% to
        # Rutstroemia sp. MK213356 with all the placement weight beside it, called "Sister but distinct")
        best_any = max(((n, v) for n, v in ident["any"].items() if v >= cut), key=lambda kv: kv[1], default=None)
        if best_any:
            nm = CODED_SP.sub(r"sp. '\1'", best_any[0])
            tip = ident.get("tips", {}).get(best_any[0])
            if tip in tipinfo:
                nm += f" ({tipinfo[tip].get('seq_id', tip).split(':', 1)[-1]})"
            return (f"Unresolved: mPTP and ASAP keep it on its own, but it is {_pct(best_any[1])} identical to "
                    f"{nm} (no independent evidence for that name, so it is shown, not counted), "
                    f"inside the {RANGE} (>= {_pct(cut)}); its closest documented reference "
                    f"({best_doc[0] or 'none'}, {_pct(best_doc[1])}) is below it. It most likely belongs with that "
                    f"record; a documented specimen of it would settle the name")
        return (f"Sister but distinct: mPTP and ASAP both keep it on its own, and its closest documented "
                f"reference ({best_doc[0] or 'none'}, {_pct(best_doc[1])}) is below the {RANGE} "
                f"(>= {_pct(cut)}); an exploratory reading: on ITS alone this is not evidence of a new species")
    dm, pm = _names(m_mates, tipinfo)
    da, pa = _names(a_mates, tipinfo)
    named = {tipinfo[t]["name"] for t in list(m_mates) + list(a_mates)
             if firm_name(tipinfo[t]["name"])}
    shared = sorted(set(dm) & set(da))
    within = [n for n in shared if ident["doc"].get(n, 0.0) >= cut]
    rivals = sorted(n for n in named - set(within) if ident["any"].get(n, 0.0) >= cut)
    # A provisional species in its group that is also inside the range blocks "Same as": provisional
    # names never count as support, but each stands for a species hypothesis, and for close sister
    # species (C. intervenosa, C. fuscostriata and 'lacerata-IN01', distinct per the curator,
    # 2026-12-06) the genus-wide range can't tell them apart.
    prov_named = {tipinfo[t]["name"] for t in list(m_mates) + list(a_mates) if "'" in tipinfo[t]["name"]}
    if within:
        rivals += sorted(n for n in prov_named if ident["any"].get(n, 0.0) >= cut)
    # A pair the curator says ITS can't tell apart (genus.json inseparable_pairs): when every
    # close name belongs to that pair and one of them is documented inside the range, name both.
    close_all = set(within) | set(rivals)
    if partial:
        close_all |= {n for n, v in ident["any"].items() if v >= cut and firm_name(n)}
    pair = G.pair_for(close_all) if within else None
    if pair:
        x = max(within, key=lambda n: ident["doc"][n])
        # name every species of the curator's pair or group, not only the ones within range here: with ITS
        # that can't split them, a member with no close reference left (e.g. its type held out) is as likely as the rest
        group = sorted(pair["names"])
        both = " or ".join(group)
        inr = [n for n in group if n != x and ident["any"].get(n, 0.0) >= cut]
        below = [n for n in group if n != x and ident["any"].get(n, 0.0) < cut]
        kind = "a pair ITS can't split" if len(group) == 2 else "a group ITS can't split"
        word = kind.split()[1]
        text = (f"Same as {both} ({kind}): mPTP and ASAP group it with documented {x}, "
                f"and it is {_pct(ident['doc'][x])} identical to a documented {x} ({RANGE} >= {_pct(cut)})")
        if inr:
            text += (", but it is also within range of " + ", ".join(f"{n} {_pct(ident['any'][n])}" for n in inr))
        if below:
            text += ("; " + ", ".join(f"{n} {_pct(ident['any'].get(n, 0.0))}" for n in below)
                     + (" is" if len(below) == 1 else " are") + f" below the range here but in the same {word}")
        return (text + f"; {pair['decided_by']} decided ITS can't tell these "
                + ("two" if len(group) == 2 else "names") + " apart")
    if len(within) == 1 and not rivals and partial:
        x = within[0]
        wide = sorted((n for n, v in ident["any"].items()
                       if v >= cut and n != x and firm_name(n)), key=lambda n: -ident["any"][n])
        if wide:
            listed = ", ".join(f"{n} {_pct(ident['any'][n])}" for n in wide)
            return (f"Unresolved: it covers only part of ITS ({partial[0]} of about {partial[1]} bases). "
                    f"It is {_pct(ident['doc'][x])} identical to documented {x}, but on that stretch it "
                    f"is also within range of {listed}, and the identity range was set on full-length ITS")
    if len(within) == 1 and not rivals:
        x = within[0]
        others = sorted(named - {x})
        note = (f"; its group also holds {', '.join(others)}, but identity to those is below the range"
                if others else "")
        return (f"Same as {x}: mPTP and ASAP both group it with documented {x}, and it is "
                f"{_pct(ident['doc'][x])} identical to a documented {x} ({RANGE} >= {_pct(cut)}){note}")
    if len(within) > 1 or rivals:
        close = sorted(set(within) | set(rivals), key=lambda n: (-ident["any"].get(n, 0.0), n))
        listed = ", ".join(f"{n} {_pct(ident['any'].get(n, 0.0))}" for n in close)
        gap_note = ""
        # the closest name must be a documented one of its group and strictly closer than every other name
        if (GAP_CHECK and not partial and len(close) > 1 and close[0] in within
                and ident["any"].get(close[0], 0.0) > ident["any"].get(close[1], 0.0)):
            x = close[0]
            ok, facts = gap_check(x, close[1:], ident)
            if ok:
                return (f"Same as {x}: mPTP and ASAP both group it with documented {x}, and it is "
                        f"{_pct(ident['doc'][x])} identical to a documented {x} ({RANGE} >= {_pct(cut)}). "
                        "Other names are inside that threshold too ("
                        + ", ".join(f"{n} {_pct(ident['any'].get(n, 0.0))}" for n in close[1:])
                        + "), but a " + gap_text(facts, lambda n: CODED_SP.sub(r"sp. '\1'", n)))
            gap_note = f". No clear gap: {facts['reason']}"
        if len(close) == 1:
            # Rules 0.17.1 (Donn Bialik, 17 Dec 2026, Pluteus 'plautus-PNW09'): the name may come only from records
            # filed under it without independent evidence (KF306033 "plautus"), so say that, not "described species"
            x = close[0]
            tip = ident.get("tips", {}).get(x)
            rec = (tipinfo.get(tip) or {}).get("seq_id", tip or "").split(":", 1)[-1]
            if tip and not counts_as_support(Provenance(tipinfo[tip]["provenance"])):
                doc = ident["doc"].get(x)
                return (f"Unresolved: its closest name is {x} ({_pct(ident['any'].get(x, 0.0))}), but only from a "
                        f"record filed as {x} without independent evidence for the name ({rec}). "
                        + (f"The closest documented {x} is {_pct(doc)}, outside its group"
                           if doc is not None else f"No documented {x} record is in this tree")
                        + ", so nothing anchors the name")
            return (f"Unresolved: its closest described species is {listed}, but no documented {x} reference "
                    f"is left in its group to anchor the name")
        return ("Unresolved: within the calibrated identity range of more than one species (" + listed + ")"
                + closest_note(close, ident) + gap_note)
    # Same as provisional when the numbers back it (Donn Bialik, 2026-12-08): both methods group it with a
    # provisional species, it is inside the calibrated range of that provisional's references, and no named
    # species in its group is inside the range. The methods can lump close sisters (C. intervenosa,
    # C. fuscostriata and 'lacerata-IN01' form one mPTP/ASAP group), so documented names below the range
    # in the same group no longer block it. Provisional names still never count as support.
    def raw_prov(mates):
        return {tipinfo[t]["name"] for t in mates
                if "'" in tipinfo[t]["name"] or CODED_SP.search(tipinfo[t]["name"])}
    show = lambda n: CODED_SP.sub(r"sp. '\1'", n)
    # one entry per provisional species: "sp. QUE01" and "sp. 'QUE01'" are the same name written two ways
    best_prov = {}
    in_both = {show(n) for n in raw_prov(m_mates)} & {show(n) for n in raw_prov(a_mates)}
    for n in raw_prov(m_mates) | raw_prov(a_mates):
        if show(n) not in in_both:
            continue
        v = ident["any"].get(n, 0.0)
        if v > best_prov.get(show(n), (0.0, ""))[0]:
            best_prov[show(n)] = (v, n)
    close_prov = sorted((n for v, n in best_prov.values() if v >= cut), key=lambda n: (-ident["any"][n], n))
    if close_prov:
        if len(close_prov) > 1:
            listed = ", ".join(f"{show(n)} {_pct(ident['any'][n])}" for n in close_prov)
            return ("Unresolved: within the calibrated identity range of more than one provisional species (" + listed + ")"
                    + closest_note(close_prov, ident, show))
        x = close_prov[0]
        wide = sorted((n for n, v in ident["any"].items() if v >= cut and firm_name(n)), key=lambda n: -ident["any"][n])
        if partial and wide:
            listed = ", ".join(f"{n} {_pct(ident['any'][n])}" for n in wide)
            return (f"Unresolved: it covers only part of ITS ({partial[0]} of about {partial[1]} bases). It is "
                    f"{_pct(ident['any'][x])} identical to provisional {show(x)}, but on that stretch it is also "
                    f"within range of {listed}, and the identity range was set on full-length ITS")
        below = sorted(set(dm) | set(da))
        note = ("; its group also holds documented " + ", ".join(f"{n} ({_pct(ident['doc'].get(n, 0.0))})" for n in below)
                + ", below the range" if below else "")
        return (f"Same as provisional {show(x)}: mPTP and ASAP both group it with {show(x)}, and it is "
                f"{_pct(ident['any'][x])} identical to a {show(x)} reference ({RANGE} >= {_pct(cut)}){note}. "
                f"Provisional names never count as support. An exploratory reading: a curator may want to compare them, but an ITS grouping alone is no reason to merge")
    if shared:
        x = max(shared, key=lambda n: ident["doc"].get(n, 0.0))
        return (f"Unresolved: mPTP and ASAP group it with documented {x}, but identity to it is only "
                f"{_pct(ident['doc'].get(x, 0.0))}, below the {RANGE} (>= {_pct(cut)})")
    pshared = sorted(set(pm) & set(pa))
    if not dm and not da and pshared:
        return "Same as provisional " + ", ".join(pshared) + ": mPTP and ASAP agree"
    return None   # fall back to the method-only reading


MIX_DOCUMENTED = 3   # a species group holding this many documented species ...
MIX_NAMES = 8        # ... or this many names is wider than one species (rules 0.8.0)



# ----------------------------------------------------------------------------- six-locus tree (rules 0.12.0)
SIX_LOCUS_SUPPORT = 80.0       # SH-aLRT of the clade the six-locus reading lands in


def separated_species():
    """Names whose documented specimens form their own clade on the six-locus tree with SH-aLRT >= 80
    (multilocus/species_on_tree.tsv, scripts/species_on_tree.py, status "separate, supported")."""
    f = DATA / "multilocus" / "species_on_tree.tsv"
    if not f.exists():
        return {}
    return {r["name"]: r for r in read_tsv(f) if r.get("ml_status") == "separate, supported"}


def multilocus_tip_of(seq_id, specimen=""):
    """The six-locus tree's tip that holds this record (specimens.tsv all_records), for leave-one-out tests."""
    f = DATA / "multilocus" / "specimens.tsv"
    if not f.exists():
        return ""
    for r in read_tsv(f):
        if seq_id in [x.strip() for x in r.get("all_records", "").split(";")]:
            return r["tip_label"]
    return ""


def six_locus_verdict(verdict, seq, ident, cut, work_dir, hide="", in_ingroup=True, bin_dir=""):
    """Rules 0.12.0 (owner's yes, 2026-12-14): when the ITS verdict is Unresolved, place the query's ITS on the
    six-locus tree (scripts/place_multilocus.py). If it falls inside the supported clade of exactly one documented
    species that the six-locus tree separates (separated_species), and its ITS is also within the calibrated
    range of a documented record of that species, say "Same as" that species, with the clade's support and
    concordance as evidence. Leave-one-out on 154 Panaeolus specimens: 50 of 51 such readings right."""
    if not verdict.startswith("Unresolved") or not in_ingroup or cut is None or not ident:
        return verdict
    sep = separated_species()
    if not sep:
        return verdict
    if str(ROOT / "scripts") not in sys.path:
        sys.path.insert(0, str(ROOT / "scripts"))
    import place_multilocus as PM
    if bin_dir:
        PM.BIN = bin_dir
    try:
        r = PM.place(G.slug, {"query locus=ITS": seq}, Path(work_dir), hide=hide, threads=1)
    except Exception as e:      # a failed six-locus run leaves the ITS verdict as it is, and says so
        return verdict + f". Six-locus check not run ({type(e).__name__})"
    if r.get("status") != "placed" or len(r.get("names", [])) != 1:
        return verdict
    x = r["names"][0]
    if x not in sep or (r.get("sh_alrt") or 0) < SIX_LOCUS_SUPPORT:
        return verdict
    if ident["doc"].get(x, 0.0) < cut:
        return verdict
    s = sep[x]
    conc = (f", gCF {s['ml_gcf']}, sCF {s['ml_scf']}" if s.get("ml_gcf") else "")
    why = verdict[len("Unresolved: "):] if verdict.startswith("Unresolved: ") else verdict
    return (f"Same as {x}: by ITS alone it is unresolved ({why}); on the six-locus tree (ITS, LSU, SSU, tef1, "
            f"rpb1, rpb2) it falls inside the supported clade of documented {x} ({r['documented_in_clade']} "
            f"documented of {r['clade_size']} specimens; SH-aLRT {r['sh_alrt']:g}), one of {len(sep)} species that "
            f"tree separates with support ({x}: {s['ml_support']}{conc}; species_on_tree.tsv), and it is "
            f"{_pct(ident['doc'][x])} identical to a documented {x} record")


def mixture_note(m_mates, a_mates, tipinfo):
    """Rules 0.8.0: say when an mPTP or ASAP group is a mixture of many names. In iNat 417378280's job mPTP put
    the query in a group of 65 records under ~26 names (incl. documented R. botrytis, R. parabotrytis,
    R. rubrievanescens), so "mPTP groups it with AZ02" was weak evidence. Wording only; the verdict is unchanged."""
    parts = []
    for label, mates in (("mPTP", m_mates), ("ASAP", a_mates)):
        if not mates:
            continue
        names = {CODED_SP.sub(r"sp. '\1'", tipinfo[t]["name"]) for t in mates}
        documented, _ = _names(mates, tipinfo)
        if len(documented) >= MIX_DOCUMENTED or len(names) >= MIX_NAMES:
            parts.append((label, f"{len(mates)} references under {len(names)} names "
                                 f"({len(documented)} documented species)"))
    if not parts:
        return ""
    if len(parts) == 2 and parts[0][1] == parts[1][1]:
        said = f"mPTP's and ASAP's groups each hold {parts[0][1]}"
    else:
        said = "; ".join(f"{label}'s group holds {d}" for label, d in parts)
    return (". Note: " + said + ", wider than one species, so sharing that group is weak evidence "
            "on its own; the placement and identity carry more weight here")


def leaning(row, m_mates, a_mates, tipinfo, ident=None, cut=None, partial=None):
    """The leaning, plus a note when a species group is a wide mixture of names (rules 0.8.0)."""
    out = _leaning(row, m_mates, a_mates, tipinfo, ident, cut, partial)
    if m_mates is None or a_mates is None or out.startswith(("Not ", "Unresolved: fits nowhere", "Unresolved: lands between")):
        return out
    return out + mixture_note(m_mates, a_mates, tipinfo)


def _leaning(row, m_mates, a_mates, tipinfo, ident=None, cut=None, partial=None):
    """What the evidence points to, following the spec's verdict table.

    With a calibration (cut = identity range from the benchmark) identity takes part in the
    verdict; without one it is shown only."""
    if row["far_from_references"] == "yes":
        return f"Unresolved: fits nowhere well in this tree (maybe not {G.name}, or a faulty sequence)"
    if row["lands_among"].startswith("neighbours"):
        return f"Not {G.name}: lands among " + row["lands_among"].split(": ", 1)[1]
    if row["lands_among"].startswith("between"):
        return f"Unresolved: lands between {G.name} and its neighbours"
    if m_mates is None or a_mates is None:
        return "Unresolved: " + _say("mPTP", m_mates, tipinfo) + "; " + _say("ASAP", a_mates, tipinfo)
    if ident is not None and cut is not None:
        out = leaning_with_identity(m_mates, a_mates, tipinfo, ident, cut, partial)
        if out:
            return out
    if not m_mates and not a_mates:
        return "Sister but distinct: mPTP and ASAP both keep it on its own (an exploratory reading: on ITS alone not evidence of a new species)"
    dm, pm = _names(m_mates, tipinfo)
    da, pa = _names(a_mates, tipinfo)
    um, ua = _undocumented(m_mates, tipinfo), _undocumented(a_mates, tipinfo)
    if len(dm) == 1 and dm == da and set(um) & set(ua):
        other = ", ".join(sorted(set(um) & set(ua)))
        return (f"Unresolved: mPTP and ASAP group it with documented {dm[0]}, but the same group also "
                f"holds {other}, named without independent evidence. A curator should check whether ITS "
                f"can separate them")
    if len(dm) == 1 and dm == da:
        extra = f" (its group also holds provisional {', '.join(sorted(set(pm) | set(pa)))})" if (pm or pa) else ""
        return f"Same as {dm[0]}: mPTP and ASAP both group it with documented {dm[0]}{extra}"
    if not dm and not da and m_mates and a_mates and set(pm) & set(pa):
        return "Same as provisional " + ", ".join(sorted(set(pm) & set(pa))) + ": mPTP and ASAP agree"
    if not dm and not da and not (pm or pa) and set(um) & set(ua):
        nm = ", ".join(sorted(set(um) & set(ua)))
        return (f"Unresolved: mPTP and ASAP both group it with {nm}, but no {nm} reference has "
                "independent evidence yet (shown, not counted)")
    if len(dm) > 1 or len(da) > 1:
        return ("Unresolved: its group holds more than one documented species. "
                + _say("mPTP", m_mates, tipinfo) + "; " + _say("ASAP", a_mates, tipinfo))
    return ("Unresolved: mPTP and ASAP disagree. "
            + _say("mPTP", m_mates, tipinfo) + "; " + _say("ASAP", a_mates, tipinfo))


IDENTITY_PARAMS = IdentityParams()   # --count-boundary-substitutions switches the off-by-default option on


def identity_hits(qseq, refs, tipinfo, skip_specimen=None, k=3):
    params = IDENTITY_PARAMS
    hits = []
    for tip, s in refs.items():
        if skip_specimen and tipinfo[tip]["specimen"] == skip_specimen:
            continue
        r = align_and_score(qseq, s, params)
        hits.append((r.identity, r.coverage_a, tip, r))
    hits.sort(key=lambda h: (-h[0], -h[1]))
    out = []
    for ident, cov, tip, r in hits[:k]:
        info = tipinfo[tip]
        extra = f", +{len(COPIES[tip])} identical copies" if COPIES.get(tip) else ""
        out.append(f"{ident:.2%} {info['name']} [{info['provenance']}] {tip} (query covered {cov:.0%}{extra})")
    return out, hits[0] if hits else None, hits


CLOSEST_DOCUMENTED = 3   # rules 0.16.0: how many of the closest documented species every reading names


def detail(row, allhits, m_mates, a_mates, a2, tipinfo, partial, k=10):
    """What the job runner needs beyond results.tsv: the closest references with their seq_id,
    name, provenance and role, and the best identity to each documented name."""
    def ref(tip, ident=None, cov=None):
        t = tipinfo[tip]
        d = dict(tip=tip, seq_id=t["seq_id"], name=t["name"], name_as_filed=t.get("name_as_filed", t["name"]),
                 provenance=t["provenance"], role=t["role"], specimen=t.get("specimen", ""),
                 source_url=t.get("source_url", ""))
        if ident is not None:
            d.update(identity=round(ident, 6), query_covered=round(cov, 4))
        if COPIES.get(tip):
            # same name, identical ITS: these records share this tip (genus.json share_identical_tips)
            d["identical_copies"] = COPIES[tip]
        return d
    best_doc = {}
    for ident, cov, tip, _r in allhits:
        t = tipinfo[tip]
        if t["role"] == "ingroup" and counts_as_support(Provenance(t["provenance"])) and t["name"] not in best_doc:
            best_doc[t["name"]] = ref(tip, ident, cov)
    # Rules 0.16.0 (Donn Bialik, 17 Dec 2026): always name the closest species anchored by a documented record
    # (type, publication, expert), whatever the verdict, so a reading crowded by provisional or undocumented
    # records (Pluteus 'plautus-PNW09') still says which described species it is nearest to and how far away
    closest_doc = []
    for name, d in best_doc.items():
        if firm_name(name) and not tipinfo[d["tip"]].get("name_doubtful"):
            closest_doc.append(d)
        if len(closest_doc) == CLOSEST_DOCUMENTED:
            break
    return dict(
        leaning=row["leaning"],
        closest_documented=closest_doc,
        identity_range_lower_bound=CAL.get("cut"),
        pendant_cutoff=FAR_PENDANT,
        partial=dict(query_bases=partial[0], median_reference_bases=partial[1]) if partial else None,
        nearest=[ref(tip, i, c) for i, c, tip, _r in allhits[:k]],
        best_documented_per_name=best_doc,
        mptp_mates=None if m_mates is None else sorted(m_mates),
        asap_mates=None if a_mates is None else sorted(a_mates),
        asap_second_best_mates=None if a2 is None else sorted(a2),
    )


_LOO = None
ITS_SEQS = {}  # tip -> ITS region (tree/its.fasta), for the weight on identical references
COPIES = {}   # tip -> records with the same name and identical ITS that share it (identical_copies.tsv)


def _run_loo(q):
    """One leave-one-out test in a worker process (forked, so it shares main()'s set-up)."""
    return _LOO(q)


def parse_mptp(path):
    groups, cur = {}, None
    for line in open(path):
        line = line.strip()
        m = re.match(r"Species (\d+):", line)
        if m:
            cur = int(m.group(1))
            continue
        if cur is not None and line and not line.startswith(("Number", "Null", "Best", "LRT", "MCMC")):
            groups[line] = cur
    return groups


# ----------------------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genus", default="clitocybula", help="folder under reference-data (default clitocybula)")
    ap.add_argument("--out", default="")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--jobs", type=int, default=1,
                    help="leave-one-out tests run at the same time (each uses --threads); default 1")
    ap.add_argument("--bin", default="", help="folder holding the programs (default: PATH)")
    ap.add_argument("--asap", default="", help="path to an ASAP binary (optional)")
    ap.add_argument("--query", default="",
                    help="FASTA of submitted sequences to place (instead of the pilot sets); needs --out")
    ap.add_argument("--benchmark", action="store_true",
                    help="leave-one-out over the truth set (documented references of the genus and all "
                         "neighbours) instead of the pilot test sets; default output reference-data/<genus>/benchmark")
    ap.add_argument("--calibration", default=None,
                    help="benchmark calibration to use (default reference-data/<genus>/benchmark/calibration.json; "
                         "pass '' for none)")
    ap.add_argument("--hide", default="",
                    help="comma-separated tips to leave out of tree, alignment and identity for this run (with "
                         "--query: a submitted record that is already a reference, so it isn't compared with itself)")
    ap.add_argument("--count-boundary-substitutions", action="store_true",
                    help="count a substitution between two repeats instead of forgiving it (off by default; "
                         "the calibrated identity range was set with it off)")
    a = ap.parse_args()
    global IDENTITY_PARAMS
    IDENTITY_PARAMS = IdentityParams(count_boundary_substitutions=a.count_boundary_substitutions)
    set_genus(a.genus)
    if a.calibration is None:
        a.calibration = str(DATA / "benchmark" / "calibration.json")
    load_calibration(a.calibration)
    if a.query and not a.out:
        sys.exit("--query needs --out (a folder for this run's results)")
    if not a.out:
        a.out = str(DATA / ("benchmark" if a.benchmark else "placement"))

    def B(prog):
        return str(Path(a.bin) / prog) if a.bin else prog

    out = Path(a.out).resolve()   # absolute, because ASAP runs inside its own work folder
    out.mkdir(parents=True, exist_ok=True)
    work = out / "work"
    if work.exists():
        shutil.rmtree(work)
    work.mkdir()
    log = open(out / "run.log", "w")

    refset = (read_tsv(DATA / "refset.tsv") + [r for f in G.neighbour_paths() for r in read_tsv(f)]
              + read_tsv(DATA / "outgroup_candidates.tsv"))
    # model for EPA-ng: genus.json, else the tree's own best-fit model converted to RAxML-NG syntax
    tree_model = json.load(open(TREE / "build_info.json")).get("best_model_bic", "")
    placement_model = G.placement_model or iqtree_to_raxml(tree_model)
    tips = read_tsv(TREE / "tips.tsv")
    log_rows = read_tsv(TREE / "tree_input_log.tsv")
    # curator name corrections (name_corrections.tsv), plus the names protologues give to types GenBank does not
    # mark (reference-data/hidden_types.tsv): used for every name this run shows or counts
    corr = corrected_names(DATA, [r["seq_id"] for r in tips + log_rows])
    for r in tips + log_rows:
        r["name_as_filed"] = r["name"]
        r["name"] = corr.get(r["seq_id"], r["name"])
    # provenance comes from refset.tsv, which carries curator decisions (provenance_corrections.tsv)
    # made after the tree was built
    prov_now = {r["seq_id"]: r["provenance"] for r in read_tsv(DATA / "refset.tsv")}
    for r in tips + log_rows:
        r["provenance"] = prov_now.get(r["seq_id"], r["provenance"])
    # doubtful_names.tsv (scripts/find_doubtful_names.py, curator-reviewed): records whose filed name the
    # documented records contradict; they keep their name, but it is not counted as a rival
    doubtful = {r["seq_id"] for r in read_tsv(DATA / "doubtful_names.tsv")} \
        if (DATA / "doubtful_names.tsv").exists() else set()
    for r in tips:
        r["name_doubtful"] = r["seq_id"] in doubtful
    tipinfo = {t["tip_label"]: t for t in tips}
    copy_rows = read_tsv(TREE / "identical_copies.tsv") if (TREE / "identical_copies.tsv").exists() else []
    # --hide can also name a record that shares a tip as an identical copy (the submitted record itself): it is
    # taken off that tip's copies, so it neither lends the tip its evidence nor is listed as a copy of itself
    hidden_copies = {t for t in a.hide.split(",") if t} & {r["tip_label"] for r in copy_rows}
    copy_rows = [r for r in copy_rows if r["tip_label"] not in hidden_copies]
    if copy_rows:
        apply_shared_tips(tips, copy_rows, prov_now)
        for r in copy_rows:
            COPIES.setdefault(r["copy_of_tip"], []).append(dict(
                seq_id=r["seq_id"], name=r["name"], provenance=prov_now.get(r["seq_id"], r["provenance"]),
                specimen=r["specimen"], source_url=r["source_url"]))
    neighbours = [t["tip_label"] for t in tips if t["role"] == G.neighbour_role]
    aln_full = read_fasta(TREE / "alignment.fasta")
    its = read_fasta(TREE / "its.fasta")
    ref_len = int(statistics.median(len(v) for v in its.values()))
    ITS_SEQS.update({k: v.upper() for k, v in its.items()})

    def partial_of(seq):
        n = len(seq.replace("-", ""))
        return (n, ref_len) if n < PARTIAL_FRACTION * ref_len else None
    tree_text = (TREE / "tree.treefile").read_text()
    hidden = [t for t in a.hide.split(",") if t and t not in hidden_copies]
    missing = [t for t in hidden if t not in tipinfo]
    if missing:
        sys.exit(f"--hide: not tips of the {G.name} tree: {', '.join(missing)}")
    if hidden:
        aln_full = {k: v for k, v in aln_full.items() if k not in hidden}
        its = {k: v for k, v in its.items() if k not in hidden}
        for k in hidden:
            ITS_SEQS.pop(k, None)
        neighbours = [n for n in neighbours if n not in hidden]

    # 0. trimAl's column map, re-derived and checked against the committed trimmed alignment
    run([B("trimal"), "-in", TREE / "alignment.fasta", "-out", work / "check.trimmed.fasta",
         "-gappyout", "-colnumbering"], log, stdout=open(work / "colmap.txt", "w"))
    cols = [int(x) for x in open(work / "colmap.txt").read().split("\t", 1)[1].replace(",", " ").split()]
    trimmed = {k: v for k, v in read_fasta(TREE / "alignment.trimmed.fasta").items() if k not in hidden}
    for k, v in trimmed.items():
        assert "".join(aln_full[k][c] for c in cols).upper() == v.upper(), f"column map mismatch {k}"

    set_a, set_b = choose_queries(tips, log_rows, refset)
    if a.benchmark:
        set_a, set_b = [], choose_truth_set(tips)
    if a.query:
        set_a, set_b = [], []
        for n, (k, v) in enumerate(read_fasta(a.query).items(), 1):
            set_a.append(dict(query=f"Q_{n}_" + re.sub(r"[^A-Za-z0-9._-]", "_", k)[:40], seq_id=f"query:{k}",
                              set="query", name="(submitted)", name_as_filed="", provenance="", specimen="",
                              why_chosen="submitted sequence", sequence=v.replace("-", "").upper()))
    queries = set_a + set_b
    for q in set_b:
        q["sequence"] = its[q["tip_label"]]

    # 1. align every query onto the untrimmed reference alignment, then apply the column map
    write_fasta(work / "ref.full.fasta", aln_full)
    write_fasta(work / "queries.raw.fasta", {q["query"]: q["sequence"] for q in queries})
    with open(work / "mafft.out", "w") as fh:
        run([B("mafft"), "--addfragments", work / "queries.raw.fasta", "--keeplength",
             "--adjustdirection", "--thread", a.threads * a.jobs, work / "ref.full.fasta"], log, stdout=fh)
    merged = read_fasta(work / "mafft.out")
    q_aln, q_full = {}, {}
    for k, v in merged.items():
        name = k[3:] if k.startswith("_R_") else k
        if name.startswith(("Q_", "L_")):
            q_aln[name] = "".join(v[c] for c in cols).upper()
            q_full[name] = v.upper()          # on every column of alignment.fasta, for the website's alignment view
            next(q for q in queries if q["query"] == name)["reversed"] = "yes" if k.startswith("_R_") else "no"
    for q in queries:
        q["aligned_bases"] = sum(c not in "-." for c in q_aln[q["query"]])
    write_fasta(out / "queries.aligned.fasta", {q["query"]: q_aln[q["query"]] for q in queries})
    write_fasta(out / "queries.raw.fasta", {q["query"]: q["sequence"] for q in queries})

    def place(ref_tree_obj, msa, qfa, wdir):
        """RAxML-NG evaluate (model for EPA-ng) -> EPA-ng -> gappa graft + EDPL."""
        wdir.mkdir(parents=True, exist_ok=True)
        (wdir / "ref.tree").write_text(to_newick(ref_tree_obj.root) + ";\n")
        write_fasta(wdir / "ref.fasta", msa)
        run_raxml_evaluate([B("raxml-ng"), "--evaluate", "--msa", wdir / "ref.fasta", "--tree", wdir / "ref.tree",
                            "--model", placement_model, "--prefix", wdir / "ev", "--seed", SEED, "--redo"],
                           log, a.threads)
        run([B("epa-ng"), "--tree", wdir / "ev.raxml.bestTree", "--ref-msa", wdir / "ref.fasta",
             "--query", qfa, "--model", wdir / "ev.raxml.bestModel", "--outdir", wdir,
             "--threads", a.threads, "--redo",
             # epa-ng keeps only its 7 best spots by default. When a query matches many identical
             # references the weight is spread over dozens of equal spots, so 7 hold a fraction of it
             # and the "smallest group holding every likely spot" came out too small. Keep enough.
             "--filter-acc-lwr", "0.999", "--filter-max", "10000"], log)
        run([B("gappa"), "examine", "graft", "--jplace-path", wdir / "epa_result.jplace",
             "--fully-resolve", "--out-dir", wdir, "--allow-file-overwriting"], log)
        run([B("gappa"), "examine", "edpl", "--jplace-path", wdir / "epa_result.jplace",
             "--out-dir", wdir, "--allow-file-overwriting"], log)
        jp = json.load(open(wdir / "epa_result.jplace"))
        edpl = {}
        if (wdir / "edpl_list.csv").exists():
            rows = list(csv.reader(open(wdir / "edpl_list.csv")))
            # columns: Sample, Pquery, Multiplicity, EDPL (gappa 0.9.0); the query name is the second
            name_col = rows[0].index("Pquery") if rows and "Pquery" in rows[0] else 1
            for r in rows[1:]:
                if r:
                    edpl[r[name_col]] = float(r[-1])
        by_name = {}
        for pq in jp["placements"]:
            for n in pq.get("n", []) or [x[0] for x in pq.get("nm", [])]:
                by_name[n] = pq
        return jp, by_name, edpl, None

    # 2. mPTP, on the genus only. Neighbours are pruned first: with one tip per species
    #    they break mPTP's assumptions (see README), and their delimitation is not our question.
    minbr_cache = {}

    def mptp(grafted_newick, drop, prefix):
        root = parse_newick(grafted_newick)
        for t in drop:
            root = prune_tip(root, t)
        Path(str(prefix) + ".tree").write_text(to_newick(root) + ";\n")
        if "minbr" not in minbr_cache:
            # minimum branch length from the reference alignment (the genus + outgroup)
            keep = {k: v for k, v in trimmed.items() if k not in neighbours}
            write_fasta(str(prefix) + ".minbr.fasta", keep)
            with open(str(prefix) + ".minbr.log", "w") as fh:
                run(["mptp", "--minbr_auto", str(prefix) + ".minbr.fasta", "--tree_file",
                     str(prefix) + ".tree", "--output_file", str(prefix) + ".minbr",
                     "--outgroup", OUTGROUP], log, stdout=fh)
            m = re.findall(r"should be set to ([0-9.eE-]+)", open(str(prefix) + ".minbr.log").read())
            minbr_cache["minbr"] = m[-1]
        run(["mptp", "--ml", "--" + minbr_cache.get("mode", "multi"), "--tree_file", str(prefix) + ".tree", "--output_file", prefix,
             "--outgroup", OUTGROUP, "--outgroup_crop", "--minbr", minbr_cache["minbr"],
             "--seed", SEED], log)
        return parse_mptp(str(prefix) + ".txt")

    def mates_of(groups, q, exclude_prefix=("Q_", "L_")):
        g = groups.get(q)
        return [t for t, gg in groups.items() if gg == g and t != q and not t.startswith(exclude_prefix)]

    ingroup_aln = {k: v for k, v in trimmed.items() if tipinfo[k]["role"] == "ingroup"}

    def asap(extra, wdir, drop=()):
        """ASAP on the genus's sequences (+ one query), Jukes-Cantor distances (ASAP's default).
        Returns {rank: {tip: group}} for the two best-scoring partitions, or None if ASAP stops."""
        if not a.asap:
            return None
        wdir.mkdir(parents=True, exist_ok=True)
        seqs = {k: v for k, v in ingroup_aln.items() if k not in drop}
        seqs.update(extra)
        write_fasta(wdir / "asap.fasta", seqs)
        with open(wdir / "asap.log", "w") as fh:
            p = subprocess.run([a.asap, "-o", str(wdir), str(wdir / "asap.fasta")],
                               stdout=fh, stderr=subprocess.STDOUT, cwd=wdir)
        log.write(f"$ {a.asap} -o {wdir} {wdir / 'asap.fasta'}  (exit {p.returncode})\n")
        log.flush()
        if p.returncode != 0:
            # An ASAP that was asked for but failed must stop the run: carrying on would
            # silently drop ASAP from every verdict.
            raise RuntimeError(f"ASAP failed (exit {p.returncode}) in {wdir}; see {wdir / 'asap.log'}")
        out_ = {}
        for rank in (1, 2):
            f = wdir / f"asap.fasta.Partition_{rank}.csv"
            if not f.exists():
                return None
            g = {}
            for line in open(f):
                parts = [x.strip() for x in line.split(",")]
                if len(parts) >= 2 and parts[0] in seqs:
                    g[parts[0]] = parts[1]
            out_[rank] = g
        return out_

    def asap_mates(res, q, rank=1):
        if res is None:
            return None
        g = res[rank]
        return [t for t, gg in g.items() if gg == g.get(q) and t != q]

    def fill_methods(row, m_mates, a_mates, a2):
        for key, mates, method in (("mptp", m_mates, "mPTP"), ("asap", a_mates, "ASAP"),
                                   ("asap_second_best", a2, "ASAP")):
            if mates is None:
                row[f"{key}_group_size"] = ""
                row[f"{key}_group"] = (f"not run (did not land inside {G.name})"
                                       if not row["_in_ingroup"] else "not run (ASAP stopped; see log)")
            else:
                row[f"{key}_group_size"] = len(mates) + 1
                row[f"{key}_group"] = describe(mates, tipinfo) if mates else "alone (its own species group)"

    results = []
    ref_full = RefTree(tree_text, exclude=hidden)

    # ---- baseline: mPTP on the reference tree alone
    base_dir = work / "baseline"
    base_dir.mkdir()
    if G.mptp_mode in ("single", "multi"):
        minbr_cache["mode"] = G.mptp_mode
        base_groups = mptp(to_newick(ref_full.root) + ";", neighbours, base_dir / "mptp")
    else:
        # "auto" (on-the-fly sets, no benchmark): run both mPTP modes on the reference tree alone and keep the
        # one whose groups agree best with the documented names (pairs of documented records: same name together,
        # different names apart). On 12 Dec 2026, 141 Agrocybe records: multi 1 group (11.8% of pairs right),
        # single 18 groups (92.6%).
        scores = {}
        for mode in ("multi", "single"):
            minbr_cache["mode"] = mode
            g = mptp(to_newick(ref_full.root) + ";", neighbours, base_dir / f"mptp_{mode}")
            doc = [t for t in g if t in tipinfo and firm_name(tipinfo[t]["name"])
                   and counts_as_support(Provenance(tipinfo[t]["provenance"]))]
            pairs = [(x, y) for i, x in enumerate(doc) for y in doc[i + 1:]]
            right = sum((tipinfo[x]["name"] == tipinfo[y]["name"]) == (g[x] == g[y]) for x, y in pairs)
            scores[mode] = dict(groups=len(set(g.values())), documented_records=len(doc),
                                pairs=len(pairs), agreement=round(right / len(pairs), 3) if pairs else None)
        best = max(("multi", "single"), key=lambda m: (scores[m]["agreement"] or 0, m == "multi"))
        minbr_cache["mode"], minbr_cache["mode_scores"] = best, scores
        for f in Path(base_dir).glob(f"mptp_{best}.*"):
            shutil.copy(str(f), str(base_dir / f.name.replace(f"mptp_{best}", "mptp")))
        base_groups = parse_mptp(str(base_dir / "mptp.txt"))
    shutil.copy(str(base_dir / "mptp.txt"), out / "mptp_reference_only.txt")
    base_asap = asap({}, base_dir / "asap")
    if base_asap:
        for f in ("asap.fasta.Partition_1.csv", "asap.fasta.Partition_2.csv", "asap.fasta.all"):
            shutil.copy(str(base_dir / "asap" / f), out / f.replace("asap.fasta", "asap_reference_only"))
        (out / "asap_reference_only.log").write_text(
            "\n".join(l for l in open(base_dir / "asap" / "asap.log").read().splitlines()
                      if l.strip() and not l.startswith(("/*", "*/", "\t"))) + "\n")

    # ---- set A: one EPA-ng run with all of them
    a_dir = work / "setA"
    if set_a:
        write_fasta(work / "setA.query.fasta", {q["query"]: q_aln[q["query"]] for q in set_a})
        jp, by_name, edpl, _ = place(ref_full, trimmed, work / "setA.query.fasta", a_dir)
        ec = edge_clades(jp["tree"], OUTGROUP)
        spots_a = tip_spots(jp["tree"])
        rows_a = []
        for q in set_a:
            row = dict(q)
            row.update(placement_summary(by_name[q["query"]], ec, ref_full, tipinfo, spots_a))
            row["edpl"] = round(edpl.get(q["query"], float("nan")), 5)
            rows_a.append(row)
        tree_tips = parse_newick(tree_text).tips()
        positions = tree_positions(jp, by_name, [q["query"] for q in set_a], tree_tips,
                                   hashlib.sha256((TREE / "tree.treefile").read_bytes()).hexdigest(),
                                   hashlib.sha256((TREE / "alignment.fasta").read_bytes()).hexdigest(), q_full)
        (out / "tree_positions.json").write_text(json.dumps(positions, indent=1) + "\n")
        grafted_a = (a_dir / "epa_result.newick").read_text()
        for f, g in (("epa_result.jplace", "setA.jplace"), ("epa_result.newick", "setA_grafted.newick")):
            shutil.copy(str(a_dir / f), out / g)
        all_q = [r["query"] for r in rows_a]
        for row in rows_a:
            q = row["query"]
            if row["_in_ingroup"]:
                # one query at a time: the others are pruned so queries cannot group with each other
                groups = mptp(grafted_a, neighbours + [x for x in all_q if x != q], a_dir / f"mptp_{q}")
                m_mates = mates_of(groups, q)
                a_res = asap({q: q_aln[q]}, a_dir / f"asap_{q}")
                a_mates = asap_mates(a_res, q)
                a2 = asap_mates(a_res, q, 2)
            else:
                m_mates = a_mates = a2 = None
            fill_methods(row, m_mates, a_mates, a2)
            hits, top, allhits = identity_hits(row["sequence"], its, tipinfo)
            row["top_identity_hits"] = " | ".join(hits)
            row["top_identity"] = f"{top[0]:.4f}" if top else ""
            nid = name_identity(allhits, tipinfo) if CAL else None
            row["leaning"] = leaning(row, m_mates, a_mates, tipinfo,
                                     nid, CAL.get("cut"),
                                     partial_of(row["sequence"]))
            row["leaning"] = six_locus_verdict(row["leaning"], row["sequence"], nid, CAL.get("cut"),
                                               a_dir / f"six_{q}", in_ingroup=row["_in_ingroup"], bin_dir=a.bin)
            row["leaning"] += doubtful_note(nid, CAL.get("cut"))
            row["_detail"] = detail(row, allhits, m_mates, a_mates, a2, tipinfo, partial_of(row["sequence"]))
            results.append(row)

    # ---- set B: leave one out, one run each. The tests are independent, so with --jobs N they run
    #      N at a time (separate processes; each test's programs use --threads). Order of results is kept.
    def loo(q):
        tip = q["tip_label"]
        ref_b = RefTree(tree_text, exclude=[tip])
        bdir = work / f"loo_{tip}"
        msa = {k: v for k, v in trimmed.items() if k != tip}
        write_fasta(bdir.with_suffix(".query.fasta"), {q["query"]: q_aln[q["query"]]})
        jpb, by_b, edpl_b, _ = place(ref_b, msa, bdir.with_suffix(".query.fasta"), bdir)
        ecb = edge_clades(jpb["tree"], OUTGROUP)
        row = dict(q)
        row.update(placement_summary(by_b[q["query"]], ecb, ref_b, tipinfo, tip_spots(jpb["tree"])))
        row["edpl"] = round(edpl_b.get(q["query"], float("nan")), 5)
        before_m = {t for t, gg in base_groups.items() if gg == base_groups.get(tip) and t != tip}
        before_a = set(asap_mates(base_asap, tip) or []) if base_asap else None
        if row["_in_ingroup"]:
            groups = mptp((bdir / "epa_result.newick").read_text(),
                          [n for n in neighbours if n != tip], bdir / "mptp")
            m_mates = mates_of(groups, q["query"])
            a_res = asap({q["query"]: q_aln[q["query"]]}, bdir / "asap", drop=[tip])
            a_mates = asap_mates(a_res, q["query"])
            a2 = asap_mates(a_res, q["query"], 2)
        else:
            m_mates = a_mates = a2 = None
        fill_methods(row, m_mates, a_mates, a2)

        def back(before, mates):
            if tip in neighbours:
                return "n/a (neighbour)"
            if mates is None:
                return f"no (did not land inside {G.name})" if not row["_in_ingroup"] else "not run"
            if before is None:
                return "not run"
            if set(mates) == before:
                return "yes"
            return "partly" if before & set(mates) else "no"
        row["mptp_same_group_as_before"] = back(before_m, m_mates)
        row["asap_same_group_as_before"] = back(before_a, a_mates)
        hits, top, allhits = identity_hits(q["sequence"], {k: v for k, v in its.items() if k != tip},
                                  tipinfo, skip_specimen=q["specimen"] or None)
        row["top_identity_hits"] = " | ".join(hits)
        row["top_identity"] = f"{top[0]:.4f}" if top else ""
        nid = name_identity(allhits, tipinfo) if CAL else None
        row["leaning"] = leaning(row, m_mates, a_mates, tipinfo,
                                 nid, CAL.get("cut"),
                                 partial_of(q["sequence"]))
        row["leaning"] = six_locus_verdict(row["leaning"], q["sequence"], nid, CAL.get("cut"), bdir / "six",
                                           hide=multilocus_tip_of(q["seq_id"]), in_ingroup=row["_in_ingroup"],
                                           bin_dir=a.bin)
        row["leaning"] += doubtful_note(nid, CAL.get("cut"))
        # hide-and-put-back check: did it come back to where it was?
        if tip in neighbours:
            row["came_back_right"] = "yes" if row["lands_among"].startswith("neighbours") else "no"
        else:
            r1, r2 = row["mptp_same_group_as_before"], row["asap_same_group_as_before"]
            row["came_back_right"] = "yes" if r1 == r2 == "yes" else ("partly" if "yes" in (r1, r2) or "partly" in (r1, r2) else "no")
        return row

    global _LOO
    _LOO = loo
    if a.jobs > 1 and len(set_b) > 1:
        import multiprocessing as mp
        log.flush()   # so forked workers don't each write the parent's unflushed log lines
        with mp.get_context("fork").Pool(a.jobs) as pool:
            results.extend(pool.map(_run_loo, set_b, chunksize=1))
    else:
        results.extend(loo(q) for q in set_b)

    asap_note = "not run" if not a.asap else dict(
        binary=Path(a.asap).name, distance="Jukes-Cantor (ASAP default)", seed="clock (this ASAP build ignores -x; see docs/methods.md)", partition_used="rank 1 (best ASAP score)",
        reference_only_groups=len(set(base_asap[1].values())) if base_asap else None)
    fields = ["query", "set", "seq_id", "name", "name_as_filed", "provenance", "specimen", "why_chosen", "leaning",
              "came_back_right", "reversed", "aligned_bases", "landing", "lands_among", "best_lwr",
              "placements_for_95pct", "weight_in_spots", "identical_refs", "identical_refs_weight", "edpl", "pendant_length", "far_from_references",
              "home_clade", "home_clade_size", "home_clade_support", "genus_check", "genus_check_text",
              "mptp_group_size", "mptp_group", "mptp_same_group_as_before",
              "asap_group_size", "asap_group", "asap_same_group_as_before",
              "asap_second_best_group_size", "asap_second_best_group",
              "top_identity", "top_identity_hits"]
    write_tsv(out / "results.tsv", results, fields)
    if a.query:
        # machine-readable details for the job runner (mycoview_placement.result builds mv-placement-result/1)
        (out / "query_details.json").write_text(json.dumps(
            [dict(query=r["query"], seq_id=r["seq_id"], **r["_detail"]) for r in results if "_detail" in r],
            indent=1) + "\n")
    write_tsv(out / "queries.tsv", queries,
              ["query", "set", "seq_id", "name", "name_as_filed", "provenance", "specimen", "why_chosen"])

    bg = defaultdict(list)
    for t, g in base_groups.items():
        bg[g].append(t)
    write_tsv(out / "mptp_reference_groups.tsv",
              [dict(group=i + 1, size=len(m), members=describe(m, tipinfo, limit=6), tips=",".join(sorted(m)))
               for i, (g, m) in enumerate(sorted(bg.items(), key=lambda kv: (-len(kv[1]), sorted(kv[1]))))],
              ["group", "size", "members", "tips"])

    info = dict(
        built=datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        # spec, Rules versioning: every result records its rules, reference-set and program versions
        genus=G.name, rules_version=RULES_VERSION, package_version=__version__,
        reference_set={f: hashlib.sha256((DATA / f).read_bytes()).hexdigest()[:16]
                       for f in ("refset.tsv", "name_corrections.tsv", "provenance_corrections.tsv", "doubtful_names.tsv",
                                 "tree_exclusions.tsv", "tree/tips.tsv", "tree/tree.treefile",
                                 "multilocus/species_on_tree.tsv", "multilocus/concat.treefile")
                       if (DATA / f).exists()},
        hidden_tips=hidden,
        identity_options=dict(count_boundary_substitutions=IDENTITY_PARAMS.count_boundary_substitutions),
        set_a=len(set_a), set_b=len(set_b), seed=SEED, alignment_columns=len(cols),
        mptp_minbr=minbr_cache.get("minbr"), mptp_reference_species=len(bg),
        mptp_mode=minbr_cache.get("mode", "multi"), mptp_mode_scores=minbr_cache.get("mode_scores"),
        far_pendant_threshold=FAR_PENDANT, cumulative_lwr=CUM_LWR,
        calibration=dict(CAL) or "none (identity shown, not used)",
        placement_model=(f"{placement_model}" + (f" (from the tree's {tree_model})" if not G.placement_model else "")
                         + ", parameters re-estimated by RAxML-NG --evaluate on the reference tree"),
        asap=asap_note,
        programs=dict(
            MAFFT=first_line([B("mafft"), "--version"]),
            trimAl=first_line([B("trimal"), "--version"]),
            RAxML_NG=first_line([B("raxml-ng"), "--version"]),
            EPA_ng=first_line([B("epa-ng"), "--version"]),
            gappa=first_line([B("gappa"), "--version"]),
            mPTP=first_line(["mptp", "--version"]).split(",")[0],
        ),
    )
    (out / "run_info.json").write_text(json.dumps(info, indent=2) + "\n")
    if base_asap:
        ag = defaultdict(list)
        for t, g in base_asap[1].items():
            ag[g].append(t)
        write_tsv(out / "asap_reference_groups.tsv",
                  [dict(group=i + 1, size=len(m), members=describe(m, tipinfo, limit=6), tips=",".join(sorted(m)))
                   for i, (g, m) in enumerate(sorted(ag.items(), key=lambda kv: (-len(kv[1]), sorted(kv[1]))))],
                  ["group", "size", "members", "tips"])
    log.close()
    # keep only the commands in run.log (program chatter stays in work/), with paths made relative
    cmds = [l.replace(str(out) + "/", "placement/").replace(str(ROOT) + "/", "")
            for l in open(out / "run.log") if l.startswith("$ ")]
    (out / "run.log").write_text("".join(cmds))
    if not os.environ.get("KEEP_WORK"):
        shutil.rmtree(work)
    print(json.dumps(info, indent=2))


if __name__ == "__main__":
    main()
