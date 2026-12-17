"""Tree excerpt: the part of the tree around a placed sequence, drawn in text (rules 0.6.0).

The same idea as the excerpt Synnemata (Harte Singer and Joshua Walker) posts with its automatic
identifications on iNaturalist: a reader can see where the sequence sits, which records sit with it, and how
well supported each branch is, without opening a tree viewer. Our excerpt is drawn independently from the
tool's own files:

  * the tree is the reference tree with the query grafted in by EPA-ng (setA_grafted.newick); the query is
    not part of the tree search, so the branch that joins it carries no bootstrap value: its placement weight
    is given in the caption instead;
  * support at each branch is the reference tree's UFBoot (IQ-TREE, 1,000 replicates), shown when >= 70;
    branches of (near) zero length are drawn as one fork, since the tree search could not order them;
  * the excerpt is the smallest clade round the query holding at least 6 references, plus one level more if
    that adds no more than 6, then on up the tree until it also holds 2 other species (rules 0.15.0; at most
    200 references) and at least 1 of them is a documented species (rules 0.16.0); groups away from the query with more than 3 records, or more than 3 records of one
    species, are folded into one line;
  * "=" joins records that are identical where they overlap (ambiguity codes compatible), by adjusted identity;
  * the tree is rooted on its outgroup (curated genera) and the drawing is not to scale.
"""
from __future__ import annotations

import re
from collections import Counter

from .identity import IdentityParams, align_and_score
from .provenance import Provenance, counts_as_support

MIN_REFS = 6
MORE_REFS = 6
NEIGHBOUR_NAMES = 2     # rules 0.15.0: climb until the excerpt shows this many species besides the query's own
NEIGHBOUR_MAX_REFS = 200    # ... but never past a clade this big (folding keeps the drawing short)
NEIGHBOUR_DOCUMENTED = 1    # rules 0.16.0: ... and until at least this many of them are documented species
FOLD_OVER = 3
SHOW_SUPPORT = 70.0
ZERO = 2e-6
PROV_TAG = {"type": "type", "type_material": "type", "published": "published",
            "expert_vouchered": "expert", "specialist_unvouchered": "expert",
            "expert_unvouchered": "expert"}


class N:
    __slots__ = ("name", "length", "label", "children", "parent")

    def __init__(self):
        self.name, self.length, self.label, self.children, self.parent = "", 0.0, "", [], None

    def tips(self):
        if not self.children:
            return [self.name]
        return [t for c in self.children for t in c.tips()]


def parse(text: str) -> N:
    text = re.sub(r"\[[^\]]*\]", "", text).strip().rstrip(";")
    pos = 0

    def node():
        nonlocal pos
        n = N()
        if text[pos] == "(":
            pos += 1
            while True:
                c = node()
                c.parent = n
                n.children.append(c)
                ch = text[pos]
                pos += 1
                if ch == ")":
                    break
        m = re.match(r"([^:,(){};]*)(?::([0-9.eE+-]+))?(?:\{\d+\})?", text[pos:])
        pos += m.end()
        if n.children:
            n.label = m.group(1)
        else:
            n.name = m.group(1)
        n.length = float(m.group(2)) if m.group(2) else 0.0
        return n
    return node()


def _ufboot(label: str) -> float | None:
    """IQ-TREE writes 'SH-aLRT/UFBoot'; a single number is taken as UFBoot."""
    if not label:
        return None
    try:
        return float(label.split("/")[-1])
    except ValueError:
        return None


def _supports(ref_text: str, queries: set) -> dict:
    """Reference clade (frozenset of tips) -> UFBoot, from the reference tree."""
    out = {}
    root = parse(ref_text)
    stack = [root]
    while stack:
        n = stack.pop()
        if n.children:
            s = _ufboot(n.label)
            if s is not None:
                out[frozenset(t for t in n.tips() if t not in queries)] = s
            stack += n.children
    return out


def _collapse_zero(n: N) -> None:
    for c in list(n.children):
        _collapse_zero(c)
    new = []
    for c in n.children:
        if c.children and c.length <= ZERO:
            for g in c.children:
                g.parent = n
                new.append(g)
        else:
            new.append(c)
    n.children = new


def _leaf(root: N, name: str) -> N:
    stack = [root]
    while stack:
        n = stack.pop()
        if not n.children and n.name == name:
            return n
        stack += n.children
    raise KeyError(name)


def _identical(a: str, b: str) -> bool:
    if not a or not b:
        return False
    r = align_and_score(a, b, IdentityParams())
    return r.identity >= 0.99999


def tip_text(tip: str, info: dict) -> str:
    i = info.get(tip) or {}
    name = i.get("name") or tip
    sid = i.get("seq_id") or tip
    if sid.startswith("inat:") or tip.startswith("inat_"):
        num = re.search(r"(\d+)", sid if sid.startswith("inat:") else tip).group(1)
        src = f"iNat {num}"
    else:
        src = sid.split(":", 1)[-1]
    tag = PROV_TAG.get(i.get("provenance", ""), "")
    role = " (outgroup)" if i.get("role") == "outgroup" else ""
    return f"{name} · {src}" + (f" [{tag}]" if tag else "") + role


def species_of(info: dict, tip: str) -> str:
    """The species a record is filed under, for choosing and folding the excerpt: genus and epithet (a variety or
    form counts with its species), or a quoted provisional name; "" for a genus alone or an uncoded sp."""
    nm = ((info.get(tip) or {}).get("name") or "").strip()
    m = re.match(r"(\S+ sp\. '[^']+')", nm)
    if m:
        return m.group(1)
    w = nm.split()
    if len(w) < 2 or w[1] in ("sp.", "cf.", "aff.", "sp"):
        return ""
    return " ".join(w[:2])


def documented(info: dict, tip: str) -> bool:
    """A record of a described species whose name has independent evidence (type, publication, expert), in the
    group being judged: the kind of record that can anchor a name."""
    i = info.get(tip) or {}
    nm = species_of(info, tip)
    if not nm or "'" in nm or i.get("role", "ingroup") != "ingroup":
        return False
    try:
        return counts_as_support(Provenance(i.get("provenance", "unknown")))
    except ValueError:
        return False


def draw(grafted_text: str, ref_text: str, query: str, info: dict, seqs: dict, query_text: str,
         queries: set | None = None) -> dict:
    """The excerpt for one query tip. info: tip -> {name, seq_id, provenance, role}; seqs: tip -> sequence
    (for '='). Returns {text, tips, root_refs}."""
    queries = set(queries or ()) | {query}
    sup = _supports(ref_text, queries)
    root = parse(grafted_text)
    for q in queries - {query}:            # other queries of the job are not part of this excerpt
        try:
            leaf = _leaf(root, q)
        except KeyError:
            continue
        p = leaf.parent
        p.children.remove(leaf)
    graft = _leaf(root, query).parent        # the fork EPA-ng made for the query: no bootstrap value of its own
    _collapse_zero(root)
    refs = lambda n: [t for t in n.tips() if t not in queries]
    q = _leaf(root, query)
    clade = q.parent
    while clade.parent is not None and len(refs(clade)) < MIN_REFS:
        clade = clade.parent
    if clade.parent is not None and len(refs(clade.parent)) - len(refs(clade)) <= MORE_REFS:
        clade = clade.parent
    # Rules 0.15.0 (Donn Bialik, 16 Dec 2026: "I like seeing a bit more of the neighboring taxa"): inside a big
    # species (iNat 395630179: 49 Lactarius cinereus) the smallest clade held only that species, so no sister was
    # shown. Climb until the excerpt holds NEIGHBOUR_NAMES species besides the query's own, folding groups of one name.
    own = Counter(n for n in (species_of(info, t) for t in refs(clade)) if n).most_common(1)
    own = own[0][0] if own else ""
    others = lambda n: {x for x in (species_of(info, t) for t in refs(n)) if x and x != own}
    # Rules 0.16.0 (Donn Bialik, 17 Dec 2026: "got bogged down with the provisionals and failed to include closest
    # anchored type species"): in Pluteus 'plautus-PNW09' the two other names shown were undocumented records
    # (KF306033 'plautus', KF306034 'romellii'), so no species anchored by a type, publication or expert was in
    # view. Keep climbing until at least NEIGHBOUR_DOCUMENTED of the other species shown is a documented one.
    # (A tree with no other documented species, as some on-the-fly trees, keeps the 0.15.0 rule.)
    anchored = lambda n: {species_of(info, t) for t in refs(n) if documented(info, t)} - {own, ""}
    need = NEIGHBOUR_DOCUMENTED if len(anchored(root)) >= NEIGHBOUR_DOCUMENTED else 0
    while (clade.parent is not None
           and (len(others(clade)) < NEIGHBOUR_NAMES or len(anchored(clade)) < need)
           and len(refs(clade.parent)) <= NEIGHBOUR_MAX_REFS):
        clade = clade.parent
    path = set()
    n = q
    while n is not None:
        path.add(id(n))
        n = n.parent

    shown = []

    def block(n: N, depth: int, away: int = 0):
        """lines (each a list of segments, the first being the leaf's dash run) and the anchor index."""
        if not n.children:
            if n.name == query:
                return [["LEAF", depth, f"◀ {query_text}"]], 0
            shown.append(n.name)
            return [["LEAF", depth, tip_text(n.name, info)]], 0
        one_name = len({species_of(info, t) or t for t in n.tips()}) == 1
        if id(n) not in path and len(n.tips()) > FOLD_OVER and (away >= 2 or one_name):
            names = Counter((info.get(t) or {}).get("name") or t for t in n.tips())
            s = ", ".join(f"{k} ({v})" if v > 1 else k for k, v in names.most_common(3))
            more = len(names) - 3
            shown.extend(n.tips())
            return [["LEAF", depth, f"▸ {len(n.tips())} records: {s}" + (f" and {more} more names" if more > 0 else "")]], 0
        kids = n.children
        leaves = [c for c in kids if not c.children and c.name != query]
        merged, eq = [], {}
        for c in leaves:                   # identical sister records on one line, joined by '='
            for m in merged:
                if _identical(seqs.get(m.name, ""), seqs.get(c.name, "")):
                    eq.setdefault(m.name, []).append(c.name)
                    break
            else:
                merged.append(c)
        kids = [c for c in kids if c.children or c.name == query or c in merged]
        kids.sort(key=lambda c: (id(c) not in path, len(c.tips())))
        if any(id(c) in path for c in kids):
            onpath = next(c for c in kids if id(c) in path)
            kids = [onpath] + [c for c in kids if c is not onpath]
        blocks = []
        for c in kids:
            b, a = block(c, depth + 1, 0 if id(c) in path else away + 1)
            for t in eq.get(c.name, []):
                shown.append(t)
                b.append(["EQ", depth + 1, "= " + tip_text(t, info)])
            blocks.append((b, a))
        top = blocks[: (len(blocks) + 1) // 2]
        bot = blocks[(len(blocks) + 1) // 2:]
        lines, anchors = [], []
        for b, a in top:
            anchors.append(len(lines) + a)
            lines += b
        j = len(lines)
        s = None if n is graft else sup.get(frozenset(refs(n)))
        lines.append(["JOIN", depth, f"┤ {s:.0f}" if s is not None and s >= SHOW_SUPPORT else "┤"])
        for b, a in bot:
            anchors.append(len(lines) + a)
            lines += b
        lo, hi = min(anchors + [j]), max(anchors + [j])
        out = []
        for i, ln in enumerate(lines):
            if i == j:
                out.append(ln)
                continue
            if i in anchors:
                c0 = "┌" if i == lo else ("└" if i == hi else "├")
                c1 = "─"
            else:
                c0 = "│" if lo < i < hi else " "
                c1 = " "
            out.append([ln[0], ln[1], ln[2], c0 + c1] + ln[3:])
        return out, j

    lines, _ = block(clade, 0)
    maxd = max(l[1] for l in lines if l[0] == "LEAF")
    text = []
    for i, l in enumerate(lines):
        kind, depth, body, *pre = l
        prefix = "".join(pre)
        if kind == "LEAF":
            body = "─" * (2 * (maxd - depth) + 2) + " " + body
        elif kind == "EQ":
            body = " " * (2 * (maxd - depth) + 3) + body
        lead = "─" if kind == "JOIN" and not pre else " "
        text.append(lead + prefix + body)
    return dict(text="\n".join(t.rstrip() for t in text), tips=shown,
                clade_refs=len(refs(clade)), whole_tree_refs=len(refs(root)))


def caption(*, tree_kind: str, placement_weight: float | None, rooted_on: str, rules: str,
            identical_weight: float | None = None, identical_refs: int | None = None) -> str:
    w = f"{placement_weight:.0%}" if placement_weight is not None else "?"
    if identical_weight is not None and identical_refs:
        w += (f" on the best spot, {identical_weight:.0%} next to the {identical_refs} references with identical ITS"
              if identical_refs > 1 else f" on the best spot, {identical_weight:.0%} touching the nearest reference")
    return (f"ITS ML tree excerpt ({tree_kind}; IQ-TREE, 1,000 UFBoot; rooted on {rooted_on}); "
            f"the sequence was added by EPA-ng after the tree search (placement weight {w}), so its own branch "
            f"has no bootstrap value; support shown where UFBoot ≥ 70; \"=\" identical where they overlap, "
            f"ambiguity codes compatible; ▸ folds a group away from the sequence; not to scale. Rules {rules}.")
