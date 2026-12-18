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

Rules 0.17.0 (Donn Bialik, 18 Dec 2026, Umbelopsis iNat 416486756: "Shouldn't things be arranged in such a way to
communicate closest relative?"): the excerpt drew the sequence on EPA-ng's single best spot (40% of the weight,
beside a record 2 substitutions away), with an unsupported branch to U. satunensis (about 40 differences away)
as its nearest neighbour, while the 13 records identical to it sat one fork off. Now:
  * a sequence identical (by adjusted identity) to references is drawn with them, its "=" lines under it; the
    caption says so and gives EPA-ng's best spot;
  * branches with UFBoot < 70 are merged into the fork above them, so nothing looks closer than the tree search
    supports (the query's own fork, made by EPA-ng, is kept);
  * every record carries its adjusted differences from the sequence ("· 3 diffs", the count behind the
    identity figures), records at a fork are listed closest first, and folded groups give their range.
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
COLLAPSE_BELOW = 70.0       # rules 0.17.0: branches with less UFBoot support are merged into the fork above
MAX_KIDS = 10               # rules 0.17.0: at one fork, branches past this many (farthest first) are folded
PARTIAL_COVER = 0.8         # below this share of the sequence covered, the overlap is given with the count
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


def _supports(ref_text: str, queries: set, present: set | None = None) -> dict:
    """Reference clade (frozenset of tips) -> UFBoot, from the reference tree. present: the tips of the drawn tree;
    a reference left out of placement (--hide, e.g. the submitted record itself) is dropped from every clade, a
    clade then keeping the support of the largest reference clade that reduces to it."""
    out, size = {}, {}
    root = parse(ref_text)
    stack = [root]
    while stack:
        n = stack.pop()
        if n.children:
            s = _ufboot(n.label)
            if s is not None:
                tips = [t for t in n.tips() if t not in queries]
                k = frozenset(t for t in tips if present is None or t in present)
                if len(k) >= 2 and len(tips) > size.get(k, 0):
                    out[k], size[k] = s, len(tips)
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


def _collapse_unsupported(n: N, sup: dict, refs, keep: set) -> int:
    """Merge into its parent every internal branch whose reference clade has UFBoot below COLLAPSE_BELOW (either
    side of the root, as the reference tree may be rooted elsewhere). Branches of unknown support and those in
    keep (the query's own fork) stay. Returns how many were merged."""
    every = frozenset(refs(n))
    merged = 0

    def support(c: N):
        k = frozenset(refs(c))
        s = sup.get(k)
        return s if s is not None else sup.get(every - k)

    def walk(m: N):
        nonlocal merged
        for c in list(m.children):
            walk(c)
        new = []
        for c in m.children:
            if c.children and id(c) not in keep:
                s = support(c)
                if s is not None and s < COLLAPSE_BELOW:
                    for g in c.children:
                        g.parent = m
                        new.append(g)
                    merged += 1
                    continue
            new.append(c)
        m.children = new
    walk(n)
    return merged


def _splice(n: N) -> None:
    """Remove a fork left with one child, joining the child to the fork's parent."""
    if n.parent is not None and len(n.children) == 1:
        c = n.children[0]
        p = n.parent
        c.parent = p
        c.length += n.length
        p.children[p.children.index(n)] = c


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


def diff_text(d) -> str:
    """' · 3 diffs' for (edits, overlap, covered share); '' when unknown."""
    if not d:
        return ""
    e, ov, cov = d[:3]
    t = f" · {e} diff" + ("" if e == 1 else "s")
    return t + (f" over {ov} bp" if cov < PARTIAL_COVER else "")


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
         queries: set | None = None, query_seq: str = "") -> dict:
    """The excerpt for one query tip. info: tip -> {name, seq_id, provenance, role}; seqs: tip -> sequence
    (for '='); query_seq: the submitted sequence as identity was scored (for differences and for drawing it with
    the records identical to it; without it the excerpt is drawn as before 0.17.0). Returns {text, tips,
    clade_refs, whole_tree_refs, moved_from, identical_refs, collapsed}."""
    queries = set(queries or ()) | {query}
    root = parse(grafted_text)
    sup = _supports(ref_text, queries, set(root.tips()))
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
    collapsed = _collapse_unsupported(root, sup, refs, {id(graft)})
    q = _leaf(root, query)
    # Rules 0.17.0: adjusted differences from the query to every reference with a sequence; a query identical to
    # references is drawn with them rather than on EPA-ng's best spot.
    diffs = {}
    if query_seq:
        p = IdentityParams()
        for t in refs(root):
            if seqs.get(t):
                r = align_and_score(query_seq, seqs[t], p)
                diffs[t] = (r.edits, r.overlap, r.coverage_a, r.identity)
    same = {t for t, d in diffs.items() if d[3] >= 0.99999 and (info.get(t) or {}).get("role", "ingroup") == "ingroup"}
    moved_from = None
    if same:
        # EPA-ng's fork for the query has no support of its own: take the query off it and draw it at the fork
        # holding most of the records identical to it (the type among them, if a tie), its '=' lines under it.
        beside = [c for c in q.parent.children if c is not q]
        if not any(not c.children and c.name in same for c in beside):
            moved_from = [t for c in beside for t in c.tips() if t not in queries]
        old = q.parent
        old.children.remove(q)
        if len(old.children) == 1:
            if old.parent is None:          # the query hung off the root: its sister becomes the root
                root = old.children[0]
                root.parent = None
            else:
                _splice(old)
        graft = None
        forks = {}
        stack = [root]
        # a fork holding nothing but identical records counts with (and is opened into) the fork above it
        pure = lambda c: bool(c.children) and all(t in same for t in c.tips())
        while stack:
            n = stack.pop()
            k = [t for c in n.children if (not c.children and c.name in same) or pure(c)
                 for t in (c.tips() if c.children else [c.name])]
            if k:
                forks[id(n)] = (n, len(k), any(documented(info, t) for t in k))
            stack += n.children
        dest = max(forks.values(), key=lambda v: (v[1], v[2]))[0]
        for c in [c for c in dest.children if pure(c)]:
            i = dest.children.index(c)
            leaves = [_leaf(c, t) for t in c.tips()]
            for lf in leaves:
                lf.parent = dest
            dest.children[i:i + 1] = leaves
        q.parent = dest
        dest.children.append(q)
    d0 = lambda t: diffs[t][0] if t in diffs else 10 ** 9
    near = lambda n: min((d0(t) for t in refs(n)), default=10 ** 9)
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
    # Rules 0.17.0: merging unsupported branches makes wide forks, so the next fork up can be over the cap while
    # no documented neighbour is in view (Pluteus 'plautus-PNW09'). Take that one fork anyway: its far branches
    # fold into one line that names the closest documented species (MAX_KIDS).
    if (diffs and clade.parent is not None
            and (len(others(clade)) < NEIGHBOUR_NAMES or len(anchored(clade)) < need)):
        clade = clade.parent
    path = set()
    n = q
    while n is not None:
        path.add(id(n))
        n = n.parent

    shown = []

    def _range(tips) -> str:
        ds = sorted(diffs[t][0] for t in tips if t in diffs)
        if not ds:
            return ""
        return f" · {ds[0]} diffs" if ds[0] == ds[-1] else f" · {ds[0]}–{ds[-1]} diffs"

    def _anchors(tips) -> str:
        """'; closest documented: Sp a (9 diffs), Sp b (13)' for a folded line, so the documented species it hides
        stay named (rules 0.16.0 asks for one in view)."""
        best = {}
        for t in sorted((t for t in tips if documented(info, t) and t in diffs), key=lambda t: (d0(t), t)):
            best.setdefault(species_of(info, t), d0(t))
        if not best:
            return ""
        items = list(best.items())[:3]
        return "; closest documented: " + ", ".join(
            f"{k} ({v} diff{'' if v == 1 else 's'})" if i == 0 else f"{k} ({v})" for i, (k, v) in enumerate(items))

    def block(n: N, depth: int, away: int = 0):
        """lines (each a list of segments, the first being the leaf's dash run) and the anchor index."""
        if not n.children:
            if n.name == query:
                return [["LEAF", depth, f"◀ {query_text}"]], 0
            shown.append(n.name)
            return [["LEAF", depth, tip_text(n.name, info) + diff_text(diffs.get(n.name))]], 0
        one_name = len({species_of(info, t) or t for t in n.tips()}) == 1
        if id(n) not in path and len(n.tips()) > FOLD_OVER and (away >= 2 or one_name):
            names = Counter((info.get(t) or {}).get("name") or t for t in n.tips())
            s = ", ".join(f"{k} ({v})" if v > 1 else k for k, v in names.most_common(3))
            more = len(names) - 3
            shown.extend(n.tips())
            return [["LEAF", depth, f"▸ {len(n.tips())} records: {s}" + (f" and {more} more names" if more > 0 else "")
                     + _range(n.tips())]], 0
        kids = n.children
        leaves = [c for c in kids if not c.children and c.name != query]
        merged, eq = [], {}
        if any(not c.children and c.name == query for c in kids):     # records identical to the query go under it
            rank = lambda t: 0 if (info.get(t) or {}).get("provenance") in ("type", "type_material") else (
                1 if documented(info, t) else 2)
            eq[query] = sorted((c.name for c in leaves if c.name in same), key=lambda t: (d0(t), rank(t), t))
            leaves = [c for c in leaves if c.name not in same]
        for c in leaves:                   # identical sister records on one line, joined by '='
            for m in merged:
                if _identical(seqs.get(m.name, ""), seqs.get(c.name, "")):
                    eq.setdefault(m.name, []).append(c.name)
                    break
            else:
                merged.append(c)
        kids = [c for c in kids if c.children or c.name == query or c in merged]
        # closest records first (rules 0.17.0), then smaller groups; the branch holding the query leads
        closest = lambda c: min([d0(t) for t in eq.get(c.name, [])] + [near(c)]) if not c.children else near(c)
        kids.sort(key=lambda c: (id(c) not in path, closest(c), len(c.tips())))
        if any(id(c) in path for c in kids):
            onpath = next(c for c in kids if id(c) in path)
            kids = [onpath] + [c for c in kids if c is not onpath]
        if len(kids) > MAX_KIDS:           # a wide fork: the farthest branches go on one line
            cut = kids[MAX_KIDS - 1:]
            tips = [t for c in cut for t in ([c.name] + eq.get(c.name, []) if not c.children else c.tips())]
            names = Counter((info.get(t) or {}).get("name") or t for t in tips)
            s = ", ".join(f"{k} ({v})" if v > 1 else k for k, v in names.most_common(3))
            more = len(names) - 3
            fold = N()
            fold.name = "\0fold"
            kids = [c for c in kids if c not in cut] + [fold]
            folded_line = ["LEAF", depth + 1, f"▸ {len(tips)} more records: {s}"
                           + (f" and {more} more names" if more > 0 else "") + _range(tips) + _anchors(tips)]
            shown.extend(tips)
        blocks = []
        for c in kids:
            if c.name == "\0fold":
                blocks.append(([folded_line], 0))
                continue
            b, a = block(c, depth + 1, 0 if id(c) in path else away + 1)
            for t in eq.get(c.name, []):
                shown.append(t)
                b.append(["EQ", depth + 1, "= " + tip_text(t, info) + diff_text(diffs.get(t))])
            blocks.append((b, a))
        if len(blocks) == 1:               # a fork left with one line (its records were all '='): no fork drawn
            b, a = blocks[0]
            return [[ln[0], ln[1] - 1] + ln[2:] for ln in b], a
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
                clade_refs=len(refs(clade)), whole_tree_refs=len(refs(root)), moved_from=moved_from,
                identical_refs=len(same), collapsed=collapsed, differences=bool(diffs))


def caption(*, tree_kind: str, placement_weight: float | None, rooted_on: str, rules: str,
            identical_weight: float | None = None, identical_refs: int | None = None,
            moved_from: str | None = None, drawn_with: int | None = None, differences: bool = False) -> str:
    """moved_from: where EPA-ng's best spot was, when the sequence is drawn with the drawn_with references
    identical to it instead (rules 0.17.0); differences: the records carry their differences from the sequence."""
    w = f"{placement_weight:.0%}" if placement_weight is not None else "?"
    if identical_weight is not None and identical_refs:
        w += (f" on the best spot, {identical_weight:.0%} next to the {identical_refs} references with identical ITS"
              if identical_refs > 1 else f" on the best spot, {identical_weight:.0%} touching the nearest reference")
    where = ""
    if moved_from and drawn_with:
        where = (f"the sequence is drawn with the {drawn_with} reference{'s' if drawn_with > 1 else ''} identical to it "
                 f"(EPA-ng's single best spot was {moved_from}); ")
    diff = ("\"diffs\" = adjusted differences from the sequence, as in the identity figures, closest listed first; "
            if differences else "")
    return (f"ITS ML tree excerpt ({tree_kind}; IQ-TREE, 1,000 UFBoot; rooted on {rooted_on}); "
            f"the sequence was added by EPA-ng after the tree search (placement weight {w}), so its own branch "
            f"has no bootstrap value; {where}support shown where UFBoot ≥ 70, branches below 70 merged into one "
            f"fork; {diff}\"=\" identical where they overlap, "
            f"ambiguity codes compatible; ▸ folds a group away from the sequence; not to scale. Rules {rules}.")
