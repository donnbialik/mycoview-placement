"""Clades around the query in the IQ-TREE ML tree: support (SH-aLRT/UFBoot) and the names they hold."""
import csv, re, sys
from collections import Counter
tree, meta = open(sys.argv[1]).read().strip(), {r["id"]: r for r in csv.DictReader(open(sys.argv[2]), delimiter="\t")}
pos = 0
def parse():
    global pos
    node = {"ch": [], "name": "", "sup": ""}
    if tree[pos] == "(":
        pos += 1
        while True:
            node["ch"].append(parse())
            if tree[pos] == ",": pos += 1; continue
            if tree[pos] == ")": pos += 1; break
    m = re.match(r"[^:,();]*", tree[pos:]); lab = m.group(0); pos += len(lab)
    if node["ch"]: node["sup"] = lab
    else: node["name"] = lab
    if pos < len(tree) and tree[pos] == ":":
        m = re.match(r":[0-9.eE-]+", tree[pos:]); pos += len(m.group(0))
    return node
root = parse()
def tips(n): return [n["name"]] if not n["ch"] else [t for c in n["ch"] for t in tips(c)]
def path(n, q, acc):
    if not n["ch"]: return acc + [n] if n["name"] == q else None
    for c in n["ch"]:
        p = path(c, q, acc + [n])
        if p: return p
Q = "QUERY_iNat375587948"
p = path(root, Q, [])
def label(t):
    m = meta.get(t, {}); nm = m.get("name", t)
    return nm + (" [type]" if m.get("type") == "yes" else "")
for depth, n in enumerate(reversed(p[:-1])):
    ts = [t for t in tips(n) if t != Q]
    g = Counter(label(t).split()[0] for t in ts)
    sp = Counter(label(t) for t in ts)
    print(f"--- clade {depth+1} above the query: support {n['sup'] or '-'}; {len(ts)} records; genera {dict(g)}")
    if len(ts) <= 25: print("    ", "; ".join(f"{t} {label(t)}" for t in ts))
    else: print("     names:", dict(sp.most_common(25)))
    if depth >= 7: break
