"""Move the VA01 group (query + 3 Quebec records) in the ML tree to the stem of a target group, as a starting tree."""
import sys, re
exec(open('/home/user/camtree/summarize.py').read().split("root = parse()")[0].replace("sys.argv[1]", "'ml.treefile'").replace("sys.argv[2]", "'../data/input_meta.tsv'"))
root = parse()
def tips(n): return [n["name"]] if not n["ch"] else [t for c in n["ch"] for t in tips(c)]
V = {"QUERY_iNat375587948", "PP831658.1", "PZ847736.1", "PZ847180.1"}
def find(n, S):
    if set(tips(n)) == S: return n
    for c in n["ch"]:
        r = find(c, S)
        if r: return r
def prune(n, target):
    for c in list(n["ch"]):
        if c is target: n["ch"].remove(c); return True
        if prune(c, target): return True
vnode = find(root, V); prune(root, vnode)
def collapse(n):
    for c in n["ch"]: collapse(c)
    n["ch"] = [g for c in n["ch"] for g in ([c] if c["ch"] or c["name"] else [])]
    if len(n["ch"]) == 1 and n is not root:
        only = n["ch"][0]; n.clear(); n.update(only)
collapse(root)
S = set(sys.argv[2].split(","))
def mrca(n):
    for c in n["ch"]:
        if S <= set(tips(c)): return mrca(c)
    return n
m = mrca(root)
old = dict(m); m.clear(); m.update({"ch": [old, vnode], "name": "", "sup": ""})
def nw(n): return n["name"] if not n["ch"] else "(" + ",".join(nw(c) for c in n["ch"]) + ")"
open(sys.argv[1], "w").write(nw(root) + ";\n")
allt = tips(root)
grp = set(tips(old)) | V
open(sys.argv[1].replace("start_", "con2_"), "w").write("((" + ",".join(sorted(grp)) + ")," + ",".join(t for t in allt if t not in grp) + ");\n")
print(sys.argv[1], "target clade size", len(tips(old)), sorted({meta[t]['name'].split()[0] for t in tips(old)}))
