import sys
def rd(p):
    d, k = {}, None
    for l in open(p):
        l = l.strip()
        if l.startswith(">"): k = l[1:].split("|")[0]; d[k] = ""
        elif k: d[k] += l.upper()
    return d
w = sys.argv[1]
a, b, c = rd(f"{w}/itsx.ITS1.full_and_partial.fasta"), rd(f"{w}/itsx.5_8S.full_and_partial.fasta"), rd(f"{w}/itsx.ITS2.full_and_partial.fasta")
n = 0
with open(f"{w}/its_region.fasta", "w") as f:
    for k in a:
        if k in b and k in c and len(a[k]) >= 100 and len(c[k]) >= 100:
            f.write(f">{k}\n{a[k]}{b[k]}{c[k]}\n"); n += 1
        else:
            print("dropped", k, len(a.get(k, "")), len(b.get(k, "")), len(c.get(k, "")))
print("kept", n)
