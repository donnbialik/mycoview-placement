import sys
import os
D=os.environ.get('WORK', '.')
def read(p):
    d={};k=None
    for l in open(p):
        l=l.strip()
        if l.startswith('>'): k=l[1:]; d[k]=''
        elif k: d[k]+=l
    return d
its=read(f'{D}/its.aln.gb'); lsu=read(f'{D}/lsu.aln.gb')
its={k:v.replace(' ','') for k,v in its.items()}; lsu={k:v.replace(' ','') for k,v in lsu.items()}
li=len(next(iter(its.values()))); ll=len(next(iter(lsu.values())))
names=[l.split('\t')[1] for l in open(f'{D}/rows.tsv')][1:]
with open(f'{D}/concat.phy','w') as f:
    f.write(f'{len(names)} {li+ll}\n')
    for n in names: f.write(f"{n} {its.get(n,'-'*li)}{lsu.get(n,'-'*ll)}\n")
open(f'{D}/partitions.nex','w').write(f"#nexus\nbegin sets;\n  charset ITS = 1-{li};\n  charset LSU = {li+1}-{li+ll};\nend;\n")
print(li,ll,len(names))
