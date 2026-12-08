import csv, re, sys, json
import os
D=os.environ.get('WORK', '.')
seq={l.split('\t')[0].split('.')[0]:(l.split('\t')[0],l.split('\t')[1],l.split('\t')[2].strip()) for l in open(f'{D}/seqs.tsv')}
pos={}
for l in open(f'{D}/itsx.positions.txt'):
    p=l.rstrip('\n').split('\t'); acc=p[0].split('.')[0]
    d={}
    for f in p[2:7]:
        k,v=f.split(': ',1); m=re.match(r'(\d+)-(\d+)',v)
        if m: d[k.strip()]=(int(m.group(1)),int(m.group(2)))
    pos[acc]=d
def parts(acc):
    full,org,s=seq[acc]; d=pos.get(acc,{})
    its=lsu=None
    keys=[k for k in ('ITS1','5.8S','ITS2') if k in d]
    if keys:
        a=min(d[k][0] for k in keys); b=max(d[k][1] for k in keys)
        # ITSx sometimes misses the LSU start and runs ITS2 to the end of the record (e.g. JQ657793).
        # Cut at the conserved LSU start motif GACCTCAAATC (LSU begins 3 bases before it, as ITSx calls it in
        # EU883594 and U66434) when it lies after the 5.8S.
        if 'LSU' not in d and 'ITS2' in d and '5.8S' in d:
            m=s.upper().find('GACCTCAAATC', d['5.8S'][1])
            if m>0 and m-3<b: b=m-3
        its=s[a-1:b]
        if len(s)-b>=100: lsu=s[b:]
    else:
        lsu=s
    return its,lsu
rows=list(csv.DictReader(open(os.environ.get('TABLE', 'table1_as_transcribed.tsv')),delimiter='\t'))
out=[];notes=[]
for i,r in enumerate(rows):
    a_its=r['ITS (Sequence ID)'].strip().replace('GSU66434','U66434').replace('NR_','NR_')
    a_lsu=r['LSU (Sequence ID)'].strip().replace('GSU66434','U66434')
    its=lsu=None; src_i=src_l=''
    for a,col in ((a_its,'ITS'),(a_lsu,'LSU')):
        if not a: continue
        pi,pl=parts(a)
        if pi and not its: its,src_i=pi,a
        if pl and not lsu: lsu,src_l=pl,a
        if col=='ITS' and not pi: notes.append(f"{r['Species']} {r['Specimen voucher']}: {a} listed as ITS but holds no ITS (LSU only)")
        if col=='LSU' and not pl: notes.append(f"{r['Species']} {r['Specimen voucher']}: {a} listed as LSU but holds no LSU (ITS only)")
    sp=re.sub(r'[^A-Za-z0-9]+','_',r['Species'].split('(')[0].replace('“','').replace('”','')).strip('_')
    v=re.sub(r'[^A-Za-z0-9]+','_',r['Specimen voucher'] or 'novoucher').strip('_')[:25]
    name=f"{sp}__{v}__{(src_i or src_l)}"
    out.append(dict(row=i+1,name=name,species=r['Species'],voucher=r['Specimen voucher'],its_acc=src_i,lsu_acc=src_l,its_len=len(its or ''),lsu_len=len(lsu or ''),its=its or '',lsu=lsu or ''))
names=[o['name'] for o in out]; assert len(set(names))==len(names)
with open(f'{D}/its.fasta','w') as f:
    for o in out:
        if o['its']: f.write(f">{o['name']}\n{o['its']}\n")
with open(f'{D}/lsu.fasta','w') as f:
    for o in out:
        if o['lsu']: f.write(f">{o['name']}\n{o['lsu']}\n")
with open(f'{D}/rows.tsv','w') as f:
    k=['row','name','species','voucher','its_acc','lsu_acc','its_len','lsu_len']
    f.write('\t'.join(k)+'\n')
    for o in out: f.write('\t'.join(str(o[x]) for x in k)+'\n')
both=sum(1 for o in out if o['its'] and o['lsu']); io=sum(1 for o in out if o['its'] and not o['lsu']); lo=sum(1 for o in out if o['lsu'] and not o['its'])
print('rows',len(out),'both',both,'ITS only',io,'LSU only',lo)
print('\n'.join(notes))
