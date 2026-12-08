"""Write the MrBayes input for the Antonin 2019 rebuild from concat.phy + partitions.nex (in $WORK).
Usage: WORK=<dir> python antonin2019_make_mrbayes.py [ngen]"""
import os, re, sys
D=os.environ.get('WORK','.'); ngen=int(sys.argv[1]) if len(sys.argv)>1 else 20000000
L=open(f'{D}/concat.phy').read().split('\n'); n,c=map(int,L[0].split())
rows=[l.split() for l in L[1:] if l.strip()]
part=open(f'{D}/partitions.nex').read()
its=re.search(r'ITS = (\d+-\d+)',part).group(1); lsu=re.search(r'LSU = (\d+-\d+)',part).group(1)
out=[g for g,_ in rows if g.startswith('Gamundia')][0]
stop='stoprule=yes stopval=0.01' if ngen<=20000000 else 'stoprule=no'
with open(f'{D}/mrbayes_input.nex','w') as f:
    f.write(f"#NEXUS\nbegin data;\n dimensions ntax={n} nchar={c};\n format datatype=dna missing=? gap=-;\n matrix\n")
    for g,s in rows: f.write(f"  {g} {s}\n")
    f.write(f""" ;\nend;\nbegin mrbayes;
 set autoclose=yes nowarn=yes seed=12345 swapseed=12345;
 charset ITS = {its};
 charset LSU = {lsu};
 partition byregion = 2: ITS, LSU;
 set partition = byregion;
 lset applyto=(1) nst=6 rates=invgamma;
 lset applyto=(2) nst=6 rates=invgamma;
 prset applyto=(2) statefreqpr=fixed(equal);
 unlink statefreq=(all) revmat=(all) shape=(all) pinvar=(all);
 prset applyto=(all) ratepr=variable;
 outgroup {out};
 mcmc ngen={ngen} nruns=2 nchains=4 samplefreq=1000 printfreq=10000 diagnfreq=50000 {stop} burninfrac=0.25 filename=antonin2019;
 sumt burninfrac=0.25 contype=allcompat;
 sump burninfrac=0.25;
end;
""")
