"""Compare the rebuilt tree with the clades drawn in Antonin et al. 2019 Fig. 1 (read by eye from the figure).
For each figure clade: is the same group (bipartition) in our unrooted tree, and with what support.
If not, list the taxa that break it (smallest set of tips whose removal makes it a clade is not computed;
we report the smallest clade in our tree that contains the group, and what extra tips it holds)."""
import sys, json, re
sys.path.insert(0,'/tmp/antsrc')
TREE=open(sys.argv[1]).read().strip()
def parse(s):
    i=0; root={"ch":[],"name":None,"label":None,"par":None}; cur=root
    while i<len(s):
        c=s[i]
        if c=='(':
            n={"ch":[],"name":None,"label":None,"par":cur}; cur["ch"].append(n); cur=n; i+=1
        elif c==',':
            p=cur["par"]; n={"ch":[],"name":None,"label":None,"par":p}; p["ch"].append(n); cur=n; i+=1
        elif c==')':
            cur=cur["par"]; i+=1
            m=re.match(r"[^:,();]*", s[i:]).group(0); cur["label"]=m or None; i+=len(m)
        elif c==':':
            m=re.match(r":[0-9.eE+-]+", s[i:]).group(0); i+=len(m)
        elif c==';': break
        else:
            m=re.match(r"[^:,();]+", s[i:]).group(0); cur["name"]=m; i+=len(m)
    return root
root=parse(TREE)
def leaves(n): return [n["name"]] if not n["ch"] else [x for c in n["ch"] for x in leaves(c)]
ALL=frozenset(leaves(root)); splits={}
def walk(n):
    for c in n["ch"]:
        if c["ch"]:
            L=frozenset(leaves(c)); splits[L]=c["label"]; splits[ALL-L]=c["label"]; walk(c)
walk(root)
OUT={'Gamundia','Myxomphalia'}
acc=lambda s:s.split('__')[-1]
def T(*keys):
    """tips whose name starts with any key (genus_species) or whose accession equals a key"""
    return frozenset(x for x in ALL if any(x.startswith(k) or acc(x)==k for k in keys))
CSS=T('Clitocybula_lacerata','Clitocybula_familia','Clitocybula_abundans','Clitocybula_oculus','Clitocybula_aff','LT854018','JF730324','LT854024','EU623637','EU623638')
LEU=T('Clitocybula_lenta','Clitocybula_taniae','Clitocybula_flavo','Clitocybula_sulcata','KR673482')
HYD=T('Hydropus_marg','Hydropus_fulig'); POR=T('Clitocybe_ulmicola','Porotheleum')
TRO=T('Trogia'); GER=T('Gerronema_sp','Gerronema_strombodes','Gerronema_xanth','Gerronema_subcl','Gerronema_nemor','Gerronema_wildp','Clitocybula_atrialba')
MEG=T('Megacollybia'); LIG=T('Clitocybula_lignicola'); MOL=T('Mycena_olida')
LAC=T('Clitocybula_lacerata','Clitocybula_abundans','LT854018')
CORE=CSS|LEU|HYD|POR|TRO|GER|MEG
F=[
 ("Baeospora + Gymnopus","-/62",T('Baeospora','Gymnopus')),
 ("H. trichoderma + H. cf. scabripes + G. viridilucens","0.94/73",T('Hydropus_trich','Hydropus_cf','Gerronema_virid')),
 ("that group + Mycena aurantiidisca","none",T('Hydropus_trich','Hydropus_cf','Gerronema_virid','Mycena_aur')),
 ("that group + hydropoid clade","0.71/87",T('Hydropus_trich','Hydropus_cf','Gerronema_virid','Mycena_aur')|CORE|LIG|MOL),
 ("Hydropoid clade (core + Lignomphalia + M. olida)","none",CORE|LIG|MOL),
 ("Hydropoid core (without Lignomphalia, M. olida)","thick",CORE),
 ("Leucoinocybe incl. Clitocybula sp. KA12-0435","thick",LEU),
 ("C. sulcata + C. sp. KA12-0435 + C. lenta","0.76/76",T('Clitocybula_sulcata','KR673482','Clitocybula_lenta')),
 ("C. sp. KA12-0435 + C. lenta","none",T('KR673482','Clitocybula_lenta')),
 ("C. taniae + C. flavoaurantia","thick",T('Clitocybula_taniae','Clitocybula_flavo')),
 ("Core minus Leucoinocybe","thick",CORE-LEU),
 ("Hydropus (marginellus, fuliginarius) + Clitocybula s.s.","-/92",HYD|CSS),
 ("Hydropus (marginellus, fuliginarius)","thick",HYD),
 ("Clitocybula s.s.","thick",CSS),
 ("Clitocybula s.s. minus Halling 4598 + CORT 5690","0.73/95",CSS-T('JF730324','LT854024')),
 ("C. sp. Halling 4598 + C. sp. CORT 5690","none",T('JF730324','LT854024')),
 ("TENN 60306 + GRSM 77072 + C. lacerata agg.","-/83",LAC|T('EU623637','FJ596916')),
 ("C. sp. TENN 60306 + C. aff. lacerata GRSM 77072","thick",T('EU623637','FJ596916')),
 ("C. lacerata agg.","thick",LAC),
 ("lacerata agg. part 1 (PRM 899168, 915404, 899161, 933893, Bizio 16837)","thick",T('LT854016','LT854054','LT854015','LT854021','JF908760')),
 ("lacerata agg. part 2 (WU 20008, PRM 922903, LE 262743, PRM 951559 NT)","thick",T('LT854018','LT854014','HM191748','MK713541')),
 ("lacerata agg. part 3 (WU 19575, LE 262744, LE 6639)","thick",T('LT854053','HM191747','HM191746')),
 ("C. familia + C. oculus group","0.86/-",T('Clitocybula_familia','Clitocybula_oculus','EU623638')),
 ("C. familia","thick",T('Clitocybula_familia')),
 ("C. familia BRNM 736053 + PRM 921866","0.84/84",T('JF730328','JF730327')),
 ("C. oculus group (incl. C. sp. ASM 10506)","thick",T('Clitocybula_oculus','EU623638')),
 ("Porotheleum + Trogia + Gerronema + Megacollybia","0.77/65",POR|TRO|GER|MEG),
 ("Porotheleum (C. ulmicola + P. fimbriatum)","thick",POR),
 ("Trogia + Gerronema + Megacollybia","thick",TRO|GER|MEG),
 ("Gerronema + Megacollybia","0.85/85",GER|MEG),
 ("Gerronema incl. C. atrialba","0.87/88",GER),
 ("Gerronema sp. TU 112037 + G. strombodes","0.87/85",T('Gerronema_sp','Gerronema_strombodes')),
 ("G. strombodes","thick",T('Gerronema_strombodes')),
 ("xanthophyllum + subclavatum + nemorale + wildpretii + atrialba","thick",T('Gerronema_xanth','Gerronema_subcl','Gerronema_nemor','Gerronema_wildp','Clitocybula_atrialba')),
 ("subclavatum + nemorale + wildpretii + atrialba","none",T('Gerronema_subcl','Gerronema_nemor','Gerronema_wildp','Clitocybula_atrialba')),
 ("G. subclavatum + G. nemorale","thick",T('Gerronema_subcl','Gerronema_nemor')),
 ("G. wildpretii + C. atrialba","-/69",T('Gerronema_wildp','Clitocybula_atrialba')),
 ("Trogia","0.99/97",TRO),
 ("T. infundibuliformis","thick",T('Trogia_infund')),
 ("Megacollybia","thick",MEG),
 ("M. texensis + M. subfurfuracea + M. rodmanii","thick",T('Megacollybia_texensis','Megacollybia_subfurf','Megacollybia_rodmanii')),
 ("M. subfurfuracea + M. rodmanii","none",T('Megacollybia_subfurf','Megacollybia_rodmanii')),
 ("clitocyboidea + fallax + platyphylla + marginata + M. sp.","thick",MEG-T('Megacollybia_texensis','Megacollybia_subfurf','Megacollybia_rodmanii')),
 ("M. clitocyboidea","thick",T('Megacollybia_clitoc')),
 ("M. fallax","thick",T('Megacollybia_fallax')),
 ("M. marginata + M. sp. BRNM 747514","-/94 (as read)",T('Megacollybia_marginata','LT854055')),
]
def smallest_containing(S):
    best=None
    for L in splits:
        if S<=L and (best is None or len(L)<len(best)): best=L
    return best
res=[]
for name,fs,S in F:
    if S in splits: res.append(dict(group=name,n=len(S),figure=fs,ours="yes",support=splits[S],extra=[]))
    else:
        L=smallest_containing(S); extra=sorted(L-S) if L else []
        res.append(dict(group=name,n=len(S),figure=fs,ours="no",support=None,extra=[e.replace('__',' ').replace('_',' ') for e in extra][:12],n_extra=len(extra)))
json.dump(res,open(sys.argv[2],'w'),indent=1)
for r in res:
    print(f"{r['ours']:3} {str(r['support']):5} fig {r['figure']:8} {r['group']} " + ("" if r['ours']=='yes' else f"| smallest clade adds {r['n_extra']}: "+"; ".join(r['extra'][:4])))
