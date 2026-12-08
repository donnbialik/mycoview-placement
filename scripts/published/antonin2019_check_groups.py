import sys, dendropy
t=dendropy.Tree.get(path=sys.argv[1],schema='newick',preserve_underscores=True)
t.is_rooted=True
og=[n for n in t.leaf_node_iter() if n.taxon.label.startswith(('Gamundia','Myxomphalia'))]
ing=[n for n in t.leaf_node_iter() if n not in og][0]
t.reroot_at_edge(ing.edge, update_bipartitions=True)
mrca=t.mrca(taxa=[n.taxon for n in og])
t.reroot_at_edge(mrca.edge, update_bipartitions=True)
t.encode_bipartitions()
labels=[l.taxon.label for l in t.leaf_node_iter()]
groups={
 'Clitocybula s.str. (lacerata, familia, abundans, oculus)': lambda s: s.startswith(('Clitocybula_lacerata','Clitocybula_familia','Clitocybula_abundans','Clitocybula_oculus','Clitocybula_aff_lacerata')),
 'Megacollybia': lambda s: s.startswith('Megacollybia'),
 'Leucoinocybe (lenta, taniae, flavoaurantia, sulcata)': lambda s: s.startswith(('Clitocybula_lenta','Clitocybula_taniae','Clitocybula_flavoaurantia','Clitocybula_sulcata')),
 'Lignomphalia (lignicola)': lambda s: s.startswith('Clitocybula_lignicola'),
 'Hydropus': lambda s: s.startswith('Hydropus'),
 'Trogia': lambda s: s.startswith('Trogia'),
 'Gerronema (incl. atrialba)': lambda s: s.startswith(('Gerronema','Clitocybula_atrialba')),
 'Gerronema (excl. atrialba)': lambda s: s.startswith('Gerronema'),
 'C. taniae + C. flavoaurantia': lambda s: s.startswith(('Clitocybula_taniae','Clitocybula_flavoaurantia')),
 'C. lacerata (all)': lambda s: s.startswith(('Clitocybula_lacerata',)),
 'C. oculus': lambda s: s.startswith('Clitocybula_oculus'),
 'C. familia': lambda s: s.startswith('Clitocybula_familia'),
 'M. rodmanii': lambda s: s.startswith('Megacollybia_rodmanii'),
 'M. platyphylla': lambda s: s.startswith('Megacollybia_platyphylla'),
 'M. marginata': lambda s: s.startswith('Megacollybia_marginata'),
}
def support(node):
    return node.label
for g,f in groups.items():
    tx=[t.taxon_namespace.get_taxon(l) for l in labels if f(l)]
    m=t.mrca(taxa=tx)
    inside=[l.taxon.label for l in m.leaf_iter()]
    extra=[x for x in inside if not f(x)]
    print(f"{g}: n={len(tx)} {'MONOPHYLETIC' if not extra else 'NOT monophyletic'} support={m.label}" + (f" | intruders ({len(extra)}): {', '.join(extra[:6])}" if extra else ''))
t.write(path=sys.argv[2],schema='newick',suppress_rooting=True)
