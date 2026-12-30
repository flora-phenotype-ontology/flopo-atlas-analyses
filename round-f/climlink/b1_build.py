#!/usr/bin/env python
"""Species x FLOPO class table with inferred superclasses; species tables for photographs, sheets and the species pool.
Reads the atlas statements (accepted, stated positively, with a FLOPO class), flopo-inferred.owl (2026-11-30).
-> data/tc.parquet (t, c: codes), data/taxa.parquet (t, taxon, n_statements, organ-group bits), data/classes.tsv"""
import re, numpy as np, pandas as pd, collections
A = pd.read_parquet('/mnt/data1/leechuck/paper-e/atlas/slim/all.parquet', columns=['taxon_name', 'status', 'negated', 'flopo_class_id', 'organ_group'])
A = A[(A.status == 'accepted')]; nst = A.groupby('taxon_name').size()
neg = A.negated.astype(str).str.lower().isin(['true', '1']); A = A[~neg & A.flopo_class_id.notna() & (A.flopo_class_id != '')]
print('statements with class', len(A), 'taxa', A.taxon_name.nunique(), 'classes', A.flopo_class_id.nunique(), flush=True)
# hierarchy
par = collections.defaultdict(set); lab = {}; cur = None
for line in open('/mnt/data2/leechuck/flopoontology/ontology/flopo-inferred.owl', encoding='utf-8'):
    m = re.match(r'    <owl:Class rdf:about="http://purl.obolibrary.org/obo/([A-Za-z]+_\d+)"', line)
    if m: cur = m.group(1).replace('_', ':'); continue
    if line.startswith('    </owl:Class>'): cur = None; continue
    if cur:
        m = re.match(r'        <rdfs:subClassOf rdf:resource="http://purl.obolibrary.org/obo/([A-Za-z]+_\d+)"', line)
        if m: par[cur].add(m.group(1).replace('_', ':'))
        m = re.match(r'        <rdfs:label[^>]*>([^<]+)<', line)
        if m: lab[cur] = m.group(1)
anc = {}
def up(c):
    if c in anc: return anc[c]
    anc[c] = set(); s = {c}
    for p in par.get(c, ()): s |= up(p)
    anc[c] = s; return s
import sys; sys.setrecursionlimit(100000)
used = A.flopo_class_id.unique(); print('classes in hierarchy', sum(c in par for c in used), 'of', len(used), flush=True)
P = A[['taxon_name', 'flopo_class_id']].drop_duplicates()
cl = pd.DataFrame([(c, a) for c in used for a in up(c) if a.startswith('FLOPO')], columns=['flopo_class_id', 'c'])
TC = P.merge(cl, on='flopo_class_id')[['taxon_name', 'c']].drop_duplicates(); print('taxon-class pairs', len(TC), flush=True)
# organ groups
OG = sorted(A.organ_group.dropna().unique()); ogi = {o: i for i, o in enumerate(OG)}
A['ob'] = A.organ_group.map(ogi).fillna(-1).astype(int); A = A[A.ob >= 0]
tb = A.groupby('taxon_name').ob.agg(lambda v: int(np.bitwise_or.reduce(1 << np.unique(v))))
co = A[['flopo_class_id', 'ob']].drop_duplicates().merge(cl, on='flopo_class_id').groupby('c').ob.agg(lambda v: int(np.bitwise_or.reduce(1 << np.unique(v))))
taxa = pd.DataFrame({'taxon': nst.index, 'n_statements': nst.values}); taxa['obits'] = tb.reindex(taxa.taxon).fillna(0).astype('int64').values; taxa['t'] = np.arange(len(taxa))
cn = TC.groupby('c').size(); classes = pd.DataFrame({'c': cn.index, 'n_taxa': cn.values}); classes['label'] = classes.c.map(lab); classes['obits'] = co.reindex(classes.c).fillna(0).astype('int64').values
classes['direct'] = classes.c.isin(set(used)); classes = classes.sort_values('n_taxa', ascending=False).reset_index(drop=True); classes['k'] = np.arange(len(classes))
TC['t'] = TC.taxon_name.map(dict(zip(taxa.taxon, taxa.t))).astype('int32'); TC['k'] = TC.c.map(dict(zip(classes.c, classes.k))).astype('int32')
TC[['t', 'k']].to_parquet('data/tc.parquet', index=False); taxa.to_parquet('data/taxa.parquet', index=False); classes.to_csv('data/classes.tsv', sep='\t', index=False)
open('data/organ_groups.txt', 'w').write('\n'.join(OG))
print(classes.head(25).to_string()); print('classes with >=200 taxa', (classes.n_taxa >= 200).sum(), '>=1000', (classes.n_taxa >= 1000).sum())
