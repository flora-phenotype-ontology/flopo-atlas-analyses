"""Records (species x flora) and trait tables from the atlas statements.
-> data/rec.parquet (r, species, genus, family, order, flora, indep), data/bin.parquet (r, trait) = state present,
   data/uni.parquet (r, char) = scoring universe, data/num.parquet (r, trait, v), data/traits.tsv"""
import numpy as np, pandas as pd, re, os
os.makedirs('data', exist_ok=True)
A = pd.read_parquet('/mnt/data1/leechuck/paper-g/atlas/slim/all.parquet', columns=['taxon', 'source', 'status', 'negated', 'entity_id', 'entity_label', 'quality_id', 'quality_label',
    'organ_group', 'trait_group', 'pattern', 'low', 'high', 'low_m', 'high_m', 'stage_label', 'bearer_state_label', 'frequency', 'unit_symbol'])
A = A[(A.status == 'accepted') & ~A.negated & (A.stage_label.astype(str) == '') & (A.bearer_state_label.astype(str) == '') & ~A.frequency.astype(str).isin(['rarely', 'sometimes', 'occasionally'])]
print('statements', len(A), flush=True)
T = pd.read_csv('/mnt/data1/leechuck/paper-g/tsv/taxa.tsv.gz', sep='\t', usecols=['taxon', 'name', 'family', 'order']); T['taxon'] = T.taxon.str.rsplit('/', n=1).str[-1]
NONANG = {'Pinales', 'Cupressales', 'Araucariales', 'Cycadales', 'Ginkgoales', 'Gnetales', 'Ephedrales', 'Welwitschiales', 'Polypodiales', 'Lycopodiales', 'Selaginellales', 'Isoetales', 'Equisetales',
          'Ophioglossales', 'Psilotales', 'Marattiales', 'Osmundales', 'Hymenophyllales', 'Gleicheniales', 'Schizaeales', 'Salviniales', 'Cyatheales'}
print('orders', sorted(T.order.dropna().unique()))
T = T[T.order.notna() & ~T.order.isin(NONANG)]; w = T.name.str.split()
T = T[(w.str.len() >= 2) & w.str[0].str.match(r'^[A-Z][a-z-]+$') & w.str[1].str.match(r'^[a-z-]+$')].copy(); w = T.name.str.split()
T['species'] = w.str[0] + ' ' + w.str[1]; T['genus'] = w.str[0]
A = A.merge(T[['taxon', 'species', 'genus', 'family', 'order']], on='taxon'); print('angiosperm species statements', len(A), 'species', A.species.nunique(), flush=True)
DROP = {"wfo", "powo-kew", "eflora-other", "plazi", "phytokeys", "fdac-genera", "eflora-mfoc", "powo-cate", "powo-grassbase", "powo-ildis"}
A['flora'] = A.source.astype(str).replace({"powo-ftea": "ftea", "kew-african": "ftea"}); A['indep'] = ~A.source.astype(str).isin(DROP)
A = A[A.indep | (A.flora == 'wfo')]
# one family/order per genus (majority) so that the hierarchy is nested
gf = A.drop_duplicates('species').groupby('genus').family.agg(lambda v: v.value_counts().index[0]); A['family'] = A.genus.map(gf)
fo = A.drop_duplicates('species').groupby('family').order.agg(lambda v: v.value_counts().index[0]); A['order'] = A.family.map(fo)
R = A[['species', 'flora']].drop_duplicates().reset_index(drop=True); R['r'] = np.arange(len(R)); A = A.merge(R, on=['species', 'flora'])
R = R.merge(A.drop_duplicates('species')[['species', 'genus', 'family', 'order']], on='species'); R['indep'] = R.flora != 'wfo'
R.to_parquet('data/rec.parquet', index=False); print('records', len(R), 'independent', R.indep.sum(), 'species', R.species.nunique(), R[R.indep].species.nunique(), flush=True)
print(R.flora.value_counts().to_string())
for c in ('entity_id', 'entity_label', 'quality_id', 'quality_label', 'organ_group', 'trait_group', 'pattern'): A[c] = A[c].astype(str)
NUMP = A.low.notna() | A.high.notna() | A.low_m.notna() | A.high_m.notna()
# ---- numeric
N = A[NUMP].copy(); size = N.trait_group == 'trait-size'; cnt = N.pattern.isin(['03 count of parts', '26 merosity'])
N['v'] = np.where(size, np.log10(N.high_m.fillna(N.low_m).where(lambda x: x > 0)), np.where(cnt, np.log2(N.high.fillna(N.low).where(lambda x: x > 0)), np.nan))
N['kind'] = np.where(size, 'size', np.where(cnt, 'count', '')); N = N[(N.kind != '') & N.v.notna() & ~N.quality_id.str.contains(r'\|')]
N['trait'] = N.kind + ':' + N.entity_id + ':' + N.quality_id
nt = N.groupby('trait').agg(kind=('kind', 'first'), entity_id=('entity_id', 'first'), entity=('entity_label', 'first'), quality=('quality_label', 'first'), organ_group=('organ_group', 'first'), n_rec=('r', 'nunique'))
nt = nt[nt.n_rec >= 1500]; N = N[N.trait.isin(nt.index)].groupby(['r', 'trait']).v.max().reset_index(); N.to_parquet('data/num.parquet', index=False); print('numeric traits', len(nt), flush=True)
# ---- categorical
C = A[~NUMP & (A.quality_id != '') & (A.entity_id != '')].copy(); pres = C.quality_id == 'PATO:0000467'
C['char'] = np.where(pres, 'present:' + C.organ_group, C.entity_id + ':' + C.trait_group)
U = C[['r', 'char']].drop_duplicates(); U.to_parquet('data/uni.parquet', index=False)
U2 = C.assign(char=np.where(pres, 'present:' + C.organ_group, C.organ_group + ':' + C.trait_group))[['r', 'char']].drop_duplicates(); U2.to_parquet('data/uni_coarse.parquet', index=False)
q = C.quality_id.str.split('|'); ql = C.quality_label.str.split('|'); ok = q.str.len() == ql.str.len(); C = C[ok]
E_ = pd.DataFrame({'r': np.repeat(C.r.values, q[ok].str.len()), 'entity_id': np.repeat(C.entity_id.values, q[ok].str.len()), 'entity': np.repeat(C.entity_label.values, q[ok].str.len()),
                   'organ_group': np.repeat(C.organ_group.values, q[ok].str.len()), 'trait_group': np.repeat(C.trait_group.values, q[ok].str.len()), 'char': np.repeat(C.char.values, q[ok].str.len()),
                   'qid': np.concatenate(q[ok].values), 'quality': np.concatenate(ql[ok].values)})
E_['trait'] = 'bin:' + E_.entity_id + ':' + E_.qid
# the kind of quality of a state: its most frequent trait_group (a quality may be filed under two)
bt = E_.groupby('trait').agg(kind=('trait_group', lambda v: v.value_counts().index[0]), char=('char', lambda v: v.value_counts().index[0]), entity_id=('entity_id', 'first'), entity=('entity', 'first'),
                             quality=('quality', 'first'), organ_group=('organ_group', 'first'), n_rec=('r', 'nunique'))
bt = bt[bt.n_rec >= 800]; print('binary states', len(bt), flush=True)
E_ = E_[E_.trait.isin(bt.index)][['r', 'trait']].drop_duplicates(); E_.to_parquet('data/bin.parquet', index=False)
bt['char_coarse'] = np.where(bt.char.str.startswith('present:'), bt.char, bt.organ_group + ':' + bt.kind)
tr = pd.concat([bt, nt.assign(char='', char_coarse='')]); tr.to_csv('data/traits.tsv', sep='\t'); print(tr.kind.value_counts().to_string()); print(tr.sort_values('n_rec', ascending=False).head(40).to_string())
