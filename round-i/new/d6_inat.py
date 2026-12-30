"""26 Dec 2026: the joint model with iNaturalist photographed observations alone (cells.parquet) in place of all GBIF human observations"""
from d2_joint import *
t=pd.read_csv(os.path.expanduser('~/tmp/paper-d/flowering/data/obs-taxa.tsv'),sep='\t').set_index('species_taxon_id').taxon; c=pd.read_parquet('data/cells.parquet',columns=['sp','n']).groupby('sp').n.sum(); c.index=c.index.map(t); I=np.log2(c.groupby(level=0).sum().reindex(m.index).fillna(0)+1)
print('observations',c.sum(),'species',(I>0).sum(),'correlation with GBIF human observations',I.corr(A.photographs,method='spearman'))
X3=X[['flower','height','leaf_length']]; sq=lambda s:pd.concat([s.rename('e'),(s**2).rename('e2')],axis=1)
show('iNaturalist',fit(I,X3)); show('  equal specimens',fit(I,X3,ex=sq(A.specimens))); show('  with seed length, equal specimens',fit(I,X,ex=sq(A.specimens)))
show('databases at equal iNaturalist',fit(A.databases,X3,ex=sq(I)))
for k in ['AFRICA','ASIA-TEMPERATE','NORTHERN AMERICA','SOUTHERN AMERICA','ASIA-TROPICAL']: show(k,fit(I,X3,m.continents==k,ex=sq(A.specimens)))
for a,b in [(1753,1850),(1850,1900),(1900,1950),(1950,2026)]: show(f'{a}-{b}',fit(I,X3,m.year0.between(a,b-1),ex=sq(A.specimens)))
r=[]
for f in m.family.reindex(X3.dropna().index).value_counts().index[:22]:
    try: r.append((f,)+fit(I,X3,m.family==f,ex=sq(A.specimens)))
    except Exception: pass
print('families',len(r),'positive flower',sum(x[2][0]>0 for x in r)); 
