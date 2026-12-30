"""Data of the introduced-plants figure: country means, trait-state slopes, nulls, first records."""
import sys; sys.argv=['x','flora']
from lib import *
I=pd.read_parquet('data/index.parquet').drop_duplicates('taxon').set_index('taxon'); I['w']=I.fti-I.groupby('family').fti.transform('mean')
w=pd.read_parquet('data/dist.parquet').merge(I[['fti','w','family']],left_on='taxon',right_index=True).dropna(subset=['family']); nat=w[w.introduced==0]
w['home']=pd.MultiIndex.from_frame(w[['taxon','continent']]).isin(pd.MultiIndex.from_frame(nat[['taxon','continent']].drop_duplicates())); a=w[(w.introduced==1)&~w.home]
k=np.intersect1d(a.area.value_counts()[lambda s:s>=50].index,nat.area.value_counts()[lambda s:s>=200].index); ct=w.drop_duplicates('area').set_index('area').loc[k]
d=pd.DataFrame(dict(T=ct.mat,continent=ct.continent)); 
for nm,x in (('nat',nat),('int',a)): g=x[x.area.isin(k)].groupby('area'); d[nm]=g.fti.mean(); d['n_'+nm]=g.size()
d.to_csv('out/fig_countries.tsv',sep='\t'); print(len(d),a[a.area.isin(k)].taxon.nunique(),len(a[a.area.isin(k)]),np.corrcoef(d['T'],d.nat)[0,1],np.corrcoef(d['T'],d.int)[0,1])
