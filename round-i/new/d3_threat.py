"""D8 and size of the effects in plain units; joint model"""
from d2_joint import *
b=pd.read_csv('dl/bachman.csv',usecols=['taxon_name','threatened','observed_threat','combined'],low_memory=False).drop_duplicates('taxon_name').set_index('taxon_name').reindex(m.index); thr=b.combined.astype(str).eq('threatened')
A['any_photo']=(A.photographs>0).astype(float); A['any_database']=(A.databases>0).astype(float); X3=X[['flower','height','leaf_length']]
for n,k in [('all',None),('threatened (observed or predicted)',thr),('not threatened',~thr&b.combined.notna())]:
    print(n); [show('  '+c,fit(A[c],X3,k)) for c in ['photographs','any_photo','redlist','sequence','databases','any_database','discovery']]
print('leave one family out, photographs flower:'); f=m.family.reindex(X3.dropna().index).value_counts().index[:25]; r=[fit(A.photographs,X3,m.family!=x)[1][0] for x in f]; print(min(r),max(r))
# raw contrast within genus: largest against smallest flower of each genus
d=pd.concat([fl,A.photographs,A.databases,m.year0,m.genus,m.n_areas],axis=1).dropna(); d=d[d.index.isin(m.index[m.n_areas==1])]; g=d.groupby('genus').filter(lambda x:len(x)>=4); hi=g.loc[g.groupby('genus').flower.idxmax()].set_index('genus'); lo=g.loc[g.groupby('genus').flower.idxmin()].set_index('genus')
print('single-country species, largest vs smallest flower of',len(hi),'genera: photographed',(hi.photographs>0).mean(),(lo.photographs>0).mean(),'more photographs in',((hi.photographs>lo.photographs).mean(),(hi.photographs<lo.photographs).mean()),'described first',(hi.year0<lo.year0).mean(),(hi.year0>lo.year0).mean(),'flower ratio',10**(hi.flower-lo.flower).median())
