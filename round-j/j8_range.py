"""J8: within genera, do species with smaller flowers occupy more WCVP regions? Controls leaf length and height as comparison traits."""
import numpy as np, pandas as pd, sys
m=pd.read_parquet('/mnt/data2/leechuck/paper-g/f/morphospace/data/meta.parquet').drop_duplicates('taxon').set_index('taxon')
m=m[m.n_areas.notna()&m.abslat.notna()]
m['y']=np.log2(m.n_areas)
src=m.sources.str.get_dummies('|').astype(float); src=src.loc[:,src.sum()>500]
def fit(x,sub=None,extra=()):
    d=pd.concat([m.y,x.rename('x'),m.abslat,(m.abslat**2).rename('l2'),src]+[m[e] for e in extra],axis=1).dropna()
    if sub is not None: d=d[sub.reindex(d.index).fillna(False)]
    g=m.genus.reindex(d.index); k=g.map(g.value_counts())>1; d=d[k]; g=g[k]
    X=d.values.astype(float); X=X-pd.DataFrame(X).groupby(g.values).transform('mean').values
    y,xx,Q=X[:,0],X[:,1],X[:,2:]; Q=Q[:,Q.std(0)>1e-9]
    if Q.shape[1]:
        b_=np.linalg.lstsq(Q,np.c_[y,xx],rcond=None)[0]; y=y-Q@b_[:,0]; xx=xx-Q@b_[:,1]
    b=xx@y/(xx@xx); e=y-b*xx; f=pd.factorize(m.family.reindex(d.index))[0]; se=np.sqrt((np.bincount(f,xx*e)**2).sum())/(xx@xx)
    return len(y),g.nunique(),b,b/se
rows=[]
L=np.log10(2)
for v in ['petal_length','flower_diameter','leaf_length','height','seed_length','fruit_length','n_flowers']:
    x=m[v]/L
    rows.append((v,'all')+fit(x))
    for lab,s in [('tropical <23.5',m.abslat<23.5),('23.5-40',(m.abslat>=23.5)&(m.abslat<40)),('>=40',m.abslat>=40),('annual/herb? non-woody',m.woody_wcvp==0),('woody',m.woody_wcvp==1)]:
        rows.append((v,lab)+fit(x,s))
# joint: flower size with height and leaf length in the model
for v in ['petal_length','flower_diameter']:
    rows.append((v,'all, + height, leaf length')+fit(m[v]/L,extra=('height','leaf_length')))
r=pd.DataFrame(rows,columns=['trait','subset','n','genera','log2 areas per doubling','z']); r.to_csv('out/j8.tsv',sep='\t',index=False,float_format='%.4g'); print(r.round(3).to_string())
