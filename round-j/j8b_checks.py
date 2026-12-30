"""J8 checks: native regions only; life form in the model; same species set for flower and leaf; region-area-free outcome (latitude span not available) ; island share."""
import numpy as np, pandas as pd
m=pd.read_parquet('/mnt/data2/leechuck/paper-g/f/morphospace/data/meta.parquet').drop_duplicates('taxon').set_index('taxon')
D=pd.read_parquet('/mnt/data2/leechuck/paper-h/intro/data/dist.parquet'); nat=D[D.introduced==0].groupby('taxon').area.nunique(); intr=D[D.introduced==1].groupby('taxon').area.nunique()
m['nat']=nat; m['intr']=intr.reindex(m.index).fillna(0); m=m[m.nat.notna()&m.abslat.notna()]
print(m.lifeform.value_counts().head(12).to_string())
lf=pd.get_dummies(m.lifeform.fillna('NA')).astype(float); lf=lf.loc[:,lf.sum()>300]
src=m.sources.str.get_dummies('|').astype(float); src=src.loc[:,src.sum()>500]
L=np.log10(2)
def fit(y,x,ctrl,sub=None):
    d=pd.concat([y.rename('y'),x.rename('x')]+ctrl,axis=1).dropna()
    if sub is not None: d=d[sub.reindex(d.index).fillna(False)]
    g=m.genus.reindex(d.index); k=g.map(g.value_counts())>1; d=d[k]; g=g[k]
    X=d.values.astype(float); X=X-pd.DataFrame(X).groupby(g.values).transform('mean').values
    yy,xx,Q=X[:,0],X[:,1],X[:,2:]; Q=Q[:,Q.std(0)>1e-9]
    if Q.shape[1]:
        b_=np.linalg.lstsq(Q,np.c_[yy,xx],rcond=None)[0]; yy=yy-Q@b_[:,0]; xx=xx-Q@b_[:,1]
    b=xx@yy/(xx@xx); e=yy-b*xx; f=pd.factorize(m.family.reindex(d.index))[0]; se=np.sqrt((np.bincount(f,xx*e)**2).sum())/(xx@xx)
    return len(yy),g.nunique(),round(b,3),round(b/se,1)
base=[m.abslat,(m.abslat**2).rename('l2'),src]
Y=np.log2(m.nat); rows=[]
for v in ['petal_length','flower_diameter','leaf_length','height','seed_length','n_flowers']:
    x=m[v]/L
    rows.append((v,'native regions')+fit(Y,x,base))
    rows.append((v,'native regions, life form')+fit(Y,x,base+[lf]))
    rows.append((v,'native, life form, height+leaf length')+fit(Y,x,base+[lf]+([m.height,m.leaf_length] if v not in('height','leaf_length') else [])))
    rows.append((v,'native, life form, never introduced')+fit(Y,x,base+[lf],m.intr==0))
    rows.append((v,'outcome: introduced anywhere (0/1), native range in model')+fit((m.intr>0).astype(float),x,base+[lf,Y.rename('ny'),(Y**2).rename('ny2')]))
# both petal and leaf on the same species
k=m.petal_length.notna()&m.leaf_length.notna()
rows.append(('petal_length','same species as leaf')+fit(Y,m.petal_length/L,base+[lf],k)); rows.append(('leaf_length','same species as petal')+fit(Y,m.leaf_length/L,base+[lf],k))
# by source: floras one at a time (largest five)
for s in src.sum().sort_values(ascending=False).index[:6]:
    rows.append(('petal_length','only species in source '+s)+fit(Y,m.petal_length/L,[m.abslat,lf],src[s]==1))
r=pd.DataFrame(rows,columns=['trait','model','n','genera','b per doubling','z']); r.to_csv('out/j8b.tsv',sep='\t',index=False); pd.set_option('display.width',200); print(r.to_string())
