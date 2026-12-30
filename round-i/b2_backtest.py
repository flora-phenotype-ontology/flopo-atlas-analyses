"""B2: do trait shifts with year of description in one period repeat in the next? Slopes within genus on separate species sets."""
from d2_joint import *
T={}
for v in ['height','flower_diameter','petal_length','leaf_length','leaf_area','fruit_length','seed_length','n_flowers']: T[v]=m[v].dropna()
for t,d in D.l.groupby('trait'):
    a=d.drop_duplicates('taxon').set_index('taxon').allowed.str.get_dummies('|').astype(float); a=a.div(a.sum(axis=1),axis=0)
    for s in a.columns:
        if a[s].sum()>=800: T[t+'='+s]=a[s]
y=A.discovery*-1; P={'1753-1899':m.year0<1900,'1900-1959':m.year0.between(1900,1959),'1960-2025':m.year0>=1960}
def job(k):
    x=T[k]; x=x[x.index.isin(m.index)]; sd=x.std(); o={'trait':k}
    for p,mk in P.items():
        try: n,b,z=fit(x/sd,y.rename('yr').to_frame(),mk); o[p]=b[0]; o[p+'_z']=z[0]
        except Exception: pass
    return o
from multiprocessing import Pool
with Pool(8) as p: r=pd.DataFrame(p.map(job,list(T))).set_index('trait')
r.to_csv('out/b2.tsv',sep='\t'); print(r[[c for c in r if c.endswith('_z')]].corr('spearman').round(2)); print(r.loc[[t for t in r.index if '=' not in t]].round(2).to_string())
