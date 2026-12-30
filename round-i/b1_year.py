"""B: year of first publication of the name's basionym against traits, within genus"""
import pandas as pd, numpy as np, sys
R='/mnt/data2/leechuck/flopoontology/local-corpora/'; sys.path.insert(0,'/mnt/data2/leechuck/paper-h/intro'); from lib import dem
m=pd.read_parquet('/mnt/data1/leechuck/paper-f/morphospace/data/meta.parquet'); l=pd.read_parquet('/mnt/data1/leechuck/paper-f/morphospace/data/labels.parquet')
m=m.drop_duplicates('taxon').set_index('taxon'); m=m[m.year0.between(1753,2026)&m.n_areas.notna()&m.abslat.notna()]
print('species',len(m),'described since 1970',(m.year0>=1970).sum())
C0=pd.DataFrame({'la':np.log(m.n_areas),'la2':np.log(m.n_areas)**2,'lat':m.abslat,'lat2':m.abslat**2,'mat':m.mat,'p':m.logmap},index=m.index)
reg=pd.get_dummies(m.continents.str.split('|').str[0]).astype(float).iloc[:,1:]; src=m.sources.str.get_dummies('|').astype(float); src=src.loc[:,src.sum()>500]
def eff(x,C,yr,g,mc=None):
    d=pd.concat([x.rename('x'),C],axis=1,join='inner').dropna(); y=yr.reindex(d.index).values.astype(float); y=(y-1753)/100
    gg=pd.factorize(g.reindex(d.index))[0]; k=np.bincount(gg)[gg]>1; gg=pd.factorize(gg[k])[0]; M=dem(d.values[k],gg); Y=dem(y[k],gg)[:,0]
    X=M[:,0]; Q=M[:,1:]; Q=Q[:,Q.std(0)>1e-9]; Qq,s,_=np.linalg.svd(Q,full_matrices=False); Qq=Qq[:,s>s[0]*1e-8]
    X=X-Qq@(Qq.T@X); Y=Y-Qq@(Qq.T@Y); b=X@Y/(Y@Y); e=X-b*Y; se=np.sqrt((np.bincount(gg,Y*e)**2).sum())/(Y@Y); return len(Y),b,b/se   # trait change per century of later description
rows=[]
Cn=pd.DataFrame(index=m.index); full=pd.concat([C0,reg],axis=1); fs=pd.concat([full,src],axis=1); g=m.genus
T={}
for v in ['height','flower_diameter','petal_length','leaf_length','fruit_length','seed_length','n_flowers','leaf_area']: T[v]=m[v].dropna()
for t in l.trait.unique():
    a=l[l.trait==t].drop_duplicates('taxon').set_index('taxon').allowed.str.get_dummies('|').astype(float); a=a.div(a.sum(1),axis=0)
    for s in a.columns:
        if a[s].sum()>=400: T[t+'='+s]=a[s]
for k,x in T.items():
    x=x[x.index.isin(m.index)]; n,b0,z0=eff(x,C0[['lat']],m.year0,g); n,b,z=eff(x,full,m.year0,g); n,b2,z2=eff(x,fs,m.year0,g); rows.append((k,n,x.mean(),b0,z0,b,z,b2,z2))
r=pd.DataFrame(rows,columns='trait n mean b_lat z_lat b_full z_full b_src z_src'.split()); r.to_csv('out/b1.tsv',sep='\t',index=False,float_format='%.4g')
print(r[r.trait.str.contains('=')==False].round(3).to_string()); q=r[r.trait.str.contains('=')].sort_values('z_src'); print(q.head(22).round(3).to_string()); print(q.tail(22).round(3).to_string())
