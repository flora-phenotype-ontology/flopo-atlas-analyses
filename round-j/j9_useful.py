"""J9 pilot: form of plants that people use (World Checklist of Useful Plant Species 2020, Kew, CC BY) against unused congeners.
Within genera; native range size (log, squared), latitude, source floras, life form in the model; errors clustered by family."""
import numpy as np, pandas as pd, re
R='/mnt/data2/leechuck/flopoontology/local-corpora/'
u=re.findall(r'(\d+-\d)\s*\|\s*([A-Z ]+?)\s*\|',open('dl/wcup/wcup.txt').read()); u=pd.DataFrame(u,columns=['ipni','codes']); print('entries',len(u))
n=pd.read_csv(R+'wcvp/raw/wcvp_names.csv',sep='|',usecols=['plant_name_id','ipni_id','taxon_rank','taxon_status','taxon_name','accepted_plant_name_id'],dtype=str)
acc=n[(n.taxon_rank=='Species')&(n.taxon_status=='Accepted')].drop_duplicates('taxon_name'); id2=acc.set_index('plant_name_id').taxon_name
n['acc']=n.accepted_plant_name_id.map(id2); ip=n.dropna(subset=['acc','ipni_id']).drop_duplicates('ipni_id').set_index('ipni_id').acc
u['t']=u.ipni.map(ip); print('matched to accepted species',u.t.notna().sum(),u.t.nunique()); u=u.dropna()
U=u.assign(c=u.codes.str.split()).explode('c').drop_duplicates(['t','c']); print(U.c.value_counts().to_string())
m=pd.read_parquet('/mnt/data2/leechuck/paper-g/f/morphospace/data/meta.parquet').drop_duplicates('taxon').set_index('taxon'); l=pd.read_parquet('/mnt/data2/leechuck/paper-g/f/morphospace/data/labels.parquet')
D=pd.read_parquet('/mnt/data2/leechuck/paper-h/intro/data/dist.parquet'); m['nat']=D[D.introduced==0].groupby('taxon').area.nunique(); m=m[m.nat.notna()&m.abslat.notna()]
Y={'any use':m.index.isin(u.t)}
for c,lab in [('ME','medicine'),('HF','human food'),('MA','materials'),('EU','environmental (incl. ornamental)'),('PO','poison'),('AF','animal food'),('SU','social')]: Y[lab]=m.index.isin(U[U.c==c].t)
Y=pd.DataFrame(Y,index=m.index).astype(float); print(Y.mean().round(3).to_string())
la=np.log2(m.nat); lf=pd.get_dummies(m.lifeform.fillna('NA')).astype(float); lf=lf.loc[:,lf.sum()>300]; src=m.sources.str.get_dummies('|').astype(float); src=src.loc[:,src.sum()>500]
C=pd.concat([la.rename('a'),(la**2).rename('a2'),m.abslat,(m.abslat**2).rename('l2'),m.mat,m.logmap,src,lf],axis=1)
def fit(y,x,ctrl=C):
    d=pd.concat([y.rename('y'),x.rename('x'),ctrl],axis=1,join='inner').dropna(); g=m.genus.reindex(d.index); k=g.map(g.value_counts())>1; d=d[k]; g=g[k]
    X=d.values.astype(float); X=X-pd.DataFrame(X).groupby(g.values).transform('mean').values; yy,xx,Q=X[:,0],X[:,1],X[:,2:]; Q=Q[:,Q.std(0)>1e-9]
    b_=np.linalg.lstsq(Q,np.c_[yy,xx],rcond=None)[0]; yy=yy-Q@b_[:,0]; xx=xx-Q@b_[:,1]
    b=xx@yy/(xx@xx); e=yy-b*xx; f=pd.factorize(m.family.reindex(d.index))[0]; se=np.sqrt((np.bincount(f,xx*e)**2).sum())/(xx@xx); return len(yy),b,b/se
T={}
for v in ['height','petal_length','flower_diameter','leaf_length','fruit_length','seed_length','n_flowers']: T[v+' (per doubling)']=m[v]/np.log10(2)
for t in sorted(l.trait.unique()):
    a=l[l.trait==t].drop_duplicates('taxon').set_index('taxon').allowed.str.get_dummies('|').astype(float); a=a.div(a.sum(axis=1),axis=0)
    for s in a.columns:
        if a[s].sum()>=800: T[t+'='+s]=a[s]
rows=[]
for k,x in T.items():
    x=x[x.index.isin(m.index)]
    for c in Y.columns:
        nn,b,z=fit(Y[c],x); rows.append((k,c,nn,b/Y[c].mean(),z))   # effect as a share of the mean rate of use
r=pd.DataFrame(rows,columns=['trait','use','n','relative effect','z']); r.to_csv('out/j9.tsv',sep='\t',index=False,float_format='%.4g')
Z=r.pivot(index='trait',columns='use',values='z'); B=r.pivot(index='trait',columns='use',values='relative effect')
pd.set_option('display.width',250); print('tests',len(r),'|z|>3:',(r.z.abs()>3).sum(),'expected by chance about',round(0.0027*len(r),1))
print(Z.round(1).loc[Z['any use'].abs().sort_values(ascending=False).index].head(45).to_string()); print(B.round(2).loc[[i for i in B.index if 'doubling' in i]].to_string())
print('rank correlation of z between uses\n',Z.corr('spearman').round(2).to_string())
