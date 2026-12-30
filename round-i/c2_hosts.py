"""C: leaves of hosts of one insect that belong to different families, against a random species of the second host's family,
same growth form (WCVP woody) and a shared continent. Similarity per trait = Jaccard of allowed states / -abs log difference."""
import numpy as np, pandas as pd, sys
rng=np.random.default_rng(0); SRC=sys.argv[1]; NR=20
m=pd.read_parquet('/mnt/data1/leechuck/paper-f/morphospace/data/meta.parquet').drop_duplicates('taxon').set_index('taxon')
w=pd.read_parquet('/mnt/data2/leechuck/paper-h/intro/new/data/index.parquet').drop_duplicates('taxon').set_index('taxon')[['family','wc_woody']]
ds=pd.read_parquet('/mnt/data2/leechuck/paper-h/intro/new/data/dist.parquet'); ds['k']=ds.continent.str.upper(); con=pd.crosstab(ds.taxon,ds.k)>0; mat=ds.groupby('taxon').mat.mean()
NUM=['leaf_length','leaf_area','height','flower_diameter','petal_length','fruit_length','seed_length']; T={}
if SRC=='flora':
    l=pd.read_parquet('/mnt/data1/leechuck/paper-f/morphospace/data/labels.parquet').drop_duplicates(['taxon','trait']); fam=dict(zip(l.taxon,l.family))
    for t,d in l.groupby('trait'): T[t]=d.set_index('taxon').allowed.str.get_dummies('|').astype('float32')
    for t in NUM: T[t]=m[t].dropna()
else:
    l=pd.read_csv('/mnt/data2/leechuck/paper-g/predicted/predicted-traits.tsv.gz',sep='\t',usecols=['taxon','family','trait','photo_value'],dtype=str); l=l[l.photo_value.notna()]; fam=dict(zip(l.taxon,l.family))
    for t,d in l.drop_duplicates(['taxon','trait']).groupby('trait'): T[t]=d.set_index('taxon').photo_value.str.get_dummies('|').astype('float32')
    z=pd.read_csv('/mnt/data2/leechuck/paper-g/predicted/predicted-sizes.tsv.gz',sep='\t',usecols=['taxon','trait','photo_log10']).dropna()
    for t,d in z.groupby('trait'): T[t]=d.drop_duplicates('taxon').set_index('taxon').photo_log10
e=pd.read_csv('/home/leechuck/tmp/paper-d/foodchain/edges.tsv.gz',sep='\t',usecols=['cons','cord','ccls','taxon'],dtype=str); e=e[e.ccls.eq('Insecta')&e.cons.str.count(' ').ge(1)].dropna(subset=['taxon']).drop_duplicates(['cons','taxon'])
e['fam']=e.taxon.map(fam); e=e[e.fam.notna()&e.taxon.isin(con.index)&e.taxon.isin(w.index)]
# pool of candidate plants: plants that are recorded as host of any insect, so that fame and region are held
nf=e.groupby('taxon').cons.nunique(); pairs=[]
for c,d in e.groupby('cons'):
    if d.fam.nunique()<2 or len(d)<2: continue
    x=d[['taxon','fam']].values; q=[(i,j) for i in range(len(x)) for j in range(len(x)) if i!=j and x[i,1]!=x[j,1]]
    if len(q)>30: q=[q[k] for k in rng.choice(len(q),30,False)]
    pairs+= [(c,d.cord.iloc[0],x[i,0],x[j,0],x[j,1],1/len(q)) for i,j in q]
P=pd.DataFrame(pairs,columns='ins ord a b fb w'.split()); print(SRC,'insects',P.ins.nunique(),'pairs',len(P),flush=True)
allp=pd.Index(nf.index); F=pd.Series(fam).reindex(allp); W=w.wc_woody.reindex(allp).fillna(-1); C=con.reindex(allp).values; M=mat.reindex(allp).values; N=np.log(nf.reindex(allp).values); ix=pd.Series(range(len(allp)),index=allp)
byf={f:np.where(F.values==f)[0] for f in F.unique()}; ins={c:set(ix[d.taxon]) for c,d in e.groupby('cons')}
A=ix[P.a].values; B=ix[P.b].values; R=np.full((len(P),NR),-1)
for k in range(len(P)):
    q=byf[P.fb.values[k]]; b=B[k]; q=q[(W.values[q]==W.values[b])&((C[q]&C[A[k]]).any(1))&(abs(M[q]-M[b])<4)&(abs(N[q]-N[b])<.7)]; q=[x for x in q if x!=b and x not in ins[P.ins.values[k]]]
    if len(q)>=3: R[k]=rng.choice(q,NR)
ok=R[:,0]>=0; print('pairs with controls',ok.sum()); rows=[]
insc=pd.factorize(P.ins)[0]
for t,V in T.items():
    q=V.reindex(allp); num=q.ndim==1; have=(q.notna() if num else q.notna().all(axis=1)).values; v=q.fillna(0).values.astype('float32')
    def sim(i,j):
        if num: return -np.minimum(abs(v[i]-v[j]),1.5)
        I=(v[i]*v[j]).sum(-1); return I/(v[i].sum(-1)+v[j].sum(-1)-I)
    k=np.where(ok&have[A]&have[B])[0]; h=have[R[k]]; k=k[h.any(1)]; h=have[R[k]]
    if len(k)<300: continue
    s=sim(A[k],B[k]); a2=np.repeat(A[k][:,None],NR,1); r=np.where(h,sim(a2,R[k]),0).sum(1)/h.sum(1); d=s-r; w_=P.w.values[k]; u=pd.factorize(insc[k])[0]
    num_=np.bincount(u,w_*d); den=np.bincount(u,w_); est=num_.sum()/den.sum(); se=np.sqrt(((num_-est*den)**2).sum())/den.sum(); sd=s.std()
    rows.append((t,len(k),len(den),(w_*r).sum()/w_.sum(),est,est/sd,est/se))
r=pd.DataFrame(rows,columns='trait pairs insects null_sim excess excess_sd z'.split()).sort_values('excess_sd'); r.to_csv(f'out/c2_{SRC}.tsv',sep='\t',index=False); print(r.round(4).to_string())
