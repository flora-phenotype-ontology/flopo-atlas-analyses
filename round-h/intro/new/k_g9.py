exec(open('j_time.py').read().split("L={k:g for")[0])
A=pd.read_parquet('data/sp.parquet'); d=d[(d.yr<1900)|(d.yr>=1950)].copy(); d['late']=(d.yr>=1950).astype(float); n=d.groupby(['k','late']).size().unstack(); d=d[d.k.isin(n[(n>=5).all(axis=1)].index)]
for c in ('cont','wc_woody','wc_annual','n_int'): d[c]=d.species.map(A[c])
d=d.dropna(subset=['cont']); d['wo']=d.wc_woody.fillna(0); d['an']=d.wc_annual.fillna(0); d['ln']=np.log(d.n_int)
g=pd.factorize(d.k)[0]; T0=d['T'].values-d['T'].mean(); C=dum(d.cont); z=lambda x:(x-x.mean()).values[:,None]
B=np.column_stack([T0*d.late,d.late]); inter=lambda M:np.column_stack([M,M*T0[:,None]])
S=[('late only',None),('+ origin continent',inter(C)),('+ life form',inter(np.column_stack([z(d.wo),z(d.an)]))),('+ countries of introduction',inter(z(d.ln))),('+ home temperature',inter(z(d.tn)))]
idx=[np.flatnonzero(g==i) for i in range(g.max()+1)]
print('records',len(d),'locations',len(idx))
for v in ('fti','w'):
    X=B; 
    for nm,M in S:
        X=X if M is None else np.column_stack([X,M]); XD=dem(X,g); y=dem(d[v].values,g)[:,0]; G=[(XD[i].T@XD[i],XD[i].T@y[i]) for i in idx]; GX=np.array([a for a,_ in G]); GY=np.array([b for _,b in G])
        b=np.linalg.lstsq(GX.sum(0),GY.sum(0),rcond=None)[0][0]; bs=[np.linalg.lstsq(GX[j].sum(0),GY[j].sum(0),rcond=None)[0][0] for j in (rng.integers(0,len(idx),len(idx)) for _ in range(500))]
        print(v,nm,'T x late',b.round(4),np.quantile(bs,[.025,.975]).round(4).tolist())
