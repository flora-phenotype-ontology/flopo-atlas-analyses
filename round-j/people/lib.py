import numpy as np, pandas as pd
P='/mnt/data1/leechuck/paper-j/people/'
L2=np.log10(2)
def load():
    b=pd.read_parquet(P+'out/base.parquet'); return b
def controls(b,range_col='nat',life=True,src=True,clim=True):
    la=np.log2(b[range_col]); C=[la.rename('a'),(la**2).rename('a2'),b.abslat,(b.abslat**2).rename('l2')]
    if clim: C+=[b.mat,b.logmap]
    if src:
        s=b.sources.str.get_dummies('|').astype(float); C.append(s.loc[:,s.sum()>500].add_prefix('src_'))
    if life:
        lf=pd.get_dummies(b.lifeform.fillna('NA')).astype(float); C.append(lf.loc[:,lf.sum()>300].add_prefix('lf_'))
    return pd.concat(C,axis=1)
def fit(b,y,x,ctrl,sub=None,fe='genus',cl='family',ret='z'):
    """within-`fe` slope of y on x given ctrl; cluster-robust se by `cl`. x may be a DataFrame (several regressors): returns rows per column."""
    X=x.to_frame('x') if isinstance(x,pd.Series) else x
    parts=[y.rename('__y'),X]+([ctrl] if ctrl is not None else [])
    d=pd.concat(parts,axis=1,join='inner').dropna()
    if sub is not None: d=d[sub.reindex(d.index).fillna(False).values]
    g=b[fe].reindex(d.index); k=(g.map(g.value_counts())>1).values; d=d[k]; g=g[k]
    if len(d)<200 or g.nunique()<20: return [(c,len(d),g.nunique(),np.nan,np.nan,np.nan) for c in X.columns]   # too few species or genera: not reported
    gi=pd.factorize(g)[0]; M=d.values.astype(float); n=np.bincount(gi)
    for j in range(M.shape[1]): M[:,j]-= (np.bincount(gi,M[:,j])/n)[gi]
    p=X.shape[1]; yy=M[:,0]; XX=M[:,1:1+p]; Q=M[:,1+p:]; 
    if Q.shape[1]:
        Q=Q[:,Q.std(0)>1e-9]; Q=Q/Q.std(0); U,s,_=np.linalg.svd(Q,full_matrices=False); U=U[:,s>s[0]*1e-8]
        yy=yy-U@(U.T@yy); XX=XX-U@(U.T@XX)
    XtXi=np.linalg.pinv(XX.T@XX); beta=XtXi@(XX.T@yy); e=yy-XX@beta
    f=pd.factorize(b[cl].reindex(d.index))[0]; S=np.zeros((p,p))
    sc=XX*e[:,None]; G=np.zeros((f.max()+1,p)); np.add.at(G,f,sc); S=G.T@G
    V=XtXi@S@XtXi; se=np.sqrt(np.diag(V)); ng=len(np.unique(gi))
    global LAST_MEAN,LAST_BETA,LAST_V; LAST_BETA,LAST_V=beta,V; LAST_MEAN=float(y.reindex(d.index).mean())   # mean of the outcome in the species used
    return [(c,len(d),ng,beta[i],se[i],beta[i]/se[i]) for i,c in enumerate(X.columns)]
LAST_MEAN=float('nan')
def one(b,y,x,ctrl,sub=None,**kw):
    r=fit(b,y,x,ctrl,sub,**kw)[0]; return r[1:]
