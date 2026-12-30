import numpy as np, pandas as pd
def spl(x,k=5):
    x=np.asarray(x,float); q=np.quantile(x,np.linspace(.05,.95,k)); d=lambda t:np.clip(x-t,0,None)**3
    B=[x]+[(d(q[j])-d(q[-2])*(q[-1]-q[j])/(q[-1]-q[-2])+d(q[-1])*(q[-2]-q[j])/(q[-1]-q[-2]))/(q[-1]-q[0])**2 for j in range(k-2)]
    return np.column_stack(B)
def dem(M,g):
    M=np.asarray(M,float); M=M.reshape(len(M),-1); n=np.bincount(g); o=np.empty_like(M)
    for j in range(M.shape[1]): o[:,j]=M[:,j]-(np.bincount(g,M[:,j])/n)[g]
    return o
def fit(d,y,x,ctrl,perm=300,seed=0,fe='family'):
    """slope of y on x (both natural units), family effects, family-clustered se, permutation of x within family"""
    g=pd.factorize(d[fe])[0]; k=np.bincount(g)[g]>1; g=pd.factorize(g[k])[0]
    Y=dem(np.asarray(y,float)[k],g); X=dem(np.asarray(x,float)[k],g); C=dem(np.asarray(ctrl,float)[k],g)
    Q,s,_=np.linalg.svd(C,full_matrices=False); Q=Q[:,s>s[0]*1e-9]; r=lambda V:V-Q@(Q.T@V)
    ry=r(Y)[:,0]; rx=r(X)[:,0]; b=rx@ry/(rx@rx); e=ry-b*rx
    c=pd.factorize(d['family'])[0][k] if fe!='family' else g
    se=np.sqrt((np.bincount(c,rx*e)**2).sum())/(rx@rx); rng=np.random.default_rng(seed); z=[]
    for _ in range(perm):
        o=np.lexsort((rng.random(len(g)),g)); p=np.empty(len(g),int); p[np.argsort(g,kind='stable')]=o; xp=r(X[p])[:,0]; z.append(xp@ry/(xp@xp))
    z=np.array(z); return dict(n=len(ry),fam=c.max()+1,b=b,se=se,z=b/se,p_perm=(1+(abs(z)>=abs(b)).sum())/(perm+1) if perm else np.nan,partial_r2=1-(e@e)/(ry@ry))
def dum(s): return pd.get_dummies(s).iloc[:,1:].values.astype(float)
