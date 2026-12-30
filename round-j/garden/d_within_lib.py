"""H2 within species: among the regions where an alien species is grown, is it established where the regional temperature
is closer to the temperature its form predicts (fti), beyond the match to its home climate?
Linear probability model with species effects and region effects; errors two-way clustered (species, region); block bootstrap
over WCVP level-2 regions; placebo: fti shuffled among species of the same family and home-temperature class (2.5 C).
Tables out/h2_within.tsv, out/h2_placebo.tsv."""
from lib import *
import sys
idx='fri' if 'rain' in sys.argv else 'fti'; suf='' if idx=='fti' else '_rain'
xr,hm,hmin,hmax=('mat','Th','Th_min','Th_max') if idx=='fti' else ('logmap','Ph','Ph_min','Ph_max'); ox,oh=('logmap','Ph') if idx=='fti' else ('mat','Th'); unit=5.0 if idx=='fti' else 0.3   # 5 C; 0.3 log10 units = factor 2 in rain
def demean2(M,g1,g2,it=60):
    M=np.array(M,float).reshape(len(g1),-1).copy(); n1=np.bincount(g1); n2=np.bincount(g2)
    for _ in range(it):
        for j in range(M.shape[1]):
            M[:,j]-=(np.bincount(g1,M[:,j])/n1)[g1]; M[:,j]-=(np.bincount(g2,M[:,j])/n2)[g2]
    return M
def prep(P):
    P=P.copy()
    while True:   # species and regions with both outcomes
        a=P.groupby('taxon').est.transform('nunique')>1; b=P.groupby('area').est.transform('nunique')>1
        if (a&b).all(): break
        P=P[a&b]
    return P
def terms(P,f=None):
    f=P[idx].values if f is None else f; T=P[xr].values
    return dict(form=np.abs(f-T)/unit,home=np.abs(P[hm].values-T)/unit,other=np.abs(P[oh].values-P[ox].values),outside=(np.clip(T-P[hmax].values,0,None)+np.clip(P[hmin].values-T,0,None))/unit,
                lat=np.abs(P.lat_h.values-P.abslat.values)/10,form_above=np.clip(T-f,0,None)/unit,form_below=np.clip(f-T,0,None)/unit,home_above=np.clip(T-P[hm].values,0,None)/unit,home_below=np.clip(P[hm].values-T,0,None)/unit,
                loglists=np.log(P.n_lists.values),year=(P.y0.values-1900)/100)
def ols2(y,X,g1,g2):
    """coefficients and two-way clustered standard errors on demeaned data"""
    XtX=np.linalg.inv(X.T@X); b=XtX@X.T@y; e=y-X@b; sc=X*e[:,None]
    def meat(g): s=np.zeros((g.max()+1,X.shape[1])); np.add.at(s,g,sc); return s.T@s
    V=XtX@(meat(g1)+meat(g2)-sc.T@sc)@XtX; return b,np.sqrt(np.clip(np.diag(V),0,None))
def run(P,names,lab,fe='species and region',boot=0,seed=0,extra=None):
    t=terms(P); t.update(extra or {}); g1=pd.factorize(P.taxon)[0]; g2=pd.factorize(P.area)[0]; X=np.column_stack([t[n] for n in names]); y=P.est.values.astype(float)
    if fe=='species and region': M=demean2(np.column_stack([y,X]),g1,g2)
    else:   # region effects and family effects (between species)
        gf=pd.factorize(P.family)[0]; M=demean2(np.column_stack([y,X]),gf,g2)
    b,se=ols2(M[:,0],M[:,1:],g1,g2); out=[]
    bb=None
    if boot:
        rng=np.random.default_rng(seed); blk=P.l2.values; u=np.unique(blk); ix={k:np.where(blk==k)[0] for k in u}; bb=[]
        for _ in range(boot):
            parts=[ix[k] for k in rng.choice(u,len(u))]; i=np.concatenate(parts); gr=np.concatenate([np.full(len(p),j) for j,p in enumerate(parts)])
            g2b=pd.factorize(gr.astype(np.int64)*100000+g2[i])[0]; Mb=demean2(np.column_stack([y[i],X[i]]),g1[i] if fe=='species and region' else gf[i],g2b); bb.append(np.linalg.lstsq(Mb[:,1:],Mb[:,0],rcond=None)[0])
        bb=np.array(bb)
    for k,n in enumerate(names):
        out.append(dict(model=lab,effects=fe,term=n,pairs=len(P),species=P.taxon.nunique(),regions=P.area.nunique(),mean_established=y.mean(),coef=b[k],se_twoway=se[k],z=b[k]/se[k],rel_change_pct=100*b[k]/y.mean(),
                        lo_blocks=np.percentile(bb[:,k],2.5) if boot else np.nan,hi_blocks=np.percentile(bb[:,k],97.5) if boot else np.nan))
    return out

def demean1(M,g):
    M=np.array(M,float).reshape(len(g),-1).copy(); n=np.bincount(g)
    for j in range(M.shape[1]): M[:,j]-=(np.bincount(g,M[:,j])/n)[g]
    return M
