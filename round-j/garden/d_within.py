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
def run(P,names,lab,fe='species and region',boot=0,seed=0):
    t=terms(P); g1=pd.factorize(P.taxon)[0]; g2=pd.factorize(P.area)[0]; X=np.column_stack([t[n] for n in names]); y=P.est.values.astype(float)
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
rows=[]; P=prep(pairs()); print('within-species sample: pairs',len(P),'species',P.taxon.nunique(),'regions',P.area.nunique(),'established',P.est.mean().round(3),flush=True)
print('correlation of form and home mismatch',np.corrcoef(terms(P)['form'],terms(P)['home'])[0,1].round(3))
rows+=run(P,['form'],'M1 form mismatch alone'); rows+=run(P,['home'],'M2 home mismatch alone')
rows+=run(P,['form','home'],'M3 form + home mismatch'); rows+=run(P,['form','home','other'],'M4 PRIMARY form + home + '+('rain' if idx=='fti' else 'temperature')+' mismatch',boot=300)
rows+=run(P,['form','home','other','outside','lat'],'M5 + outside native range + latitude mismatch'); rows+=run(P,['form_above','form_below','home_above','home_below','other'],'M6 signed (above: region warmer/wetter than the index)')
rows+=run(P,['form','home','other','loglists','year'],'M7 + number of lists and first list year')
rows+=run(P,['form','home','other'],'M8 between species: family and region effects',fe='family and region')
Pn=prep(pairs(L[L.ref_type.isin(OUTDOOR)])); rows+=run(Pn,['form','home','other'],'M9 primary model, botanic gardens removed',boot=300)
Pb=prep(pairs(L[L.ref_type==1])); rows+=run(Pb,['form','home','other'],'M9b primary model, botanic gardens only')
oc=np.array([c not in NATC.get(t,()) for t,c in zip(P.taxon,P.continent)]); rows+=run(prep(P[oc]),['form','home','other'],'M10 primary model, regions on continents without native range')
for lab,f in [('woody',P.wc_woody==1),('not woody',P.wc_woody==0),('regions below 15 C',P.mat<15),('regions 15 C and above',P.mat>=15),('northern America and Europe',P.continent.isin(['EUROPE','NORTHERN AMERICA'])),('other continents',~P.continent.isin(['EUROPE','NORTHERN AMERICA']))]:
    rows+=run(prep(P[f]),['form','home','other'],'M11 primary model, '+lab)
P0=prep(pairs(single=False)); rows+=run(P0,['form','home','other'],'M12 primary model, pilot specification (lists spanning countries included)')
# GloNAF outcome
gn=pd.read_parquet(G+'data/glonaf.parquet'); ga=set(open(G+'data/glonaf_areas.txt').read().split()); gs=gn.set_index(['taxon','area']).status
Q=pairs(); Q=Q[Q.area.isin(ga)].copy(); Q['est']=gs.reindex(pd.MultiIndex.from_frame(Q[['taxon','area']])).notna().values.astype(int); rows+=run(prep(Q),['form','home','other'],'M13 primary model, outcome: naturalised in GloNAF',boot=300)
save(rows,f'h2_within{suf}.tsv')
# ---- placebo
t=terms(P); g1=pd.factorize(P.taxon)[0]; g2=pd.factorize(P.area)[0]; C=demean2(np.column_stack([P.est.values,t['home'],t['other']]),g1,g2); y=C[:,0]; Cc=C[:,1:]
def coef(f):
    x=demean2(np.abs(f-P[xr].values)/unit,g1,g2)[:,0]; Z=np.column_stack([x,Cc]); return np.linalg.lstsq(Z,y,rcond=None)[0][0]
obs=coef(P[idx].values); sp=S.loc[P.taxon.unique()]; cls=sp.family.astype(str)+'|'+(np.floor(sp[hm]/(2.5 if idx=='fti' else 0.1))).astype(str); rng=np.random.default_rng(1); z=[]
gi=cls.groupby(cls).indices
for _ in range(500):
    v=sp[idx].values.copy()
    for k,i in gi.items():
        if len(i)>1: v[i]=v[rng.permutation(i)]
    z.append(coef(pd.Series(v,index=sp.index).reindex(P.taxon).values))
z=np.array(z); moved=np.mean([len(i)>1 for i in gi.values()])
pl=pd.DataFrame([dict(test='form index shuffled among species of the same family and home class',observed=obs,placebo_mean=z.mean(),placebo_lo=np.percentile(z,2.5),placebo_hi=np.percentile(z,97.5),share_placebo_as_negative=(z<=obs).mean(),species=len(sp),classes=len(gi),share_classes_with_2plus=moved,species_in_classes_2plus=sum(len(i) for i in gi.values() if len(i)>1))]); pl.to_csv(G+f'out/h2_placebo{suf}.tsv',sep='\t',index=False,float_format='%.4g'); print(pl.T.to_string())
