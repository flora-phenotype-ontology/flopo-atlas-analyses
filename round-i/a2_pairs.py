"""A: do congeneric species that share a 0.25-degree cell differ more in flowers and less in leaves?
Per genus and trait: D (trait distance), regressors S (shared fine cell), R (shared 2-degree cell), climate and latitude distance;
row and column (species) effects removed off the diagonal; cross products summed over genera, each genus weighted by 1/species."""
import numpy as np, pandas as pd, sys, os, pickle
from scipy import sparse
from multiprocessing import Pool
SRC=sys.argv[1]; NP=int(sys.argv[2]) if len(sys.argv)>2 else 60
WIND=set('Poaceae Cyperaceae Juncaceae Restionaceae Typhaceae Fagaceae Betulaceae Juglandaceae Casuarinaceae Pinaceae Cupressaceae Podocarpaceae Chenopodiaceae Urticaceae Plantaginaceae Potamogetonaceae Myricaceae Nothofagaceae Ephedraceae'.split())
NUM=['flower_diameter','petal_length','height','leaf_length','leaf_area','fruit_length','seed_length','n_flowers']
def load():
    t=pd.read_csv(os.path.expanduser('~/tmp/paper-d/flowering/data/obs-taxa.tsv'),sep='\t').set_index('species_taxon_id').taxon
    c=pd.read_parquet('data/cells.parquet'); c['taxon']=c.sp.map(t); c=c[c.taxon.notna()]; c['cell']=c.cy.astype(int)*2000+c.cx; c['big']=np.floor(c.cy/8).astype(int)*400+np.floor(c.cx/8).astype(int)
    a=c.groupby('taxon').agg(k=('cell','size'),n=('n','sum'),f=('f','sum'),c=('c','sum'),s=('s','sum'),lat=('cy','median')); a['lat']=a.lat/4
    a=a[a.k>=5]; a['genus']=a.index.str.split(' ').str[0]; return c[c.taxon.isin(a.index)],a
def dc(M):   # remove species effects from a symmetric matrix, off-diagonal only
    n=len(M); M=M.copy(); np.fill_diagonal(M,0); r=M.sum(1); T=r.sum()/2; m=T/(n*(n-1)/2); a=(r-(n-1)*m)/(n-2); M=M-m-a[:,None]-a[None,:]; np.fill_diagonal(M,0); return M
def work(a):
    g,sp,Sf,Rb,lat,mat,tr=a; out=[]; rng=np.random.default_rng(abs(hash(g))%2**32)
    n=len(sp); S0=(Sf@Sf.T).toarray()>0; R0=(Rb@Rb.T).toarray()>0
    for name,(kind,V,ok) in tr.items():
        i=np.where(ok)[0]
        if len(i)<5: continue
        if len(i)>500: i=np.sort(rng.choice(i,500,False))
        k=len(i); v=V[i]
        if kind=='num': D=np.abs(v[:,None]-v[None,:]); D=np.minimum(D,1.5)
        elif kind=='circ': D=np.abs(v[:,None]-v[None,:]); D=np.minimum(D,365.25-D)
        else: I=v@v.T; s=v.sum(1); D=1-I/(s[:,None]+s[None,:]-I)
        if D.std()==0: continue
        X=[S0[np.ix_(i,i)].astype(float),R0[np.ix_(i,i)].astype(float),np.abs(lat[i][:,None]-lat[i][None,:])/10,np.nan_to_num(np.abs(mat[i][:,None]-mat[i][None,:]))/10]
        X=[dc(x).ravel() for x in X]; X=np.array(X); Dc=dc(D); w=1/k
        XX=X@X.T*w; Xy=X@Dc.ravel()*w; P=[]
        for _ in range(NP): p=rng.permutation(k); P.append(X@Dc[np.ix_(p,p)].ravel()*w)
        o=~np.eye(k,dtype=bool); out.append((name,g,k,XX,Xy,np.array(P),D[o].mean()*k*(k-1)/k,k*(k-1)/k,S0[np.ix_(i,i)][o].sum()/2))
    return out
def main():
    c,a=load(); fam={}
    m=pd.read_parquet('/mnt/data1/leechuck/paper-f/morphospace/data/meta.parquet').drop_duplicates('taxon').set_index('taxon')
    T={}
    if SRC=='flora':
        l=pd.read_parquet('/mnt/data1/leechuck/paper-f/morphospace/data/labels.parquet').drop_duplicates(['taxon','trait']); fam=dict(zip(l.genus,l.family))
        for t,d in l.groupby('trait'): T[t]=('cat',d.set_index('taxon').allowed.str.get_dummies('|').astype('float32'))
        for t in NUM: T[t]=('num',m[t].dropna())
    else:
        l=pd.read_csv('/mnt/data2/leechuck/paper-g/predicted/predicted-traits.tsv.gz',sep='\t',usecols=['taxon','family','trait','photo_value','flora_value'],dtype=str); l=l[l.photo_value.notna()]; l['genus']=l.taxon.str.split(' ').str[0]; fam=dict(zip(l.genus,l.family))
        if SRC=='photonew': l=l[l.flora_value.isna()]
        for t,d in l.drop_duplicates(['taxon','trait']).groupby('trait'): T[t]=('cat',d.set_index('taxon').photo_value.str.get_dummies('|').astype('float32'))
        z=pd.read_csv('/mnt/data2/leechuck/paper-g/predicted/predicted-sizes.tsv.gz',sep='\t',usecols=['taxon','trait','photo_log10']); z=z[z.photo_log10.notna()]
        for t,d in z.groupby('trait'): T[t]=('num',d.drop_duplicates('taxon').set_index('taxon').photo_log10)
    fl=a[a.f>=10]; day=(np.arctan2(fl.s,fl.c)/(2*np.pi)*365.25)%365.25; conc=np.hypot(fl.s,fl.c)/fl.f; T['flowering_day']=('circ',day[conc>.5])
    dist=pd.read_parquet('/mnt/data2/leechuck/paper-h/intro/new/data/dist.parquet'); mat=dist[dist.introduced==0].groupby('taxon').mat.mean()
    jobs=[]; cg=dict(tuple(c.groupby(c.taxon.map(a.genus))))
    for g,d in a.groupby('genus'):
        if len(d)<5 or g not in fam: continue
        sp=d.index; x=cg[g]; r=sp.get_indexer(x.taxon); u,ci=np.unique(x.cell,return_inverse=True); u2,ci2=np.unique(x.big,return_inverse=True)
        S=sparse.csr_matrix((np.ones(len(r),'float32'),(r,ci)),(len(sp),len(u))); R=sparse.csr_matrix((np.ones(len(r),'float32'),(r,ci2)),(len(sp),len(u2)))
        tr={}
        for t,(k,V) in T.items():
            q=V.reindex(sp); 
            if k=='cat': ok=q.notna().all(axis=1).values; v=q.fillna(0).values
            else: ok=q.notna().values; v=q.values.astype(float)
            if ok.sum()>=5: tr[t]=(k,v,ok)
        if tr: jobs.append((g,list(sp),S,R,d.lat.values,mat.reindex(sp).values,tr))
    jobs.sort(key=lambda j:-len(j[1])); print(SRC,'genera',len(jobs),'species',sum(len(j[1]) for j in jobs),flush=True)
    with Pool(8) as p: res=[o for x in p.imap_unordered(work,jobs,chunksize=2) for o in x]
    pickle.dump([(o,fam.get(o[1])) for o in res],open(f'out/a2_{SRC}.pkl','wb')); rng=np.random.default_rng(1); rows=[]
    for grp in ['all','animal','wind']:
        for t in sorted(T):
            q=[o for o in res if o[0]==t and (grp=='all' or (fam.get(o[1]) in WIND)==(grp=='wind'))]
            if len(q)<15: continue
            A=np.array([o[3] for o in q]); y=np.array([o[4] for o in q]); P=np.array([o[5] for o in q]); mD=sum(o[6] for o in q)/sum(o[7] for o in q)
            f=lambda A,y: np.linalg.lstsq(A,y,rcond=None)[0]
            b=f(A.sum(0),y.sum(0)); p=np.array([f(A.sum(0),P[:,j].sum(0)) for j in range(NP)]); B=[]
            for _ in range(300): i=rng.integers(0,len(q),len(q)); B.append(f(A[i].sum(0),y[i].sum(0)))
            B=np.array(B); rows.append((grp,t,len(q),sum(o[2] for o in q),sum(o[8] for o in q),mD,b[0]/mD,(b[0]-p[:,0].mean())/p[:,0].std(),*(np.percentile(B[:,0],[2.5,97.5])/mD),b[1]/mD,(b[1])/p[:,1].std(),b[3]/mD))
    r=pd.DataFrame(rows,columns='group trait genera species pairs_local meanD local_rel z_perm lo hi regional_rel z_regional clim_rel'.split()); r.to_csv(f'out/a2_{SRC}.tsv',sep='\t',index=False,float_format='%.4g')
    print(r[r.group=='all'].sort_values('local_rel').round(3).to_string())
if __name__=='__main__': main()
