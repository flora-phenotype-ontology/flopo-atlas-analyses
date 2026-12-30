from mat import *
I,X,cls=load(); A=pd.read_parquet('data/sp.parquet').reset_index().dropna(subset=['fti','family','cont']); pos=pd.Series(I.index,index=I.taxon).reindex(A.taxon).values; Xa=X[pos]
nk=np.asarray(Xa.sum(0)).ravel(); keep=np.flatnonzero((nk>=100)&(nk<=len(A)-100)); M=Xa[:,keep].toarray().astype(float); g=pd.factorize(A.family)[0]
base=np.column_stack([spl(A.T_nat),spl(A.P_nat),spl(A.L_nat),np.log(A.n_nat),np.log(A.n_int),dum(A.cont)]); base_n=np.column_stack([np.log(A.n_nat),np.log(A.n_int),dum(A.cont)])
def slopes(y,C,idx):
    gg=pd.factorize(g[idx])[0]; Y=dem(y[idx],gg); X_=dem(M[idx],gg); C_=dem(C[idx],gg); Q,s,_=np.linalg.svd(C_,full_matrices=False); Q=Q[:,s>s[0]*1e-9]
    Y-=Q@(Q.T@Y); X_-=Q@(Q.T@X_); v=(X_**2).sum(0); return (X_*Y).sum(0)/np.where(v>5,v,np.nan)
rng=np.random.default_rng(0); half=rng.random(len(A))<.5; al=np.ones(len(A),bool); T=A.T_nat.values; Ti=A.T_int.values
def r(a,b): k=np.isfinite(a)&np.isfinite(b); return round(np.corrcoef(a[k],b[k])[0,1],3)
sn,si,sc=slopes(T,base_n,al),slopes(Ti,base_n,al),slopes(Ti,base,al)
print('species',len(A),'classes',len(keep)); print('same species: r(T_nat slope, T_int slope)',r(sn,si),'slope',round(np.polyfit(sn[np.isfinite(sn)],si[np.isfinite(sn)],1)[0],3),'; at fixed native climate',r(sn,sc))
print('disjoint halves of species: T_nat slope in one, T_int slope in other',r(slopes(T,base_n,half),slopes(Ti,base_n,~half)),'fixed native climate',r(slopes(T,base_n,half),slopes(Ti,base,~half)),r(slopes(T,base_n,~half),slopes(Ti,base,half)))
# never-introduced species as the native reference
intro=set(A.taxon); ref=(~I.taxon.isin(intro)&I.family.notna()&I.mat.notna()).values; J=I[ref]; gj=pd.factorize(J.family)[0]; y=dem(J.mat.values,gj)[:,0]; Xr=X[np.flatnonzero(ref)][:,keep].tocsc()
n=np.bincount(gj); S=sps.csr_matrix((np.ones(len(gj)),(gj,np.arange(len(gj)))),shape=(gj.max()+1,len(gj))); fc=(S@Xr).toarray(); var=np.asarray(Xr.sum(0)).ravel()-(fc**2/n[:,None]).sum(0); s_ref=(Xr.T@y)/np.where(var>5,var,np.nan)
obs=r(s_ref,sc); print('reference: species never introduced',ref.sum(),': r with T_int slopes',r(s_ref,si),'; at fixed native climate',obs)
# permutation: residual outcome shuffled within family (species as unit)
gg=g; Q,s,_=np.linalg.svd(dem(base,gg),full_matrices=False); Q=Q[:,s>s[0]*1e-9]; Y=dem(Ti,gg); Y-=Q@(Q.T@Y); X_=dem(M,gg); X_-=Q@(Q.T@X_); v=(X_**2).sum(0); v=np.where(v>5,v,np.nan); z=[]
for _ in range(200):
    o=np.argsort(gg,kind='stable'); q=np.lexsort((rng.random(len(gg)),gg)); yp=np.empty(len(gg)); yp[o]=Y[q,0]; z.append(r(s_ref,(yp@X_)/v))
z=np.array(z); print('permuted within family: mean',z.mean().round(3),'sd',z.std().round(3),'p',(1+(z>=obs).sum())/201)
pd.DataFrame(dict(label=cls.iloc[keep][[c for c in cls.columns if 'label' in c.lower() or 'name' in c.lower()][0]].values,n=nk[keep],native_ref=s_ref,native_same=sn,intro=si,intro_fixed=sc)).to_csv('out/g1.tsv',sep='\t',index=False)
