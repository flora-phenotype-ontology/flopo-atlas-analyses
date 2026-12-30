from mat import *
import sys
PART=sys.argv[1]
I,X,cls=load(); w=pd.read_parquet('data/dist.parquet'); A=pd.read_parquet('data/sp.parquet'); w['i']=pd.Series(I.index,index=I.taxon).reindex(w.taxon).values; w=w[w.i.notna()]; w['i']=w.i.astype(int); w['T_nat']=A.T_nat.reindex(w.taxon).values
nk=np.asarray(X.sum(0)).ravel(); keep=np.flatnonzero((nk>=200)&(nk<=.9*X.shape[0])); K=X[:,keep]
a=w[w.introduced==1]; b=w[w.introduced==0]; k=sorted(set(a.area.value_counts()[lambda s:s>=50].index)&set(b.area.value_counts()[lambda s:s>=200].index)); ai={c:j for j,c in enumerate(k)}; a=a[a.area.isin(k)]; b=b[b.area.isin(k)]
ct=w.drop_duplicates('area').set_index('area').loc[k]; T=ct.mat.values; con=pd.factorize(ct.continent)[0]; nc=len(k)
def comp(d,i): 
    S=sps.csr_matrix((np.ones(len(d),np.float32),(d.area.map(ai).values,i)),shape=(nc,len(I))); return (S@K).toarray()
nN=b.area.map(ai).value_counts().sort_index().values; nA=a.area.map(ai).value_counts().sort_index().values
CN=comp(b,b.i.values); CA=comp(a,a.i.values)
def pd_(M): q=(M**2).sum(1); D=q[:,None]+q[None]-2*M@M.T; return np.sqrt(np.clip(D[np.triu_indices(nc,1)],0,None)/M.shape[1])
def both(CA): return (CN+CA)/(nN+nA)[:,None]
d0=pd_(CN/nN[:,None]); d1=pd_(both(CA)); print('countries',nc,'classes',len(keep),'records nat/int',len(b),len(a)); print('G3 distance native',d0.mean().round(5),'with introduced',d1.mean().round(5),'change %',round(100*(d1.mean()/d0.mean()-1),2),'share of pairs closer',(d1<d0).mean().round(3))
u=np.unique(a.i.values); KU=K[u].toarray().astype(np.float32); loc=np.zeros(len(I),int); loc[u]=np.arange(len(u)); ar=a.area.map(ai).values
def compA(i): return sps.csr_matrix((np.ones(len(i),np.float32),(ar,loc[i])),shape=(nc,len(u)))@KU
assert np.abs(compA(a.i.values)-CA).max()<1e-3
rng=np.random.default_rng(0 if PART=='g4' else int(PART)); fti=I.fti.values; ln=lambda v:np.polyfit(T,v,1)[0]; W=np.column_stack([T,np.ones(nc)])
mn=lambda d,i,n:np.bincount(d.area.map(ai).values,fti[i],nc)/n
sN,sA=ln(mn(b,b.i.values,nN)),ln(mn(a,a.i.values,nA)); print('G4 slope of mean form index on temperature: native',sN.round(4),'introduced',sA.round(4),'r',np.corrcoef(T,mn(b,b.i.values,nN))[0,1].round(3),np.corrcoef(T,mn(a,a.i.values,nA))[0,1].round(3))
wc=[]
for z in range(con.max()+1):
    m=con==z
    if m.sum()>=8: wc.append((ct.continent.values[m][0],int(m.sum()),np.polyfit(T[m],mn(b,b.i.values,nN)[m],1)[0].round(3),np.polyfit(T[m],mn(a,a.i.values,nA)[m],1)[0].round(3)))
print('by continent (native, introduced)',wc)
# random assignment: permute species over introduction records; climate-matched: permute within 40 bins of native temperature
q=pd.qcut(a.T_nat.rank(method='first'),200,labels=False).values
R={'random':[], 'native climate':[]}; DD={'random':[], 'native climate':[]}
for it in range(1000 if PART=='g4' else 50):
    for nm,grp in (('random',np.zeros(len(a),int)),('native climate',q)):
        o=np.argsort(grp,kind='stable'); p=np.lexsort((rng.random(len(a)),grp)); i=np.empty(len(a),int); i[o]=a.i.values[p]; R[nm].append(ln(mn(a,i,nA)))
        if PART!='g4': DD[nm].append(pd_(both(compA(i))).mean())
if PART!='g4':
    np.savez('out/g3_%s.npz'%PART,d0=d0.mean(),d1=d1.mean(),rand=DD['random'],clim=DD['native climate']); sys.exit()
for nm in R: print(nm,'G4 slope',np.mean(R[nm]).round(4),'sd',np.std(R[nm]).round(4))
bs=[]; 
for _ in range(500): j=rng.integers(0,nc,nc); bs.append((np.polyfit(T[j],mn(b,b.i.values,nN)[j],1)[0],np.polyfit(T[j],mn(a,a.i.values,nA)[j],1)[0]))
bs=np.array(bs); print('country bootstrap 95%: native',np.quantile(bs[:,0],[.025,.975]).round(3),'introduced',np.quantile(bs[:,1],[.025,.975]).round(3),'ratio',np.quantile(bs[:,1]/bs[:,0],[.025,.975]).round(3))
pd.DataFrame(dict(area=k,T=T,continent=ct.continent.values,nat=mn(b,b.i.values,nN),intro=mn(a,a.i.values,nA),n_nat=nN,n_int=nA)).to_csv('out/g4.tsv',sep='\t',index=False)
