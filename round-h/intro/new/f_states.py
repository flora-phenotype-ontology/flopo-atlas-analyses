from lib import *
import sys, scipy.sparse as sps
SRC=sys.argv[1]; D='/mnt/data2/leechuck/paper-g/f/climlink/data/'
if SRC=='flora': L=pd.read_parquet(D+'labels.parquet',columns=['taxon','trait','allowed']).rename(columns={'allowed':'value'}); L=L[~L.value.str.contains('|',regex=False)]
else:
    L=pd.read_parquet(D+'pred.parquet',columns=['taxon','trait','value','expected_accuracy','flora_value']); L=L[(L.expected_accuracy>=.7)&(L.flora_value.isna()|(L.flora_value.astype(str)==''))]
L=L.drop_duplicates(['taxon','trait']); print(SRC,'labels',len(L),'species',L.taxon.nunique(),'traits',L.trait.nunique())
w=pd.read_parquet('data/dist.parquet'); nat=w[w.introduced==0]; w['home']=pd.MultiIndex.from_frame(w[['taxon','continent']]).isin(pd.MultiIndex.from_frame(nat[['taxon','continent']].drop_duplicates()))
b=w[w.introduced==0]; a0=w[w.introduced==1]; A2={'all introduced':a0,'other continents only':a0[~a0.home]}
ct=w.drop_duplicates('area').set_index('area'); rng=np.random.default_rng(0)
tn=pd.factorize(L.taxon); tax=tn[1]; ti=pd.Series(np.arange(len(tax)),index=tax); L['i']=tn[0]
vc=L.groupby(['trait','value']).size(); vc=vc[vc>=300]; print('states',len(vc))
areas=ct.index; ai=pd.Series(np.arange(len(areas)),index=areas)
def S(d): d=d[d.taxon.isin(ti.index)]; return sps.csr_matrix((np.ones(len(d)),(ai.reindex(d.area).values,ti.reindex(d.taxon).values)),shape=(len(areas),len(tax)))
B=S(b); AA={k:S(v) for k,v in A2.items()}
H=[];Tr=[]
for t,g in L.groupby('trait'):
    z=np.zeros(len(tax)); z[g.i.values]=1; Tr.append((t,z))
tr={t:z for t,z in Tr}; O=np.column_stack([tr[t] for t,v in vc.index]); V=np.column_stack([np.bincount(L.i.values[(L.trait.values==t)&(L.value.values==v)],minlength=len(tax)) for t,v in vc.index]).astype(float)
def share(M,mn): n=M@O; return np.where(n>=mn,(M@V)/np.maximum(n,1),np.nan)
T=ct.mat.values; con=pd.factorize(ct.continent)[0]
def sl(Y,T): 
    k=np.isfinite(Y)&np.isfinite(T)[:,None]; n=k.sum(0); y=np.where(k,Y,0); x=np.where(k,T[:,None],0); mx=x.sum(0)/n; my=y.sum(0)/n; xc=np.where(k,T[:,None]-mx,0); s=(xc*np.where(k,Y-my,0)).sum(0)/(xc**2).sum(0); return np.where(n>=30,s,np.nan)
def cmp(x,y): k=np.isfinite(x)&np.isfinite(y); x,y=x[k]*100,y[k]*100; return dict(states=int(k.sum()),r=round(np.corrcoef(x,y)[0,1],3),slope=round((x@y)/(x@x),3),same_sign=round((np.sign(x)==np.sign(y)).mean(),3))
Yn=share(B,50); sn=sl(Yn,T); out=[]
for nm,M in AA.items():
    Ya=share(M,20); sa=sl(Ya,T); obs=cmp(sn,sa); print(nm,obs)
    pl=[]
    for _ in range(200):
        Tp=T.copy()
        for c in np.unique(con): j=np.flatnonzero(con==c); Tp[j]=T[rng.permutation(j)]
        pl.append(cmp(sn,sl(Ya,Tp))['slope'])
    print('  placebo within-continent shuffle: slope mean',np.mean(pl).round(3),'sd',np.std(pl).round(3),'max',np.max(pl).round(3))
    out.append(pd.DataFrame(dict(set=nm,trait=[t for t,v in vc.index],value=[v for t,v in vc.index],nat=sn*100,intro=sa*100)))
    oc=ct.continent.values
    for hem,cs in (('recipient Old World',['EUROPE','AFRICA','ASIA-TEMPERATE','ASIA-TROPICAL']),('recipient New World',['NORTHERN AMERICA','SOUTHERN AMERICA'])):
        m=np.isin(oc,cs); print('  ',hem,cmp(sl(Yn[m],T[m]),sl(Ya[m],T[m])),'; native slopes of the other hemisphere',cmp(sl(Yn[~m],T[~m]),sl(Ya[m],T[m])))
d=pd.concat(out); d.to_csv(f'out/g5_{SRC}.tsv',sep='\t',index=False)
x=d[d.set=='other continents only'].dropna(); print(x.reindex(x.nat.abs().sort_values(ascending=False).index).head(16).round(2).to_string(index=False))
