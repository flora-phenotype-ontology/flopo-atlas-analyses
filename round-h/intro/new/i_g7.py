from lib import *
I=pd.read_parquet('/mnt/data2/leechuck/paper-h/intro/new/data/index.parquet').drop_duplicates('taxon').set_index('taxon'); I['w']=I.fti-I.groupby('family').fti.transform('mean')
rg=pd.read_csv('/mnt/data2/leechuck/flopoontology/local-corpora/wcvp/raw/wcvp_distribution.csv',sep='|',usecols=['region_code_l2','area_code_l3']).dropna().drop_duplicates(); rg=rg.assign(a=rg.area_code_l3.str.upper()).drop_duplicates('a').set_index('a').region_code_l2
w=pd.read_parquet('data/dist.parquet').merge(I[['fti','w','family']],left_on='taxon',right_index=True).dropna(subset=['family']); nat=w[w.introduced==0]
w['home']=pd.MultiIndex.from_frame(w[['taxon','continent']]).isin(pd.MultiIndex.from_frame(nat[['taxon','continent']].drop_duplicates())); a=w[(w.introduced==1)&~w.home]
k=np.intersect1d(a.area.value_counts()[lambda s:s>=50].index,nat.area.value_counts()[lambda s:s>=200].index); ct=w.drop_duplicates('area').set_index('area').loc[k]; T=ct.mat.values; con=ct.continent.values; r2=rg.reindex(k).values
rng=np.random.default_rng(0); sl=lambda x,y:np.polyfit(x,y,1)[0]
for v in ('fti','w'):
    N=nat.groupby('area')[v].mean().loc[k].values; A=a.groupby('area')[v].mean().loc[k].values; u=np.unique(r2); ix=[np.flatnonzero(r2==x) for x in u]; R=[]
    cm=lambda z,c:z-pd.Series(z).groupby(c).transform('mean').values; Tc,Nc,Ac=(cm(z,con) for z in (T,N,A)); W=[]; S=[]; SW=[]
    for _ in range(2000):
        j=np.concatenate([ix[q] for q in rng.integers(0,len(u),len(u))]); R.append(sl(T[j],A[j])/sl(T[j],N[j])); S.append(sl(T[j],A[j])); W.append(sl(Tc[j],Ac[j])/sl(Tc[j],Nc[j])); SW.append(sl(Tc[j],Ac[j]))
    q=lambda z:np.quantile(z,[.025,.975]).round(3).tolist()
    print(v,'countries',len(k),'regions',len(u),'introduced slope',round(sl(T,A),4),q(S),'ratio',round(sl(T,A)/sl(T,N),2),q(R)); print('   within continents: introduced slope',round(sl(Tc,Ac),4),q(SW),'native',round(sl(Tc,Nc),4),'ratio',round(sl(Tc,Ac)/sl(Tc,Nc),2),q(W))
    print('   leave one continent out, ratio',{c:round(sl(T[con!=c],A[con!=c])/sl(T[con!=c],N[con!=c]),2) for c in np.unique(con)})
