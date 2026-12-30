from lib import *
I=pd.read_parquet('/mnt/data2/leechuck/paper-h/intro/new/data/index.parquet').drop_duplicates('taxon').set_index('taxon'); I['w']=I.fti-I.groupby('family').fti.transform('mean')
w=pd.read_parquet('data/dist.parquet').merge(I[['fti','w','family']],left_on='taxon',right_index=True).dropna(subset=['family']); nat=w[w.introduced==0]
w['home']=pd.MultiIndex.from_frame(w[['taxon','continent']]).isin(pd.MultiIndex.from_frame(nat[['taxon','continent']].drop_duplicates())); tn=nat.groupby('taxon').mat.mean()
rng=np.random.default_rng(0)
for nm,a in (('all',w[w.introduced==1]),('other continents',w[(w.introduced==1)&~w.home])):
    a=a[a.taxon.isin(tn.index)]; k=np.intersect1d(a.area.value_counts()[lambda s:s>=50].index,nat.area.value_counts()[lambda s:s>=200].index); a=a[a.area.isin(k)]; b=nat[nat.area.isin(k)]
    ar=pd.Categorical(a.area,k).codes; T=w.drop_duplicates('area').set_index('area').mat.loc[k].values; tc=T-T.mean(); n=np.bincount(ar); q=pd.qcut(tn.reindex(a.taxon).rank(method='first'),200,labels=False).values; fam=pd.factorize(a.family)[0]
    for v in ('fti','w'):
        s=lambda x:(np.bincount(ar,x)/n)@tc/(tc@tc); nb=b.groupby('area')[v].mean().loc[k].values@tc/(tc@tc); x=a[v].values; r=[]
        for g in (np.zeros(len(a),int),q,fam):
            o=np.argsort(g,kind='stable'); z=[]
            for _ in range(200): y=np.empty(len(x)); y[o]=x[np.lexsort((rng.random(len(x)),g))]; z.append(s(y))
            r.append((round(np.mean(z),4),round(np.std(z),4)))
        J=rng.integers(0,len(T),(1000,len(T))); mb=b.groupby('area')[v].mean().loc[k].values; ma=np.bincount(ar,x)/n; rt=[np.polyfit(T[j],ma[j],1)[0]/np.polyfit(T[j],mb[j],1)[0] for j in J]
        print(nm,'form index' if v=='fti' else 'within family',dict(countries=len(k),species=a.taxon.nunique(),native=round(nb,4),introduced=round(s(x),4),ratio=round(s(x)/nb,2),ratio95=np.quantile(rt,[.025,.975]).round(2).tolist(),random=r[0],native_climate=r[1],within_families=r[2]))
