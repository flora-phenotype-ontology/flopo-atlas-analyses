from lib import *
S='dl/seebens/'; d=pd.read_csv(S+'dataset_public.csv',sep=';',dtype=str,encoding='latin-1'); t=pd.read_csv(S+'taxonomy_table_public.csv',dtype=str,low_memory=False,encoding='latin-1').drop_duplicates('taxonID')
d=d.merge(t[['taxonID','species','kingdom','phylum']],on='taxonID',how='left'); d=d[d.phylum=='Tracheophyta'].copy(); d['yr']=pd.to_numeric(d.firstRecordEvent.str.extract(r'(\d{4})')[0],errors='coerce'); d=d[d.yr.between(1500,2025)&d.species.notna()]; assert len(d)>1000
print('vascular plant records',len(d),'locations',d.location.nunique())
w=pd.read_csv('/mnt/data2/leechuck/flopoontology/local-corpora/wcvp/raw/wcvp_distribution.csv',sep='|',usecols=['area_code_l3','area']).dropna().drop_duplicates('area_code_l3'); dd=pd.read_parquet('data/dist.parquet'); mt=dd.drop_duplicates('area').set_index('area')[['mat','continent']]
norm=lambda s:s.str.lower().str.replace(r'[^a-z ]','',regex=True).str.replace(r'\b(is|islands?|the|rep|republic)\b','',regex=True).str.split().str.join(' ')
w['k']=norm(w.area); w['T']=w.area_code_l3.str.upper().map(mt['mat']); nm=w.dropna(subset=['T']).drop_duplicates('k').set_index('k')
multi={'united states':'ALA ARI ARK CAL COL CNT DEL FLA GEO IDA ILL INI IOW KAN KTY LOU MAI MAS MIC MIN MSI MSO MNT MRY NCA NDA NEB NEV NWH NWJ NWM NWY OHI OKL ORE PEN RHO SCA SDA TEN TEX UTA VER VRG WAS WIS WVA WYO','china':'CHC CHS CHN CHQ CHI CHM CHT','south africa':'CPP TVL OFS NAT','australia':'NSW NTA QLD SOA TAS VIC WAU','new zealand':'NZN NZS','mexico':'MXC MXE MXG MXN MXS MXT','canada':'ABT BRC MAN NBR NSC ONT QUE SAS','argentina':'AGE AGS AGW','brazil':'BZC BZE BZL BZN BZS','chile':'CLC CLN CLS','united kingdom':'GRB','great britain':'GRB','russia':'RUC RUE RUN RUS RUW','japan':'JAP','south korea':'KOR','taiwan':'TAI','czech republic':'CZE','czechia':'CZE','slovakia':'CZE','belgium':'BGM','hawaiian':'HAW','hawaii':'HAW','united states of america':'','usa':''}
multi['united states of america']=multi['usa']=multi['united states']; ad=w.set_index('area_code_l3')['T']; d['k']=norm(d.location)
multi.update({'czech':'CZE','bhutan':'EHM','estonia':'BLT','lithuania':'BLT','latvia':'BLT','indonesia':'JAW SUM BOR SUL MOL LSI NWG','sardinia':'SAR','corsica':'COR','democratic of congo':'ZAI','bermuda':'BER','hong kong':'CHS','tristan da cunha':'TDC','lord howe':'NFK','north korea':'KOR'})
def look(k):
    if k in multi: return ad.reindex(multi[k].split()).mean()
    return nm['T'].get(k,np.nan)
u=pd.Series({k:look(k) for k in d.k.unique()}); d['T']=d.k.map(u); miss=d[d['T'].isna()].location.value_counts(); print('unmatched locations',len(miss),'records',miss.sum(),miss.head(15).to_dict())
I=pd.read_parquet('/mnt/data2/leechuck/paper-h/intro/new/data/index.parquet').drop_duplicates('taxon').set_index('taxon'); I['w']=I.fti-I.groupby('family').fti.transform('mean'); tn=pd.read_parquet('data/sp.parquet').T_nat
d=d.dropna(subset=['T']); d['fti']=d.species.map(I.fti); d['w']=d.species.map(I.w); d['tn']=d.species.map(tn); d=d.dropna(subset=['fti','tn']).sort_values('yr').drop_duplicates(['species','k']); d['p']=pd.cut(d.yr,[1499,1799,1899,1949,1979,2025],labels=['1500-1799','1800-1899','1900-1949','1950-1979','1980-2025'])
print('records used',len(d),'species',d.species.nunique(),'locations',d.k.nunique()); rng=np.random.default_rng(0)
def slope(g,v): x=g['T'].values; return np.polyfit(x,g[v].values,1)[0]
L={k:g for k,g in d.groupby('k')}; ks=list(L)
for v in ('fti','w','tn'):
    M=d.groupby(['p','k'],observed=True).agg(n=('fti','size'),y=(v,'mean'),T=('T','first')).reset_index(); M=M[M.n>=5]; row=[]
    for p,g in M.groupby('p',observed=True):
        W=np.sqrt(np.minimum(g.n,50)); b=[np.polyfit(g['T'].values[j],g.y.values[j],1,w=W.values[j])[0] for j in (rng.integers(0,len(g),len(g)) for _ in range(500))]; row.append((p,len(g),int(g.n.sum()),round(np.polyfit(g['T'],g.y,1,w=W)[0],3),np.quantile(b,[.025,.975]).round(3).tolist()))
    print(v,row)
# within location: does T x time differ; location effects, clustered by location
g=pd.factorize(d.k)[0]; yr=(d.yr.values-1900)/100; Tz=d['T'].values-d['T'].mean()
for v in ('fti','w','tn'):
    X=dem(np.column_stack([Tz*yr,yr]),g); y=dem(d[v].values,g)[:,0]; XtX=np.linalg.inv(X.T@X); b=XtX@X.T@y; e=y-X@b; sc=np.zeros((g.max()+1,2)); np.add.at(sc,g,X*e[:,None]); se=np.sqrt(np.diag(XtX@sc.T@sc@XtX)); print('T x century',v,'b',b[0].round(4),'se',se[0].round(4),'z',(b[0]/se[0]).round(2))

# direct test: before 1900 against after 1950 on the same locations (>=5 records in each), locations resampled
for v in ('fti','w','tn'):
    e=d[d.yr<1900].groupby('k')[v].agg(['mean','size']); l=d[d.yr>=1950].groupby('k')[v].agg(['mean','size']); m=e.join(l,lsuffix='e',rsuffix='l').dropna(); m=m[(m.sizee>=5)&(m.sizel>=5)]; x=u.reindex(m.index).values
    f=lambda j:(np.polyfit(x[j],m.meane.values[j],1)[0],np.polyfit(x[j],m.meanl.values[j],1)[0]); o=f(np.arange(len(m))); B=np.array([f(rng.integers(0,len(m),len(m))) for _ in range(2000)]); D=B[:,0]-B[:,1]
    print('same locations',v,len(m),'before 1900',round(o[0],3),'after 1950',round(o[1],3),'difference',round(o[0]-o[1],3),np.quantile(D,[.025,.975]).round(3).tolist(),'share<=0',(D<=0).mean())
