"""H4 time. (a) gap by period of the first list of the species in the region; (b) among grown-only pairs, is the form
mismatch larger for species grown for more than a century without establishing than for species first listed from 1990;
(c) the within-species model by period; (d) dated first records (Seebens) of grown-and-established species.
Tables out/h4_time_slopes.tsv, out/h4_time_mismatch.tsv, out/h4_time_within.tsv, out/h4_firstrecords.tsv."""
from lib import *
import d_within_lib as W
P=pairs(); per=[('first listed before 1900',P.y0<1900),('first listed 1900-1949',P.y0.between(1900,1949)),('first listed 1950-1989',P.y0.between(1950,1989)),('first listed 1990 or later',P.y0>=1990),('first listed before 1950',P.y0<1950)]
rows=[]
for lab,f in per:
    for col in ['fti','fti_gen']:
        try: rows.append(gap_row(f'{lab} | {col}',std_sets(P[f],col)))
        except Exception as e: rows.append(dict(test=f'{lab} | {col}',regions=0))
# same regions, early against late
for col in ['fti','fti_gen']:
    e=std_sets(P[P.y0<1950],col,native=False); l=std_sets(P[P.y0>=1990],col,native=False)
    s={'early grown only':e['grown only'],'early established':e['grown and established'],'late grown only':l['grown only'],'late established':l['grown and established']}
    d,ks,ob,B,BB=slopes(s); r=dict(test=f'same regions: first listed before 1950 against 1990 or later | {col}',regions=len(d),blocks=d.l2.nunique()); r.update({'slope '+k:o for k,o in zip(ks,ob)})
    for nm,v,vb in [('gap early',B[:,1]-B[:,0],BB[:,1]-BB[:,0]),('gap late',B[:,3]-B[:,2],BB[:,3]-BB[:,2]),('grown only early minus late',B[:,0]-B[:,2],BB[:,0]-BB[:,2]),('established early minus late',B[:,1]-B[:,3],BB[:,1]-BB[:,3])]:
        r[nm]=v.mean(); r[nm+' lo']=q(v)[0]; r[nm+' hi']=q(v)[1]; r[nm+' lo (blocks)']=q(vb)[0]; r[nm+' hi (blocks)']=q(vb)[1]
    rows.append(r)
save(rows,'h4_time_slopes.tsv')
# (b) mismatch among grown-only pairs by time in cultivation; region effects; two-way clustered
rows=[]
for lab,early,late in [('before 1900 against 1990 or later',P.y0<1900,P.y0>=1990),('before 1950 against 1990 or later',P.y0<1950,P.y0>=1990)]:
    for cls,ce in [('grown only',0),('grown and established',1)]:
        Q=P[(early|late)&(P.est==ce)].copy(); Q['early']=(Q.y0<1950).astype(float); Q=Q[Q.groupby('area').early.transform('nunique')>1]
        g1=pd.factorize(Q.taxon)[0]; g2=pd.factorize(Q.area)[0]
        for out,v in [('form mismatch |fti - T| (C)',np.abs(Q.fti-Q.mat)),('home mismatch |Th - T| (C)',np.abs(Q.Th-Q.mat)),('form mismatch at fixed home mismatch',None),('form index minus T, signed (C)',Q.fti-Q.mat)]:
            if v is None: M=W.demean1(np.column_stack([np.abs(Q.fti-Q.mat),Q.early,np.abs(Q.Th-Q.mat)]),g2)
            else: M=W.demean1(np.column_stack([v,Q.early]),g2)
            b,se=W.ols2(M[:,0],M[:,1:],g1,g2); rows.append(dict(comparison=lab,cls=cls,outcome=out,pairs=len(Q),early_pairs=int(Q.early.sum()),species=Q.taxon.nunique(),regions=Q.area.nunique(),early_minus_late=b[0],se_twoway=se[0],z=b[0]/se[0]))
pd.DataFrame(rows).to_csv(G+'out/h4_time_mismatch.tsv',sep='\t',index=False,float_format='%.4g'); print(pd.DataFrame(rows).round(3).to_string())
# (c) within-species model by period of first list, and with an interaction
rows=[]
for lab,f in [('first listed before 1950',P.y0<1950),('first listed 1950-1989',P.y0.between(1950,1989)),('first listed 1990 or later',P.y0>=1990)]:
    Q=W.prep(P[f]); rows+=W.run(Q,['form','home','other'],'primary model, '+lab)
Q=W.prep(P); t=W.terms(Q); c=(2020-Q.y0.values.clip(1800,2020))/100
rows+=W.run(Q,['form','home','other','form_x_time','home_x_time','time'],'primary model with centuries since first list (interaction)',extra={'form_x_time':t['form']*c,'home_x_time':t['home']*c,'time':c})
save(rows,'h4_time_within.tsv')
# (d) dated first records of the established species (Seebens et al.), locations that are one botanical country
Sd='/mnt/data2/leechuck/paper-h/intro/dl/seebens/'; d=pd.read_csv(Sd+'dataset_public.csv',sep=';',dtype=str,encoding='latin-1'); t=pd.read_csv(Sd+'taxonomy_table_public.csv',dtype=str,low_memory=False,encoding='latin-1').drop_duplicates('taxonID')
d=d.merge(t[['taxonID','species','phylum']],on='taxonID',how='left'); d=d[d.phylum=='Tracheophyta'].copy(); d['yr']=pd.to_numeric(d.firstRecordEvent.str.extract(r'(\d{4})')[0],errors='coerce'); d=d[d.yr.between(1500,2025)&d.species.notna()]
w=pd.read_csv('/mnt/data2/leechuck/flopoontology/local-corpora/wcvp/raw/wcvp_distribution.csv',sep='|',usecols=['area_code_l3','area']).dropna().drop_duplicates('area_code_l3')
norm=lambda s:s.str.lower().str.replace(r'[^a-z ]','',regex=True).str.replace(r'\b(is|islands?|the|rep|republic)\b','',regex=True).str.split().str.join(' ')
w['k']=norm(w.area); nm=w.drop_duplicates('k').set_index('k').area_code_l3.str.upper(); nm=pd.concat([nm,pd.Series({'united kingdom':'GRB','great britain':'GRB','japan':'JAP','south korea':'KOR','taiwan':'TAI','czech republic':'CZE','czechia':'CZE','belgium':'BGM','hawaiian':'HAW','hawaii':'HAW','sardinia':'SAR','corsica':'COR','bermuda':'BER'})]); nm=nm[~nm.index.duplicated()]
d['area']=norm(d.location).map(nm); d=d.dropna(subset=['area']).sort_values('yr').drop_duplicates(['species','area']); fr=d.set_index(['species','area']).yr
P['fr']=fr.reindex(pd.MultiIndex.from_frame(P[['taxon','area']])).values; E=P[(P.est==1)&P.fr.notna()]; print('established pairs with a dated first record',len(E),'regions',E.area.nunique())
rows=[]
for col in ['fti','fti_gen']:
    s={'grown only':region_means(P[P.est==0],col),'established, first record before 1900':region_means(E[E.fr<1900],col,10),'established, first record 1900-1949':region_means(E[E.fr.between(1900,1949)],col,10),'established, first record 1950 or later':region_means(E[E.fr>=1950],col,10)}
    dd,ks,ob,B,BB=slopes(s); r=dict(test=col,regions=len(dd),blocks=dd.l2.nunique()); r.update({'slope '+k:o for k,o in zip(ks,ob)})
    for k,j in [('before 1900 minus 1950 or later',(1,3)),('before 1900 minus grown only',(1,0)),('1950 or later minus grown only',(3,0))]:
        v=B[:,j[0]]-B[:,j[1]]; vb=BB[:,j[0]]-BB[:,j[1]]; r[k]=ob[j[0]]-ob[j[1]]; r[k+' lo']=q(v)[0]; r[k+' hi']=q(v)[1]; r[k+' lo (blocks)']=q(vb)[0]; r[k+' hi (blocks)']=q(vb)[1]
    rows.append(r)
# lag: years from first list to first record, against mismatch (established pairs with both dates)
E2=E[E.y0<1990].copy(); E2['lag']=E2.fr-E2.y0
save(rows,'h4_firstrecords.tsv')
