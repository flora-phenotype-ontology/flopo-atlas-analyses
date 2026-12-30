"""B: flower size and native range. B0 printed values, B2 range measures, B3 simple explanations, B4 latitude and islands, B6 link to attention. -> out/b_*.tsv"""
import numpy as np, pandas as pd
from lib import *
b=load(); C0=controls(b); CB=C0.drop(columns=['a','a2']); CP=CB[[c for c in CB if c in('abslat','l2') or c.startswith('src_')]]   # CP = pilot model (latitude, sources)
SZ=['petal_length','flower_diameter','leaf_length','height','n_flowers','seed_length','fruit_length']; X={v:b[v]/L2 for v in SZ}
Y=np.log2(b.nat); l2=lambda s:np.log2(s+1)
def row(tag,trait,out,y,x,ctrl,sub=None):
    n,ng,be,se,z=one(b,y,x,ctrl,sub); return dict(test=tag,trait=trait,outcome=out,n=n,genera=ng,b=be,se=se,z=z)
def save(rows,name):
    r=pd.DataFrame(rows); r.to_csv(P+'out/'+name,sep='\t',index=False,float_format='%.4g'); print('\n==',name); print(r.round(3).to_string()); return r
# B0
rows=[]
for v in SZ:
    rows.append(row('species value, pilot model',v,'log2 countries',Y,X[v],CP)); rows.append(row('species value',v,'log2 countries',Y,X[v],CB))
    if v+'_lo' in b:
        rows.append(row('printed low value',v,'log2 countries',Y,b[v+'_lo']/L2,CB)); rows.append(row('printed high value',v,'log2 countries',Y,b[v+'_hi']/L2,CB))
        rows.append(row('species value, statements and sources in model',v,'log2 countries',Y,X[v],pd.concat([CB,b[[v+'_st',v+'_ns']]],axis=1)))
        rows.append(row('species with one statement',v,'log2 countries',Y,X[v],CB,b[v+'_st']==1))
        rows.append(row('printed span (high-low, doublings) on range; x = log2 countries',v,'span',(b[v+'_hi']-b[v+'_lo'])/L2,Y,CB))
        rows.append(row('number of statements on range; x = log2 countries',v,'statements',b[v+'_st'],Y,CB))
save(rows,'b0_printed.tsv')
# B2
OUT={'log2 countries':Y,'log2 summed area':np.log2(b.area_km2),'latitudinal extent (deg)':b.lat_span,'log2 (extent+1)':l2(b.lat_span),'log2 level-2 regions':np.log2(b.n_regions),'more than one country (0/1)':(b.nat>1).astype(float),'log2 countries incl. introduced':np.log2(b.nat+b.intr)}
rows=[]
for v in SZ:
    for o,y in OUT.items(): rows.append(row('range measure',v,o,y,X[v],CB))
    rows.append(row('area at equal number of countries',v,'log2 summed area',OUT['log2 summed area'],X[v],pd.concat([CB,Y.rename('ny'),(Y**2).rename('ny2')],axis=1)))
save(rows,'b2_measures.tsv')
# B3
rows=[]; lab=pd.read_parquet('/mnt/data2/leechuck/paper-g/f/morphospace/data/labels.parquet')
for v in ['petal_length','flower_diameter']:
    x=X[v]; HL=b[['height','leaf_length']]
    rows.append(row('base',v,'log2 countries',Y,x,CB)); rows.append(row('+ height, leaf length',v,'log2 countries',Y,x,pd.concat([CB,HL],axis=1)))
    rows.append(row('same species, without height and leaf',v,'log2 countries',Y,x,CB,HL.notna().all(axis=1)))
    rows.append(row('relative size: flower minus leaf length',v,'log2 countries',Y,(b[v]-b.leaf_length)/L2,CB)); rows.append(row('relative size: flower minus height',v,'log2 countries',Y,(b[v]-b.height)/L2,CB))
    rows.append(row('+ annual (floras)',v,'log2 countries',Y,x,pd.concat([CB,b.annual],axis=1))); rows.append(row('same species without annual',v,'log2 countries',Y,x,CB,b.annual.notna()))
    rows.append(row('annuals (floras)',v,'log2 countries',Y,x,CB,b.annual>=0.5)); rows.append(row('perennials (floras)',v,'log2 countries',Y,x,CB,b.annual==0))
    lf=b.lifeform.fillna('').str.lower(); rows.append(row('WCVP annual',v,'log2 countries',Y,x,CB,lf.str.contains('annual'))); rows.append(row('WCVP not annual, herb',v,'log2 countries',Y,x,CB,~lf.str.contains('annual')&(b.woody_wcvp==0))); rows.append(row('WCVP woody',v,'log2 countries',Y,x,CB,b.woody_wcvp==1))
    APO='Taraxacum Hieracium Pilosella Rubus Alchemilla Sorbus Crataegus Cotoneaster Amelanchier Limonium Potentilla Poa Antennaria Boechera Calamagrostis Erigeron Ranunculus Rosa Salix Quercus Citrus'.split()
    rows.append(row('without hybrid-rich and apomictic genera',v,'log2 countries',Y,x,CB,~b.genus.isin(APO))); rows.append(row('hybrid-rich and apomictic genera only',v,'log2 countries',Y,x,CB,b.genus.isin(APO)))
    WIND='Poaceae Cyperaceae Juncaceae Fagaceae Betulaceae Juglandaceae Casuarinaceae Myricaceae Nothofagaceae Typhaceae Restionaceae Pinaceae Cupressaceae Podocarpaceae Araucariaceae Taxaceae'.split()
    rows.append(row('wind-pollinated families (control)',v,'log2 countries',Y,x,CB,b.family.isin(WIND))); rows.append(row('all other families',v,'log2 countries',Y,x,CB,~b.family.isin(WIND)))
    for band,s in [('<23.5',b.abslat<23.5),('23.5-40',(b.abslat>=23.5)&(b.abslat<40)),('>=40',b.abslat>=40)]: rows.append(row('latitude '+band,v,'log2 countries',Y,x,CB,s))
    one_c=~b.conts.fillna('').str.contains(r'\|')
    for cont in sorted(b.conts[one_c].dropna().unique()): rows.append(row('continent: '+cont,v,'log2 countries',Y,x,CB,one_c&(b.conts==cont)))
    for yr,s in [('described before 1850',b.year0<1850),('1850-1949',(b.year0>=1850)&(b.year0<1950)),('from 1950',b.year0>=1950)]: rows.append(row(yr,v,'log2 countries',Y,x,CB,s))
    rows.append(row('+ year of description',v,'log2 countries',Y,x,pd.concat([CB,b.year0],axis=1)))
    rows.append(row('+ specimens (log2)',v,'log2 countries',Y,x,pd.concat([CB,l2(b.n_spec).rename('sp'),(l2(b.n_spec)**2).rename('sp2')],axis=1)))
    rows.append(row('family effects, genus clustered',v,'log2 countries',*one(b,Y,x,CB,fe='family',cl='genus')[0:0])) if 0 else None
    n,ng,be,se,z=one(b,Y,x,CB,fe='family',cl='family'); rows.append(dict(test='family effects instead of genus',trait=v,outcome='log2 countries',n=n,genera=ng,b=be,se=se,z=z))
    n,ng,be,se,z=one(b,Y,x,CB,cl='genus'); rows.append(dict(test='errors clustered by genus',trait=v,outcome='log2 countries',n=n,genera=ng,b=be,se=se,z=z))
rows=[r for r in rows if r]
# display: petal and number of flowers jointly
J=pd.DataFrame({'petal_length':X['petal_length'],'n_flowers':X['n_flowers']})
for (v,n,ng,be,se,z) in fit(b,Y,J,CB): rows.append(dict(test='petal and number of flowers jointly',trait=v,outcome='log2 countries',n=n,genera=ng,b=be,se=se,z=z))
J=pd.DataFrame({'petal_length':X['petal_length'],'n_flowers':X['n_flowers'],'height':X['height'],'leaf_length':X['leaf_length']})
for (v,n,ng,be,se,z) in fit(b,Y,J,CB): rows.append(dict(test='petal, number of flowers, height, leaf jointly',trait=v,outcome='log2 countries',n=n,genera=ng,b=be,se=se,z=z))
J=pd.DataFrame({v:X[v] for v in ['petal_length','height','leaf_length','fruit_length','seed_length']})
for (v,n,ng,be,se,z) in fit(b,Y,J,CB): rows.append(dict(test='five sizes jointly',trait=v,outcome='log2 countries',n=n,genera=ng,b=be,se=se,z=z))
save(rows,'b3_simple.tsv')
# floras
S=b.sources.str.get_dummies('|'); rows=[]
for s in S.sum().sort_values(ascending=False).index:
    if S[s].sum()<800: continue
    k=S[s]==1; cc=CB[[c for c in CB if not c.startswith('src_')]]; r=row('species in flora '+s,'petal_length','log2 countries',Y,X['petal_length'],cc,k)
    kk=k&b.petal_length.notna(); g=b.genus[kk]; gm=g.map(g.value_counts())>1; yy=Y[kk][gm]
    r.update(species_with_petal=int(kk.sum()),share_one_country=float((b.nat[kk]==1).mean()),sd_range_within_genus=float((yy-yy.groupby(g[gm]).transform('mean')).std()),sd_petal_within_genus=float((X['petal_length'][kk][gm]-X['petal_length'][kk][gm].groupby(g[gm]).transform('mean')).std()),median_lat=float(b.abslat[kk].median()))
    r2=row('x','petal_length','log2 summed area',np.log2(b.area_km2),X['petal_length'],cc,k); r.update(b_area=r2['b'],z_area=r2['z'])
    r3=row('x','petal_length','x',Y,X['petal_length'],cc,k&(S.sum(axis=1)==1)); r.update(n_only_this_flora=r3['n'],b_only=r3['b'],z_only=r3['z'])
    r4=row('x','leaf_length','x',Y,X['leaf_length'],cc,k); r.update(b_leaf=r4['b'],z_leaf=r4['z']); r5=row('x','height','x',Y,X['height'],cc,k); r.update(b_height=r5['b'],z_height=r5['z'])
    rows.append(r)
F=save(rows,'b3_floras.tsv'); F=F.dropna(subset=['se']); F=F[F.se>0]; w=1/F.se**2; bm=(w*F.b).sum()/w.sum(); Q=(w*(F.b-bm)**2).sum()
from scipy import stats
pd.DataFrame([dict(floras=len(F),pooled_b=bm,pooled_z=bm*np.sqrt(w.sum()),Q=Q,df=len(F)-1,p=stats.chi2.sf(Q,len(F)-1),negative=int((F.b<0).sum()))]).to_csv(P+'out/b3_floras_heterogeneity.tsv',sep='\t',index=False,float_format='%.4g'); print('Q',Q,len(F)-1,stats.chi2.sf(Q,len(F)-1),bm,(F.b<0).sum())
# B4 latitude interaction and islands
rows=[]
for v in ['petal_length','flower_diameter','leaf_length','height']:
    lc=(b.abslat-b.abslat[b[v].notna()].mean())/10; J=pd.DataFrame({v:X[v],v+' x latitude (per 10 deg)':X[v]*lc})
    for (t,n,ng,be,se,z) in fit(b,Y,J,CB): rows.append(dict(test='B4a interaction with latitude',trait=t,outcome='log2 countries',n=n,genera=ng,b=be,se=se,z=z))
    lm=(b.lat_max-b.lat_max.mean())/10; rows.append(row('B4a outcome: highest latitude reached (deg)',v,'max abs latitude',b.lat_max,X[v],CB.drop(columns=['abslat','l2'])))
CI=pd.concat([CB,Y.rename('ny'),(Y**2).rename('ny2')],axis=1); end=(b.n_isl==b.nat).astype(float); ends=(b.n_small==b.nat).astype(float); main=b.n_isl==0; mix=((b.n_isl>0)&(b.n_isl<b.nat)).astype(float)
for v in SZ:
    rows.append(row('B4b island endemic against mainland-only congeners; y = size (doublings)',v,'size',X[v],end,CI,(end==1)|main))
    rows.append(row('B4b small-island endemic against mainland-only congeners',v,'size',X[v],ends,CI,(ends==1)|main))
    rows.append(row('B4b island endemic, no climate or latitude in model',v,'size',X[v],end,CI[[c for c in CI if c not in('abslat','l2','mat','logmap')]],(end==1)|main))
    mc=np.log2((b.nat-b.n_isl).clip(lower=1)); rows.append(row('B4c reaches islands and mainland, against mainland-only at equal mainland countries',v,'size',X[v],mix,pd.concat([CB,mc.rename('mc'),(mc**2).rename('mc2')],axis=1),(mix==1)|main))
save(rows,'b4_latitude_islands.tsv')
# B6 link to attention
rows=[]; ph=l2(b.n_photo); sp=l2(b.n_spec); anyp=(b.n_photo>0).astype(float); RC=pd.concat([Y.rename('ny'),(Y**2).rename('ny2')],axis=1)
for v in ['petal_length','flower_diameter','height','leaf_length']:
    for ch,yy in [('photographs (log2 n+1)',ph),('photographed (0/1)',anyp),('specimens (log2 n+1)',sp),('wikipedia (log2 n+1)',l2(b.n_wiki))]:
        rows.append(row('total: range not in model',v,ch,yy,X[v],CB,b[v].notna())); rows.append(row('direct: range in model',v,ch,yy,X[v],pd.concat([CB,RC],axis=1)))
    rows.append(row('range on size',v,'log2 countries',Y,X[v],CB))
    rows.append(row('photographs per country (log2) on size',v,'log2 (photographs+1) - log2 countries',ph-Y,X[v],CB))
for ch,yy in [('photographs (log2 n+1)',ph),('specimens (log2 n+1)',sp)]:
    rows.append(row('attention on range (per doubling of countries)','log2 countries',ch,yy,Y,CB,b.petal_length.notna()))
rows.append(row('photographs per country on range (per doubling of countries)','log2 countries','log2 (photographs+1) - log2 countries',ph-Y,Y,CB))
save(rows,'b6_attention.tsv')
# plain: fifths of petal length within genus (genera with >=5 species with petal length)
d=b[b.petal_length.notna()].copy(); d['k']=d.groupby('genus').petal_length.transform('size'); d=d[d.k>=5]; d['q']=d.groupby('genus').petal_length.rank(pct=True); d['fifth']=np.ceil(d.q*5).clip(1,5).astype(int)
d['ph']=d.n_photo; t=d.groupby('fifth').agg(species=('nat','size'),mean_countries=('nat','mean'),median_countries=('nat','median'),share_one_country=('nat',lambda s:(s==1).mean()),geo_mean_area_Mkm2=('area_km2',lambda s:np.exp(np.log(s).mean())/1e6),share_photographed=('ph',lambda s:(s>0).mean()),median_photographs=('ph','median'),median_specimens=('n_spec','median'),share_used=('use','mean'),median_petal_mm=('petal_length',lambda s:1000*10**s.median()))
t['median_photographs_per_country']=d.assign(r=d.n_photo/d.nat).groupby('fifth').r.median(); t.to_csv(P+'out/b6_fifths.tsv',sep='\t',float_format='%.4g'); print(t.round(3).to_string())
