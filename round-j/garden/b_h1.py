"""H1: simplest explanations of the gap between grown-only and grown-and-established slopes. Table out/h1_slopes.tsv.
Each row: slopes of regional mean index on regional temperature over the same regions (>=20 species in each class)."""
from lib import *
import sys
idx='fri' if 'rain' in sys.argv else 'fti'; x='mat' if idx=='fti' else 'logmap'; suf='' if idx=='fti' else '_rain'
rows=[]; add=lambda lab,p,col=idx,**kw: rows.append(gap_row(lab,std_sets(p,col),x=x,**kw)) or print(lab,flush=True)
def tryadd(lab,p,col=idx):
    try: add(lab,p,col)
    except Exception as e: rows.append(dict(test=lab,regions=0)); print('FAILED',lab,e)
P0=pairs(single=False); P=pairs(); print('pairs pilot spec',len(P0),'base',len(P),'established share',P.est.mean().round(3),'species',P.taxon.nunique(),'areas',P.area.nunique())
tryadd('pilot specification: all lists, a list spanning several countries counted in each',P0)
tryadd('BASE: lists linked to one botanical country',P)
# H1a indoor growing
for lab,f in [('H1a botanic gardens and arboreta removed (reference types 2-7)',L.ref_type.isin(OUTDOOR)),('H1a botanic gardens and arboreta only',L.ref_type==1),
              ('H1a surveys of gardens, farms, lawns only (type 7)',L.ref_type==7),('H1a floras and checklists only (types 5,6)',L.ref_type.isin([5,6])),
              ('H1a nurseries and seed houses only (type 2)',L.ref_type==2),('H1a government and other reports (types 3,4)',L.ref_type.isin([3,4])),
              ('H1a floras, checklists, reports, surveys (types 3-7; no gardens, no nurseries)',L.ref_type.isin([3,4,5,6,7])),
              ('H1a cultivation stated explicitly, not botanic garden',(L.cultivated_explicit==1)&L.ref_type.isin(OUTDOOR)),
              ('H1a sources of all cultivated plants (no plant subset), not botanic garden',L.plant_subset.fillna('').eq('')&L.ref_type.isin(OUTDOOR)),
              ('H1a sources restricted to trees, woody plants or crops',L.plant_subset.fillna('').str.contains('ree|oody|rop|ruit|ood|lantation|groforest',regex=True))]:
    tryadd(lab,pairs(L[f]))
trop=P.climate.isin(['wet tropical','seasonally dry tropical'])&(P.mat<12); print('tropical-biome species grown below 12 C: share of grown only',trop[P.est==0].mean().round(3),'of established',trop[P.est==1].mean().round(3))
tryadd('H1a(vii) tropical-biome species in regions below 12 C dropped (upper bound of indoor effect)',P[~trop])
Pn=pairs(L[L.ref_type.isin(OUTDOOR)]); tn=Pn.climate.isin(['wet tropical','seasonally dry tropical'])&(Pn.mat<12)
tryadd('H1a no botanic gardens AND tropical-biome species below 12 C dropped',Pn[~tn])
# H1b lists
nl=L[L.n_area==1].groupby('area').list_id.nunique(); P['nl']=P.area.map(nl)
for lab,f in [('H1b regions with 1-2 lists',P.nl<=2),('H1b regions with 3-10 lists',P.nl.between(3,10)),('H1b regions with more than 10 lists',P.nl>10)]: tryadd(lab,P[f])
tryadd('H1b species on 2+ lists of the region (both classes)',P[P.n_lists>=2]); tryadd('H1b species from 2+ sources in the region (both classes)',P[P.n_src>=2])
tryadd('H1b polygon lists (provinces, countries)',pairs(L[L.latitude.isna()])); tryadd('H1b point lists only (gardens, cities, nurseries)',pairs(L[L.latitude.notna()]))
tryadd('H1b country-scale sources (extent: country or region in country)',pairs(L[L.extent_type_id.isin([3,4])]))
rng=np.random.default_rng(5); ne=P[P.est==1].groupby('area').size(); a=P[P.est==0]; a=a.assign(u=rng.random(len(a))); a['rk']=a.groupby('area').u.rank(); a=a[a.rk<=a.area.map(ne).fillna(0)]
tryadd('H1b grown-only species subsampled to the number of established per region',pd.concat([a,P[P.est==1]]))
# H1d pool
for lab,col in [('H1d index centred within family',idx+'_fam'),('H1d index centred within genus',idx+'_gen')]: tryadd(lab,P,col)
if idx=='fti': tryadd('H1d form beyond home temperature (residual)',P,'fti_res'); tryadd('H1d outcome: home temperature of the species',P,'Th')
else: tryadd('H1d outcome: home rain of the species',P,'Ph')
for lab,f in [('H1d woody',P.wc_woody==1),('H1d not woody',P.wc_woody==0),('H1d annual',P.wc_annual==1),('H1d perennial herbs',(P.wc_woody==0)&(P.wc_annual==0))]: tryadd(lab,P[f])
oc=np.array([c not in NATC.get(t,()) for t,c in zip(P.taxon,P.continent)]); tryadd('H1d species with no native country on the continent',P[oc])
tryadd('H1d same, index within genus',P[oc],idx+'_gen')
for lab,f in [('northern hemisphere regions',~P.area.isin(D[(D.abslat>0)].drop_duplicates('area').area)),]: pass
save(rows,f'h1_slopes{suf}.tsv')
