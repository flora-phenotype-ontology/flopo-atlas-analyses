"""Base table for the use and range tests -> out/base.parquet, out/b0_counts.tsv"""
import numpy as np, pandas as pd, re, json
P='/mnt/data1/leechuck/paper-j/people/'; R='/mnt/data2/leechuck/flopoontology/local-corpora/'; I='/mnt/data2/leechuck/paper-i/'
m=pd.read_parquet('/mnt/data2/leechuck/paper-g/f/morphospace/data/meta.parquet').drop_duplicates('taxon').set_index('taxon')
cnt=[('species in the trait table',len(m))]
# --- regions: area, centroid
gj=json.load(open(P+'dl/wgsrpd/level3.geojson')); Rk=6371.0088; A={}; LAT={}
def ring(c):
    c=np.radians(np.asarray(c,float)); lo,la=c[:,0],c[:,1]; dl=np.diff(lo); dl=(dl+np.pi)%(2*np.pi)-np.pi
    a=abs((dl*(2+np.sin(la[:-1])+np.sin(la[1:]))).sum())*Rk**2/2
    return a, np.degrees(la.mean())
for f in gj['features']:
    g=f['geometry']; polys=g['coordinates'] if g['type']=='MultiPolygon' else [g['coordinates']]; a=0; w=0
    for p in polys:
        a0,l0=ring(p[0]); a+=a0-sum(ring(h)[0] for h in p[1:]); w+=a0*l0
    code=f['properties']['LEVEL3_COD']; A[code]=a; LAT[code]=w/sum(ring(p[0])[0] for p in polys)
ar=pd.DataFrame({'km2':A,'lat':LAT}); ar.to_csv(P+'out/b0_areas.tsv',sep='\t'); print(ar.sort_values('km2').tail(5),ar.km2.sum()/1e6)
isl=dict(l.strip().split(': ') for l in open(P+'b0_islands.txt') if not l.startswith('#')); ALL=set(isl['ALL'].split()); LARGE=set(isl['LARGE'].split()); assert ALL<=set(A) and LARGE<=ALL, ALL-set(A)
D=pd.read_parquet('/mnt/data2/leechuck/paper-h/intro/data/dist.parquet'); D=D[D.taxon.isin(m.index)]; N=D[D.introduced==0].copy()
N['km2']=N.area.map(A); N['clat']=N.area.map(LAT); N['isl']=N.area.isin(ALL); N['small']=N.area.isin(ALL-LARGE); g=N.groupby('taxon')
m['nat']=g.area.nunique(); m['area_km2']=g.km2.sum(); m['lat_span']=g.clat.max()-g.clat.min(); m['lat_max']=g.clat.apply(lambda s:s.abs().max()); m['n_isl']=g.isl.sum(); m['n_small']=g.small.sum()
m['intr']=D[D.introduced==1].groupby('taxon').area.nunique().reindex(m.index).fillna(0)
wd=pd.read_csv(R+'wcvp/raw/wcvp_distribution.csv',sep='|',dtype=str,usecols=['area_code_l3','continent_code_l1','continent']).drop_duplicates('area_code_l3').set_index('area_code_l3'); N['cont']=N.area.map(wd.continent); m['conts']=N.groupby('taxon').cont.agg(lambda s:'|'.join(sorted(set(s.dropna()))))
# --- names
n=pd.read_csv(R+'wcvp/raw/wcvp_names.csv',sep='|',usecols=['plant_name_id','ipni_id','taxon_rank','taxon_status','taxon_name','accepted_plant_name_id'],dtype=str)
acc=n[(n.taxon_rank=='Species')&(n.taxon_status=='Accepted')].drop_duplicates('taxon_name'); id2=acc.set_index('plant_name_id').taxon_name
n['acc']=n.accepted_plant_name_id.map(id2); nm=n.dropna(subset=['acc']).sort_values('taxon_status',key=lambda s:s!='Accepted').drop_duplicates('taxon_name').set_index('taxon_name').acc; ip=n.dropna(subset=['acc','ipni_id']).drop_duplicates('ipni_id').set_index('ipni_id').acc
# --- attention
c=pd.read_csv(I+'data/counts.tsv',sep='\t',dtype={'specieskey':str}); c['t']=c.species.map(nm); c=c.dropna(subset=['t']); p=c.pivot_table(index='t',columns='basisofrecord',values='n',aggfunc='sum').reindex(m.index).fillna(0)
m['n_photo']=p.HUMAN_OBSERVATION; m['n_spec']=p.PRESERVED_SPECIMEN
w=pd.read_csv(I+'data/wd.tsv',sep='\t',header=None,names=['i','n']); w['t']=w.i.map(ip); w=w.dropna(); m['n_wiki']=w.groupby('t').n.max().reindex(m.index).fillna(0)
tip=set(x.replace('_',' ') for x in re.findall(r'[(,]([A-Z][A-Za-z\-]+_[a-z\-]+)[^:,()]*:',open(I+'dl/GBMB.tre').read())); tip={nm.get(x) for x in tip}; m['seq']=m.index.isin(tip).astype(float)
# --- WCUP
u=re.findall(r'(\d+-\d)\s*\|\s*([A-Z ]+?)\s*\|',open('/mnt/data1/leechuck/paper-j/dl/wcup/wcup.txt').read()); u=pd.DataFrame(u,columns=['ipni','codes']); u['t']=u.ipni.map(ip); cnt+=[('WCUP entries parsed',len(u)),('WCUP matched to accepted species',u.t.nunique())]; u=u.dropna()
U=u.assign(c=u.codes.str.split()).explode('c').drop_duplicates(['t','c'])
m['use']=m.index.isin(u.t).astype(float)
for cd in ['AF','EU','FU','GS','HF','IF','MA','ME','PO','SU']: m['u_'+cd]=m.index.isin(U[U.c==cd].t).astype(float)
m['n_use']=m[[k for k in m if k.startswith('u_')]].sum(axis=1)
# --- food checklist 2026
f=pd.read_csv(P+'dl/wcfp/Code/input/WCFP_final.csv',dtype=str,usecols=range(39),encoding_errors='replace'); f['t']=f.LSID_accepted.map(ip).fillna(f.taxon_name_accepted.map(nm)); cnt+=[('WCFP species',len(f)),('WCFP matched',f.t.notna().sum())]; f=f.dropna(subset=['t'])
m['food26']=m.index.isin(f.t).astype(float); m['food26_fpi']=m.index.isin(f[f.FPI=='1'].t).astype(float); m['food26_new']=(m.index.isin(f[f.ID_WCUP2020.isna()&(f.WCUP2020!='1')].t)&(m.use==0)).astype(float)
# --- Duke
d=pd.read_csv(P+'dl/duke/ETHNOBOT.csv',dtype=str,encoding_errors='replace'); d['name']=(d.GENUS.str.strip()+' '+d.SPECIES.str.strip().str.lower()); d['t']=d.name.map(nm); cnt+=[('Duke records',len(d)),('Duke names',d.name.nunique()),('Duke names matched',d.dropna(subset=['t']).name.nunique())]
dk=d.dropna(subset=['t']).groupby('t').size(); m['duke_n']=dk.reindex(m.index).fillna(0); m['duke']=(m.duke_n>0).astype(float)
# --- printed low / high, statements
ms=pd.read_csv('/mnt/data1/leechuck/paper-g/repo/local-corpora/trait-vision/measure-labels-v4.tsv',sep='\t'); ms=ms[ms.taxon.isin(m.index)]
for v in ['height','leaf_length','fruit_length','petal_length','flower_diameter','seed_length','n_flowers']:
    s=ms[ms.trait==v].drop_duplicates('taxon').set_index('taxon'); m[v+'_lo']=s.low; m[v+'_hi']=s.high; m[v+'_st']=s.statements; m[v+'_ns']=s.sources
# --- life span from floras
l=pd.read_parquet('/mnt/data2/leechuck/paper-g/f/morphospace/data/labels.parquet'); ls=l[l.trait=='life_span'].drop_duplicates('taxon').set_index('taxon').allowed
print(ls.str.get_dummies('|').sum()); a=ls.str.get_dummies('|'); m['annual']=(a['annual']/a.sum(axis=1)).reindex(m.index) if 'annual' in a else np.nan
m=m[m.nat.notna()&m.abslat.notna()]; cnt+=[('species with native range and latitude',len(m)),('of these with a recorded use',int(m.use.sum())),('medicine',int(m.u_ME.sum())),('Duke',int(m.duke.sum())),('food 2026 new (not in WCUP)',int(m.food26_new.sum())),('island endemics (all)',int((m.n_isl==m.nat).sum())),('small-island endemics',int((m.n_small==m.nat).sum()))]
m.to_parquet(P+'out/base.parquet'); pd.DataFrame(cnt,columns=['what','n']).to_csv(P+'out/b0_counts.tsv',sep='\t',index=False); print(pd.DataFrame(cnt).to_string())
print(m[['nat','area_km2','lat_span','n_photo','n_spec','n_wiki','seq','use','duke','food26','food26_new','annual']].describe().round(2).T.to_string())
