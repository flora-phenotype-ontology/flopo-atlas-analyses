"""Build the tables of the garden analysis. No outcome is computed here.
out: data/lists.parquet (one row per list x botanical country), data/occ.parquet (species x list),
     data/sp.parquet (species traits and home climate), data/glonaf.parquet (species x botanical country naturalised),
     data/glonaf_areas.txt (botanical countries GloNAF covers)."""
import numpy as np, pandas as pd, netCDF4, os
W='/mnt/data1/leechuck/paper-j/dl/worldcup/TablesCSV/'; G='/mnt/data1/leechuck/paper-j/garden/'; os.makedirs(G+'data',exist_ok=True)
# ---- lists
li=pd.read_csv(W+'list.csv'); so=pd.read_csv(W+'source.csv'); rf=pd.read_csv(W+'reference.csv',usecols=['source_id','ref_type_id','ref_year']).groupby('source_id').agg(ref_type=('ref_type_id','first'),ref_year=('ref_year','max')).reset_index()
rg=pd.read_csv(W+'region.csv')
L=li.merge(so[['source_id','plant_subset','extent_type_id','historical','native_excluded','naturalized_excluded','cultivated_explicit','source_remark']],on='source_id').merge(rf,on='source_id').merge(rg[['region_id','region_code','geom_type_id','longitude','latitude','tdwg_equiv','country_equiv']],on='region_id')
rt=pd.read_csv(W+'region_tdwg.csv',dtype=str); rt=rt[rt.tdwg_code.str.match(r'^[A-Z]{3}(-[A-Z]{2})?$')].copy(); rt['area']=rt.tdwg_code.str[:3]; rt['region_id']=rt.region_id.astype(int); rt=rt[['region_id','area']].drop_duplicates()
rt['n_area']=rt.groupby('region_id').area.transform('size')
# ---- CRU TS 4.10, 1961-1990 mean annual temperature and log10 annual rain at list points
C='/home/leechuck/tmp/paper-d/florawindow/climate/'
def clim(var):
    d=netCDF4.Dataset(C+f'cru_ts4.10.1901.2025.{var}.dat.nc'); v=d[var]; i0=(1961-1901)*12; a=np.ma.filled(v[i0:i0+360].astype('f4'),np.nan)
    a=a.reshape(30,12,*a.shape[1:]); a=(a.mean(1) if var=='tmp' else a.sum(1)).mean(0); return a,d['lat'][:].data,d['lon'][:].data
T,lat,lon=clim('tmp'); P,_,_=clim('pre')
def at(la,lo,A):
    i=np.clip(np.round((la-lat[0])/0.5).astype(int),0,len(lat)-1); j=np.clip(np.round((lo-lon[0])/0.5).astype(int),0,len(lon)-1); v=A[i,j]
    # nearest land cell within 1.5 degrees for coastal points
    for k in np.where(np.isnan(v))[0]:
        w=A[max(i[k]-3,0):i[k]+4,max(j[k]-3,0):j[k]+4]; ii,jj=np.where(~np.isnan(w))
        if len(ii): d=(ii-3)**2+(jj-3)**2; v[k]=w[ii[d.argmin()],jj[d.argmin()]]
    return v
pt=L.latitude.notna(); L['T_pt']=np.nan; L['P_pt']=np.nan
L.loc[pt,'T_pt']=at(L.latitude[pt].values,L.longitude[pt].values,T); L.loc[pt,'P_pt']=np.log10(np.clip(at(L.latitude[pt].values,L.longitude[pt].values,P),1,None))
L=L.merge(rt,on='region_id'); L.to_parquet(G+'data/lists.parquet'); print('list x area rows',len(L),'lists',L.list_id.nunique(),'areas',L.area.nunique(),'point lists',int(pt.sum()),'with CRU',int(L.drop_duplicates('list_id').T_pt.notna().sum()))
# ---- occurrences at species level
o=pd.read_csv(W+'occurrence.csv',usecols=['list_id','taxon_orig_id']); to=pd.read_csv(W+'taxon_orig.csv',usecols=['taxon_orig_id','taxon_acc_id']); ta=pd.read_csv(W+'taxon_acc.csv',usecols=['taxon_acc_id','taxon_name_acc','hybrid','taxon_status_acc','lifeform','climate'])
o=o.merge(to,on='taxon_orig_id').merge(ta,on='taxon_acc_id'); o=o[(o.hybrid==0)&(o.taxon_status_acc=='Accepted')]; o['taxon']=o.taxon_name_acc.str.split().str[:2].str.join(' ')
o[['taxon','list_id']].drop_duplicates().to_parquet(G+'data/occ.parquet'); print('species x list',len(o.drop_duplicates(['taxon','list_id'])),'species',o.taxon.nunique())
bio=ta.assign(taxon=ta.taxon_name_acc.str.split().str[:2].str.join(' ')).drop_duplicates('taxon').set_index('taxon')[['lifeform','climate']]
# ---- species table
D=pd.read_parquet('/mnt/data2/leechuck/paper-h/intro/data/dist.parquet'); I=pd.read_parquet('/mnt/data2/leechuck/paper-g/f/sort/data/index.parquet').drop_duplicates('taxon').set_index('taxon')
n=D[D.introduced==0]; g=n.groupby('taxon'); S=pd.DataFrame({'Th':g.mat.mean(),'Th_min':g.mat.min(),'Th_max':g.mat.max(),'Ph':g.logmap.mean(),'Ph_min':g.logmap.min(),'Ph_max':g.logmap.max(),'lat_h':g.abslat.mean(),'n_nat':g.size(),'cont_h':g.continent.agg(lambda s:s.value_counts().index[0])})
S=S.join(I[['family','genus','fti','fri','wc_woody','wc_annual']],how='inner').join(bio,how='left'); S['n_int']=D[D.introduced==1].groupby('taxon').size().reindex(S.index).fillna(0).astype(int)
S.to_parquet(G+'data/sp.parquet'); print('species with index and home climate',len(S))
# ---- GloNAF 2.02 (Zenodo 17105725, CC BY): naturalised records per botanical country
gl=G+'dl/glonaf/'; f=pd.read_csv(gl+'glonaf_flora2.csv',usecols=['taxon_wcvp_id','status','region_id']); r=pd.read_csv(gl+'glonaf_region.csv'); t=pd.read_csv(gl+'glonaf_taxon_wcvp.csv',usecols=['id','taxa_accepted','wcvp_taxon_status'],low_memory=False)
r['area']=r.tdwg4_id.astype(str).str[:3]; print('GloNAF regions',len(r),'larger than a TDWG unit',int((r.more_than_tdwg==1).sum()))
r=r[(r.more_than_tdwg!=1)&r.area.str.match(r'^[A-Z]{3}$')]   # a region larger than its TDWG unit cannot be placed in one botanical country
f=f.merge(r[['id','area']],left_on='region_id',right_on='id').merge(t,left_on='taxon_wcvp_id',right_on='id'); f=f[f.taxa_accepted.notna()]; f['taxon']=f.taxa_accepted.str.split().str[:2].str.join(' ')
f.groupby(['taxon','area']).status.agg(lambda s:'Invasive' if (s=='Invasive').any() else 'Naturalized').reset_index().to_parquet(G+'data/glonaf.parquet')
open(G+'data/glonaf_areas.txt','w').write('\n'.join(sorted(f.area.unique()))); print('GloNAF species x area',len(f.drop_duplicates(['taxon','area'])),'areas',f.area.nunique())
