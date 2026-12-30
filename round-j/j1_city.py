"""J1 pilot: species seen in the core of large cities (<=5 km of the centre) against species seen in the countryside ring
(25-60 km from the centre, >8 km from any town of 15,000+). Outcome: mean form temperature index (fti) of the species list;
positive control: mean temperature of the species' ranges (mat)."""
import numpy as np, pandas as pd, pyarrow.parquet as pq, os
from scipy.spatial import cKDTree
from multiprocessing import Pool
F=os.path.expanduser('~/tmp/paper-d/flowering/data/obs.parquet')
c=pd.read_csv('dl/geonames/cities15000.txt',sep='\t',header=None,usecols=[1,4,5,8,14],names=['name','lat','lon','cc','pop'],quoting=3)
def xyz(lat,lon):
    la,lo=np.radians(lat),np.radians(lon); return np.c_[np.cos(la)*np.cos(lo),np.cos(la)*np.sin(lo),np.sin(la)]*6371.0
big=c[c['pop']>=500000].reset_index(drop=True); TB=cKDTree(xyz(big.lat.values,big.lon.values)); TA=cKDTree(xyz(c.lat.values,c.lon.values))
def one(r):
    d=pq.ParquetFile(F).read_row_group(r,columns=['sp','lat','lon','year']).to_pandas().dropna(subset=['lat'])
    P=xyz(d.lat.values,d.lon.values); db,ib=TB.query(P,distance_upper_bound=60.0); d=d[np.isfinite(db)]; P=P[np.isfinite(db)]; ib=ib[np.isfinite(db)]; db=db[np.isfinite(db)]
    da,_=TA.query(P); z=np.where(db<=5,1,np.where((db>=25)&(da>8),2,np.where((db>5)&(db<=15),3,0)))
    d=d.assign(city=ib,z=z); d=d[d.z>0]
    return d.groupby(['city','z','sp']).size().reset_index(name='n')
if __name__=='__main__':
    n=pq.ParquetFile(F).num_row_groups
    with Pool(8) as p: C=pd.concat(p.map(one,range(n))).groupby(['city','z','sp']).n.sum().reset_index()
    t=pd.read_csv(os.path.expanduser('~/tmp/paper-d/flowering/data/obs-taxa.tsv'),sep='\t').set_index('species_taxon_id').taxon; C['taxon']=C.sp.map(t)
    C.to_parquet('out/j1_counts.parquet'); print(len(C),'rows',C.city.nunique(),'cities')
