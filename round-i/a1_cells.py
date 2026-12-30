"""species x 0.25-degree cell counts and flowering day per species (unit vectors) from the photograph observations"""
import numpy as np, pandas as pd, pyarrow.parquet as pq, os
from multiprocessing import Pool
F=os.path.expanduser('~/tmp/paper-d/flowering/data/obs.parquet')
def one(r):
    d=pq.ParquetFile(F).read_row_group(r,columns=['sp','doy','lat','lon','flower']).to_pandas(); d=d[d.lat.notna()]
    d['cy']=np.floor(d.lat*4).astype('int16'); d['cx']=np.floor(d.lon*4).astype('int16')
    f=d.flower.fillna(0).values>=.5; a=2*np.pi*d.doy.values/365.25; d['f']=f; d['c']=np.where(f,np.cos(a),0); d['s']=np.where(f,np.sin(a),0)
    return d.groupby(['sp','cy','cx'],sort=False).agg(n=('f','size'),f=('f','sum'),c=('c','sum'),s=('s','sum')).reset_index()
if __name__=='__main__':
    n=pq.ParquetFile(F).num_row_groups; print('groups',n,pq.ParquetFile(F).metadata.num_rows,flush=True); acc=[]
    with Pool(6) as p:
        for i,x in enumerate(p.imap_unordered(one,range(n))):
            acc.append(x)
            if len(acc)>12: acc=[pd.concat(acc).groupby(['sp','cy','cx'],sort=False).sum().reset_index()]
    C=pd.concat(acc).groupby(['sp','cy','cx'],sort=False).sum().reset_index()
    t=pd.read_csv(os.path.expanduser('~/tmp/paper-d/flowering/data/obs-taxa.tsv'),sep='\t'); print(t.head(2)); print(len(C),C.sp.nunique()); C.to_parquet('data/cells.parquet')
