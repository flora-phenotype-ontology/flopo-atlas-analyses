"""Counts of observations per species, 2-degree cell, year and month, and per cell-year-month the mean long-term temperature
of the half-degree cells of the observations. -> data/counts.parquet, data/where.parquet"""
import numpy as np, pandas as pd, pyarrow.parquet as pq, os
D = os.path.expanduser('~/tmp/paper-d/flowering/data/')
T = np.load(D + 'cru_tmp.npy', mmap_mode='r'); print('half-degree grid', T.shape, flush=True)
lat = np.load(D + 'cru_lat.npy'); lon = np.load(D + 'cru_lon.npy'); print(lat[:3], lon[:3])
Tc = np.nanmean(np.asarray(T[:360], dtype='float32'), 0)                      # long-term mean per half-degree cell
f = pq.ParquetFile(D + 'obs.parquet'); parts = []; wh = []
for r in range(f.num_row_groups):
    d = f.read_row_group(r, columns=['sp', 'year', 'doy', 'lat', 'lon', 'flower']).to_pandas()
    d = d[(d.year >= 2008) & (d.year <= 2025) & d.lat.notna()]
    d['cy'] = np.floor(d.lat / 2).astype('int16'); d['cx'] = np.floor(d.lon / 2).astype('int16')
    d['m'] = np.minimum((d.doy.clip(1, 365) - 1) // 30.4375, 11).astype('int8')
    ii = np.clip(np.floor((d.lat.values - lat[0]) / 0.5 + 0.5).astype(int), 0, 359); jj = np.clip(np.floor((d.lon.values - lon[0]) / 0.5 + 0.5).astype(int), 0, 719)
    d['tc'] = Tc[ii, jj]; d['fl'] = (d.flower >= 0.5)
    parts.append(d.groupby(['sp', 'cy', 'cx', 'year', 'm'], sort=False).agg(n=('fl', 'size'), nf=('fl', 'sum')).reset_index())
    d2 = d[d.tc.notna()]; wh.append(d2.groupby(['cy', 'cx', 'year', 'm'], sort=False).agg(n=('tc', 'size'), tsum=('tc', 'sum')).reset_index())
C = pd.concat(parts).groupby(['sp', 'cy', 'cx', 'year', 'm'], sort=False).sum().reset_index(); os.makedirs('data', exist_ok=True)
C.to_parquet('data/counts.parquet', index=False); W = pd.concat(wh).groupby(['cy', 'cx', 'year', 'm'], sort=False).sum().reset_index(); W.to_parquet('data/where.parquet', index=False)
print(C.shape, C.n.sum(), C.sp.nunique(), W.shape)
