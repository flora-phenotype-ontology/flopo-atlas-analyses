"""Weekly counts of all plant photographs and of photographs with flowers (score >= 0.5) per 2-degree cell, season year, week and species.
Season year: calendar year in the north; July-June in the south (season day = day of year shifted by 182). -> data/weekly.parquet"""
import numpy as np, pandas as pd, pyarrow.parquet as pq
pf = pq.ParquetFile('/home/leechuck/tmp/paper-d/flowering/data/obs.parquet'); acc = None; parts = []
for k in range(pf.metadata.num_row_groups):
    d = pf.read_row_group(k, columns=['sp', 'year', 'doy', 'lat', 'lon', 'flower']).to_pandas(); d = d[(d.year >= 2014) & (d.year <= 2025) & (((d.lat >= 30) & (d.lat < 65)) | ((d.lat <= -23) & (d.lat >= -60)))]
    south = d.lat.values < 0; sd = np.where(south, (d.doy.values - 1 + 183) % 365, d.doy.values - 1).clip(0, 364); sy = np.where(south & (d.doy.values - 1 >= 182), d.year.values, np.where(south, d.year.values - 1, d.year.values))
    cy = np.floor(d.lat.values / 2).astype('int64'); cx = np.floor(d.lon.values / 2).astype('int64'); cell = (cy + 64) * 512 + (cx + 128)
    a = pd.DataFrame(dict(cell=cell.astype('int32'), sy=sy.astype('int16'), wk=(sd // 7).clip(0, 51).astype('int8'), sp=d.sp.values, fl=(d.flower.values >= 0.5).astype('int32'), n=1))
    parts.append(a.groupby(['cell', 'sy', 'wk', 'sp'], sort=False)[['n', 'fl']].sum().reset_index())
    if len(parts) >= 8 or k == pf.metadata.num_row_groups - 1:
        acc = pd.concat(([acc] if acc is not None else []) + parts).groupby(['cell', 'sy', 'wk', 'sp'], sort=False)[['n', 'fl']].sum().reset_index(); parts = []; print(k, len(acc), flush=True)
acc.to_parquet('/mnt/data1/leechuck/paper-f/community/data/weekly.parquet', index=False); print(acc.n.sum(), acc.fl.sum(), acc.cell.nunique())
