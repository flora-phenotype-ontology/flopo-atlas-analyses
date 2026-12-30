"""NOAA CPC daily minimum temperature (0.5 degree) -> per 2-degree cell and day: mean tmin, share of pixels below 0 C and below -2.2 C.
-> data/cpc2_{tmin,f0,f2}.npy (day from 1 Jan 2007, 90, 180), float16; lat index = floor(lat/2)+45, lon index = floor(lon/2)+90."""
import numpy as np, netCDF4 as nc
T, F0, F2 = [], [], []
for y in range(2007, 2026):
    ds = nc.Dataset(f'/mnt/data1/leechuck/paper-f/community/cpc/tmin.{y}.nc'); lat = ds['lat'][:]; lon = ds['lon'][:]; a = np.ma.filled(ds['tmin'][:].astype('float32'), np.nan); ds.close()
    if lat[0] > lat[-1]: a = a[:, ::-1, :]                      # south to north
    a = np.concatenate([a[:, :, 360:], a[:, :, :360]], axis=2)   # 0..360 -> -180..180
    b = a.reshape(a.shape[0], 90, 4, 180, 4); ok = ~np.isnan(b); cnt = ok.sum((2, 4)).astype('float32'); cnt[cnt == 0] = np.nan
    with np.errstate(invalid='ignore'):
        T.append((np.nansum(b, (2, 4)) / cnt).astype('float16')); F0.append(((b < 0).sum((2, 4)) / cnt).astype('float16')); F2.append(((b < -2.2).sum((2, 4)) / cnt).astype('float16'))
    print(y, a.shape, float(np.nanmean(a)), flush=True)
for nm, v in [('tmin', T), ('f0', F0), ('f2', F2)]: np.save(f'/mnt/data1/leechuck/paper-f/community/data/cpc2_{nm}.npy', np.concatenate(v))
