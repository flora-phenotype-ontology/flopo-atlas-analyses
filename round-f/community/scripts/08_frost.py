"""H5: does earlier onset in warm years bring more frost after onset?  Daily minimum temperature: NOAA CPC 0.5 degree, aggregated to the 2-degree cell
(mean tmin; share of pixels below 0 C and below -2.2 C). Monthly: CRU TS 4.10 tmn interpolated to the day.
Outcomes at the actual onset date, at the species x cell mean onset date (no shift), and at the date predicted from the temperature anomaly (-3.36 d/C)."""
import numpy as np, pandas as pd, sys; sys.path.insert(0, '/mnt/data1/leechuck/paper-f/community/scripts'); import clib
rng = np.random.default_rng(11); g = clib.load(); R = []
TM = np.load(clib.ROOT + 'data/cpc2_tmin.npy', mmap_mode='r'); F0 = np.load(clib.ROOT + 'data/cpc2_f0.npy', mmap_mode='r'); F2 = np.load(clib.ROOT + 'data/cpc2_f2.npy', mmap_mode='r'); ND = TM.shape[0]
jan1 = {y: (pd.Timestamp(y, 1, 1) - pd.Timestamp(2007, 1, 1)).days for y in range(2006, 2028)}
i = (g.cy.values.astype(int) + 45); j = (g.cx.values.astype(int) + 90); j1 = g.py.map(jan1).values
g['mq10'] = g.groupby('gid').q10.transform('mean'); g['mA'] = g.groupby('gid').anomT.transform('mean')
dates = dict(act=j1 + np.round(g.cen.values + g.q10.values).astype(int) - 1, mean=j1 + np.round(g.cen.values + g.mq10.values).astype(int) - 1, pred=j1 + np.round(g.cen.values + g.mq10.values - 3.36 * (g.anomT.values - g.mA.values)).astype(int) - 1)
# cumulative sums per needed cell for fast window sums
cells = np.unique(i * 1000 + j); cidx = np.searchsorted(cells, i * 1000 + j); ci = cells // 1000; cj = cells % 1000
def cum(A):
    a = np.asarray(A[:, ci, cj], dtype='float32').T; bad = np.isnan(a); a[bad] = 0; c = np.concatenate([np.zeros((len(cells), 1)), np.cumsum(a, 1, dtype='float64')], 1); cb = np.concatenate([np.zeros((len(cells), 1)), np.cumsum(bad, 1)], 1); return c, cb
cT, bT = cum(TM); c0, b0 = cum(F0); c2, b2 = cum(F2); print('cells', len(cells), 'days', ND, flush=True)
def win(c, cb, d, n):
    ok = (d >= 0) & (d + n <= ND); dd = d.clip(0, ND - n); v = c[cidx, dd + n] - c[cidx, dd]; nb = cb[cidx, dd + n] - cb[cidx, dd]; v[~ok | (nb > 0)] = np.nan; return v
for k, d in dates.items():
    g['F30_' + k] = win(c0, b0, d, 30); g['H30_' + k] = win(c2, b2, d, 30); g['T14_' + k] = win(cT, bT, d, 14) / 14; g['F14_' + k] = win(c0, b0, d, 14)
# last spring frost (north): last day before 1 August on which at least half of the cell's pixels were below 0 C
f0 = np.asarray(F0[:, ci, cj], dtype='float32').T; lf = {}
for y in range(2007, 2026):
    a = f0[:, jan1[y]:jan1[y] + 212] >= 0.5; last = 211 - np.argmax(a[:, ::-1], 1); last = np.where(a.any(1), last + 1, np.nan); lf[y] = last
g['lastfrost'] = [lf[y][c] if y in lf else np.nan for y, c in zip(g.py.values, cidx)]; g.loc[g.south, 'lastfrost'] = np.nan
g['margin'] = g.cen + g.q10 - g.lastfrost; g['margin_mean'] = g.cen + g.mq10 - g.lastfrost
# CRU tmn at the onset day (linear interpolation between mid-month values)
G = np.load(clib.SENS + 'cru2_tmn.npy')
def cru_at(d):
    date = pd.Timestamp(2007, 1, 1) + pd.to_timedelta(d, unit='D'); m = (date.year.values - 1990) * 12 + date.month.values - 1; frac = (date.day.values - 15) / 30.4; m0 = np.where(frac < 0, m - 1, m); w = np.where(frac < 0, frac + 1, frac)
    ok = (m0 >= 0) & (m0 + 1 < G.shape[0]); m0 = m0.clip(0, G.shape[0] - 2); v = G[m0, i, j] * (1 - w) + G[m0 + 1, i, j] * w; v[~ok] = np.nan; return v
for k, d in dates.items(): g['cru_' + k] = cru_at(d)
for o in ['F30', 'H30', 'T14', 'F14', 'cru']: g[o + '_cost'] = g[o + '_act'] - g[o + '_mean']; g[o + '_costp'] = g[o + '_pred'] - g[o + '_mean']
g['yr'] = g.py - 2020; g['expo'] = g.groupby('gid').F30_mean.transform('mean'); g['E'] = g.scen + g.mq10
g.to_parquet(clib.ROOT + 'data/frost_units.parquet', index=False)
print(g.groupby('reg').agg(units=('sp', 'size'), F30_mean=('F30_mean', 'mean'), T14=('T14_mean', 'mean'), expo1=('expo', lambda v: (v >= 1).mean())))
def run(tag, z, y, shuffle=0, **kw):
    r = clib.fe(z, y, ['anomT', 'anomP', 'yr', 'logn', 'logeff'], ['gid'])
    if r is None: return
    o = clib.row(tag, r, 'anomT', outcome=y, mean=z[y].mean(), **kw); R.append(o); print(tag, y, 'est %.3f (%.3f, %.3f) n %d sp %d mean %.2f' % (o['est'], o['lo'], o['hi'], o['n'], o['species'], o['mean']), flush=True)
sets = {'N frost-exposed (>= 1 frost day in the 30 d after mean onset)': g[(g.reg == 'N') & (g.expo >= 1)], 'N frost-exposed >= 3': g[(g.reg == 'N') & (g.expo >= 3)], 'N all': g[g.reg == 'N'], 'N onset before day 120': g[(g.reg == 'N') & (g.E < 120)],
        'NAm frost-exposed': g[(g.cont == 'NAm') & (g.expo >= 1)], 'Eur frost-exposed': g[(g.cont == 'Eur') & (g.expo >= 1)], 'S frost-exposed': g[(g.reg == 'S') & (g.expo >= 1)], 'S all': g[g.reg == 'S'],
        'N frost-exposed 2008-2019': g[(g.reg == 'N') & (g.expo >= 1) & (g.py <= 2019)], 'N frost-exposed 2020-2025': g[(g.reg == 'N') & (g.expo >= 1) & (g.py >= 2020)]}
for tag, z in sets.items():
    print(tag, 'units', len(z), 'species', z.sp.nunique())
    run(tag, z, 'q10')
    for o in ['F30', 'H30', 'F14', 'T14', 'cru']:
        for k in ['act', 'mean', 'pred', 'cost', 'costp']: run(tag, z, f'{o}_{k}')
    if not tag.startswith('S'):
        for y in ['lastfrost', 'margin', 'margin_mean']: run(tag, z, y)
# placebo for the cost of the shift: onset dates permuted among the years of a species x cell
z = sets['N frost-exposed (>= 1 frost day in the 30 d after mean onset)'].copy(); d = []
for _ in range(100):
    o = np.lexsort((rng.random(len(z)), z.gid.values)); s = np.argsort(z.gid.values, kind='stable'); q = z.q10.values.copy(); q[s] = z.q10.values[o]
    dd = z.py.map(jan1).values + np.round(z.cen.values + q).astype(int) - 1; sel = np.isin(g.index.values, z.index.values)
    ok = (dd >= 0) & (dd + 30 <= ND); ddc = dd.clip(0, ND - 30); zi = cidx[sel]; v = c0[zi, ddc + 30] - c0[zi, ddc]; v[~ok] = np.nan; z['pl'] = v - z.F30_mean.values
    d.append(clib.fe(z, 'pl', ['anomT', 'anomP', 'yr', 'logn', 'logeff'], ['gid'])['anomT'])
R.append(dict(test='N frost-exposed placebo (onset permuted among years)', term='anomT', est=np.mean(d), lo=np.percentile(d, 2.5), hi=np.percentile(d, 97.5), outcome='F30_cost', n=100)); print('placebo cost', np.round([np.mean(d), np.percentile(d, 2.5), np.percentile(d, 97.5)], 4))
pd.DataFrame(R).to_csv(clib.ROOT + 'results/h5_frost.tsv', sep='\t', index=False, float_format='%.4f')
