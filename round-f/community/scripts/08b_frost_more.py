"""H5 follow-up (POST HOC, after seeing that frost days after onset rise in warm years):
(1) uniform warming: frost days ~ preseason anomaly + minimum temperature of the 30 days after the MEAN onset date (same year); the sum of the two
    coefficients is the change when the weeks after onset warm as much as the preseason; (2) onset from 10 random photographs and observer-onset
    covariate; (3) by class of mean onset day and by frost exposure; (4) the anomaly of the month after the preseason (persistence)."""
import numpy as np, pandas as pd, sys; sys.path.insert(0, '/mnt/data1/leechuck/paper-f/community/scripts'); import clib
g = pd.read_parquet(clib.ROOT + 'data/frost_units.parquet'); R = []
TM = np.load(clib.ROOT + 'data/cpc2_tmin.npy', mmap_mode='r'); F0 = np.load(clib.ROOT + 'data/cpc2_f0.npy', mmap_mode='r'); ND = TM.shape[0]
jan1 = {y: (pd.Timestamp(y, 1, 1) - pd.Timestamp(2007, 1, 1)).days for y in range(2006, 2028)}; i = (g.cy.values.astype(int) + 45); j = (g.cx.values.astype(int) + 90); j1 = g.py.map(jan1).values
cells = np.unique(i * 1000 + j); cidx = np.searchsorted(cells, i * 1000 + j); ci = cells // 1000; cj = cells % 1000
def cum(A):
    a = np.asarray(A[:, ci, cj], dtype='float32').T; bad = np.isnan(a); a[bad] = 0; return np.concatenate([np.zeros((len(cells), 1)), np.cumsum(a, 1, dtype='float64')], 1), np.concatenate([np.zeros((len(cells), 1)), np.cumsum(bad, 1)], 1)
cT, bT = cum(TM); c0, b0 = cum(F0)
def win(c, cb, d, n):
    ok = (d >= 0) & (d + n <= ND); dd = d.clip(0, ND - n); v = c[cidx, dd + n] - c[cidx, dd]; nb = cb[cidx, dd + n] - cb[cidx, dd]; v[~ok | (nb > 0)] = np.nan; return v
dm = j1 + np.round(g.cen.values + g.mq10.values).astype(int) - 1; g['T30c'] = win(cT, bT, dm, 30) / 30; g['Tpre90'] = win(cT, bT, dm - 90, 90) / 90     # daily product: 30 days after and 90 days before the mean onset date
d10 = j1 + np.round(g.cen.values + g.s10_q10.fillna(0).values).astype(int) - 1; g['F30_act10'] = np.where(g.s10_q10.notna(), win(c0, b0, d10, 30), np.nan)
g['cost'] = g.F30_act - g.F30_mean
def run(tag, z, y, xs, want, both=None):
    r = clib.fe(z, y, xs, ['gid'])
    if r is None: return
    for t in want: o = clib.row(tag, r, t, outcome=y, mean=z[y].mean()); R.append(o); print(tag, y, t, 'est %.3f (%.3f, %.3f) n %d sp %d mean %.2f' % (o['est'], o['lo'], o['hi'], o['n'], o['species'], o['mean']), flush=True)
    if both:
        z2 = z.copy(); z2['uniform'] = z2[both[0]]; z2['d2'] = z2[both[1]] - z2[both[0]]; r2 = clib.fe(z2, y, ['uniform', 'd2'] + [x for x in xs if x not in both], ['gid']); o = clib.row(tag, r2, 'uniform', outcome=y, mean=z[y].mean()); R.append(o); print(tag, y, 'UNIFORM degree', 'est %.3f (%.3f, %.3f)' % (o['est'], o['lo'], o['hi']), flush=True)
C = ['anomP', 'yr', 'logn', 'logeff']; N = g[g.reg == 'N']
sets = {'N frost-exposed': N[N.expo >= 1], 'NAm frost-exposed': N[(N.cont == 'NAm') & (N.expo >= 1)], 'Eur frost-exposed': N[(N.cont == 'Eur') & (N.expo >= 1)], 'N frost-exposed >= 3': N[N.expo >= 3], 'N all': N, 'S frost-exposed': g[(g.reg == 'S') & (g.expo >= 1)]}
for tag, z in sets.items():
    print(tag, 'units', len(z), 'species', z.sp.nunique(), 'gids', z.gid.nunique())
    run(tag, z, 'T30c', ['anomT'] + C, ['anomT'])                                              # persistence: how much warmer are the 30 days after the mean onset date per degree of the preseason
    run(tag + ', daily preseason', z, 'T30c', ['Tpre90'] + C, ['Tpre90'])
    for y in ['F30_act', 'F30_mean', 'cost', 'F30_pred', 'H30_act', 'H30_mean']: run(tag, z, y, ['anomT', 'T30c'] + C, ['anomT', 'T30c'], both=('anomT', 'T30c'))
    run(tag + ', equal numbers', z, 'F30_act10', ['anomT'] + C, ['anomT']); run(tag + ', + observer onset', z, 'F30_act', ['anomT', 'eff_q10'] + C, ['anomT'])
    run(tag + ', daily preseason (90 d before mean onset, CPC)', z, 'F30_act', ['Tpre90'] + C, ['Tpre90']); run(tag + ', daily preseason (90 d before mean onset, CPC)', z, 'F30_mean', ['Tpre90'] + C, ['Tpre90']); run(tag + ', daily preseason (90 d before mean onset, CPC)', z, 'q10', ['Tpre90'] + C, ['Tpre90'])
z = N[N.expo >= 1]
for lo, hi in [(30, 75), (75, 105), (105, 135), (135, 200)]:
    w = z[(z.E >= lo) & (z.E < hi)]
    for y in ['q10', 'F30_act', 'F30_mean', 'cost']: run(f'N frost-exposed, mean onset day {lo}-{hi}', w, y, ['anomT'] + C, ['anomT'])
for lab, s in [('2008-2019', z.py <= 2019), ('2020-2022', (z.py >= 2020) & (z.py <= 2022)), ('2023-2025', z.py >= 2023)]:
    for y in ['F30_act', 'F30_mean', 'cost']: run(f'N frost-exposed {lab}', z[s], y, ['anomT'] + C, ['anomT'])
# leave one year out
for yv in sorted(z.py.unique()):
    if (z.py == yv).sum() < 500: continue
    r = clib.fe(z[z.py != yv], 'F30_act', ['anomT'] + C, ['gid']); R.append(clib.row(f'N frost-exposed without {yv}', r, 'anomT', outcome='F30_act')); print('without', yv, round(r['anomT'], 3), round(r['anomT_lo'], 3), round(r['anomT_hi'], 3))
# species level: share of species whose frost days after onset rise with the preseason anomaly (>= 20 units)
rows = []
for sp, w in z.groupby('sp'):
    if len(w) < 20: continue
    M = clib.demean(w[['F30_act', 'anomT', 'yr']].values, [pd.factorize(w.gid)[0]])
    if M[:, 1].std() < 0.2: continue
    b = np.linalg.lstsq(M[:, 1:], M[:, 0], rcond=None)[0]; rows.append(dict(sp=sp, b=b[0], n=len(w)))
S = pd.DataFrame(rows); print('species slopes', len(S), 'share positive', (S.b > 0).mean(), 'median', S.b.median()); S.to_csv(clib.ROOT + 'results/h5_species_slopes.tsv', sep='\t', index=False)
R.append(dict(test='N frost-exposed, species with >= 20 units: share with more frost days after onset per degree', term='share', est=(S.b > 0).mean(), n=len(S)))
pd.DataFrame(R).to_csv(clib.ROOT + 'results/h5_frost_more.tsv', sep='\t', index=False, float_format='%.4f')
