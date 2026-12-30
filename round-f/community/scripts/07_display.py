"""H4: community flowering display (share of photographs with flowers among all plant photographs) per cell and season year.
Periods per cell: early / middle / late = terciles of the dates of the cell's flowering photographs between their 5th and 95th percentile (all years).
Outcomes: dip = log(middle share) - mean(log early share, log late share); spread = share-weighted SD of the week; late share; number of peaks."""
import numpy as np, pandas as pd, sys; sys.path.insert(0, '/mnt/data1/leechuck/paper-f/community/scripts'); import clib
rng = np.random.default_rng(5); W = pd.read_parquet(clib.ROOT + 'data/weekly.parquet'); W = W[(W.sy >= 2016) & (W.sy <= 2025)]
tot = W.groupby(['cell', 'sy']).n.sum().rename('ntot'); W = W.join(tot, on=['cell', 'sy']); W = W[W.ntot >= 2000]
ny = W.drop_duplicates(['cell', 'sy']).groupby('cell').sy.count(); W = W[W.cell.isin(ny[ny >= 5].index)].copy(); print('cells', W.cell.nunique(), 'cell-years', len(W.drop_duplicates(['cell', 'sy'])))
G = np.load(clib.SENS + 'cru2_tmp.npy'); clim = np.nanmean(G[12:372].reshape(30, 12, 90, 180), 0)
def curve(W, wcol='n', fcol='fl'):
    a = W.groupby(['cell', 'sy', 'wk'])[[wcol, fcol]].sum().reset_index(); N = a.pivot_table(index=['cell', 'sy'], columns='wk', values=wcol, fill_value=0).reindex(columns=range(52), fill_value=0); F = a.pivot_table(index=['cell', 'sy'], columns='wk', values=fcol, fill_value=0).reindex(columns=range(52), fill_value=0); return N, F
def measures(N, F, tag):
    rows = []
    for cell in N.index.get_level_values(0).unique():
        n = N.loc[cell].values.astype(float); f = F.loc[cell].values.astype(float); yrs = N.loc[cell].index.values
        cf = np.cumsum(f.sum(0)) / f.sum(); w05, t1, t2, w95 = [int(np.searchsorted(cf, q)) for q in (.05, 1 / 3, 2 / 3, .95)]
        if not (w05 < t1 < t2 < w95): continue
        cy = cell // 512 - 64; cx = cell % 512 - 128; south = cy < 0; i = cy + 45; j = cx + 90
        per = [(w05, t1), (t1, t2), (t2, w95 + 1)]
        for k, y in enumerate(yrs):
            if n[k, w05:w95 + 1].min() < 15: continue                                         # every week of the season needs photographs
            sh = [f[k, a:b].sum() / n[k, a:b].sum() for a, b in per]
            if min(sh) <= 0: continue
            s = f[k, w05:w95 + 1] / n[k, w05:w95 + 1]; wk = np.arange(w05, w95 + 1); mu = (s * wk).sum() / s.sum(); sd = np.sqrt((s * (wk - mu) ** 2).sum() / s.sum()) * 7
            sm = np.convolve(np.pad(s, 2, mode='edge'), np.ones(5) / 5, mode='valid'); pk = [x for x in range(1, len(sm) - 1) if sm[x] > sm[x - 1] and sm[x] >= sm[x + 1]]; top = sm.max()
            # peaks with prominence of at least 15% of the maximum
            npk = 0
            for x in pk:
                l = sm[:x + 1][::-1]; r_ = sm[x:]; lm = l[:np.argmax(l > sm[x])].min() if (l > sm[x]).any() else l.min(); rm = r_[:np.argmax(r_ > sm[x])].min() if (r_ > sm[x]).any() else r_.min()
                if sm[x] - max(lm, rm) >= 0.15 * top: npk += 1
            # temperature anomaly of the months of each period (season day -> calendar month)
            Ts = []
            for a, b in per:
                d0 = a * 7; d1 = b * 7 - 1; ms = sorted({int(((d + (182 if south else 0)) % 365) // 30.4375) + (12 if (south and d >= 183) else 0) for d in range(d0, d1 + 1, 7)})
                t = [(y - 1990) * 12 + (m + 0 if not south else m) for m in ms]; t = [x for x in t if 0 <= x < G.shape[0]]
                Ts.append(np.mean([G[x, i, j] - clim[x % 12, i, j] for x in t]) if t else np.nan)
            rows.append(dict(cell=cell, py=y, dip=np.log(sh[1]) - 0.5 * (np.log(sh[0]) + np.log(sh[2])), le=np.log(sh[0]), lm=np.log(sh[1]), ll=np.log(sh[2]), sd=sd, mu=mu * 7, npk=npk, bim=(npk >= 2) * 100.0, Te=Ts[0], Tm=Ts[1], Tl=Ts[2],
                             lnn=np.log(n[k].sum()), she=sh[0], shm=sh[1], shl=sh[2], lat=cy * 2 + 1, lon=cx * 2 + 1, tag=tag, len_m=(t2 - t1) * 7, w05=w05, t1=t1, t2=t2, w95=w95))
    D = pd.DataFrame(rows); D['Tall'] = D[['Te', 'Tm', 'Tl']].mean(1); D['yr'] = D.py - 2020; D['reg'] = np.where(D.lat > 0, 'N', 'S'); D['cont'] = np.where(D.reg == 'S', 'S', np.where(D.lon < -30, 'NAm', np.where(D.lon < 60, 'Eur', 'Asia')))
    D['by'] = pd.factorize((np.floor(D.lat / 6) * 1000 + np.floor(D.lon / 6)).astype(int).astype(str) + '_' + D.py.astype(str))[0]; D['sp'] = 0
    D = D[D.groupby('cell').py.transform('count') >= 5]; return D
R = []
def run(tag, z, y, xs, want, shuffle=0, **kw):
    r = clib.fe(z, y, xs, ['cell'])
    if r is None: return
    for t in want:
        o = clib.row(tag, r, t, outcome=y, cells=z.cell.nunique(), mean=z[y].mean(), **kw); R.append(o); print(tag, y, t, 'est %.4f (%.4f, %.4f) n %d cells %d' % (o['est'], o['lo'], o['hi'], o['n'], o['cells']), flush=True)
    if shuffle:
        tc = [x for x in xs if x.startswith('T')]; d = np.array([[clib.fe(clib.shuffle_cellyear(z, tc, rng), y, xs, ['cell'])[t] for t in want] for _ in range(shuffle)])
        for q, t in enumerate(want): R.append(dict(test=tag + ' placebo', term=t, est=d[:, q].mean(), lo=np.percentile(d[:, q], 2.5), hi=np.percentile(d[:, q], 97.5), outcome=y, n=shuffle)); print('   placebo', t, np.round([d[:, q].mean(), np.percentile(d[:, q], 2.5), np.percentile(d[:, q], 97.5)], 4), flush=True)
def battery(D, tag, sh=0):
    for reg in ['N', 'S', 'NAm', 'Eur']:
        z = D[D.reg == reg] if reg in ('N', 'S') else D[D.cont == reg]
        if z.cell.nunique() < 8: continue
        s = sh if reg == 'N' else 0
        run(f'{tag} {reg}', z, 'dip', ['Tm', 'Te', 'Tl', 'yr', 'lnn'], ['Tm', 'Te', 'Tl'], s); run(f'{tag} {reg}', z, 'dip', ['Tall', 'yr', 'lnn'], ['Tall'], s)
        run(f'{tag} {reg}', z, 'sd', ['Tall', 'yr', 'lnn'], ['Tall'], s); run(f'{tag} {reg}', z, 'sd', ['Te', 'Tm', 'Tl', 'yr', 'lnn'], ['Te', 'Tm', 'Tl']); run(f'{tag} {reg}', z, 'mu', ['Tall', 'yr', 'lnn'], ['Tall'])
        run(f'{tag} {reg}', z, 'bim', ['Tall', 'yr', 'lnn'], ['Tall'], s); run(f'{tag} {reg}', z, 'bim', ['Te', 'Tm', 'Tl', 'yr', 'lnn'], ['Te', 'Tm', 'Tl'])
        run(f'{tag} {reg}', z, 'le', ['Te', 'yr', 'lnn'], ['Te']); run(f'{tag} {reg}', z, 'lm', ['Tm', 'Te', 'yr', 'lnn'], ['Tm', 'Te']); run(f'{tag} {reg}', z, 'll', ['Tl', 'Tm', 'Te', 'yr', 'lnn'], ['Tl', 'Tm', 'Te'], s)
N, F = curve(W); D = measures(N, F, 'all species'); print(D.groupby('reg').agg(cells=('cell', 'nunique'), cy=('cell', 'size'), dip=('dip', 'mean'), sd=('sd', 'mean'), bim=('bim', 'mean'), she=('she', 'mean'), shm=('shm', 'mean'), shl=('shl', 'mean'), lenm=('len_m', 'mean'))); battery(D, 'all species', 200)
# composition fixed: species with >= 5 photographs in every analysed year of the cell; each species' photographs reweighted to its mean annual number
keep = D[['cell', 'py']].rename(columns={'py': 'sy'}); V = W.merge(keep, on=['cell', 'sy']); nyc = keep.groupby('cell').sy.count().rename('nyc')
s = V.groupby(['cell', 'sp', 'sy']).n.sum().rename('nsy').reset_index(); s = s[s.nsy >= 5]; k = s.groupby(['cell', 'sp']).agg(k=('sy', 'count'), mean_n=('nsy', 'mean')).join(nyc, on='cell'); k = k[k.k == k.nyc]
V = V.merge(s, on=['cell', 'sp', 'sy']).join(k[['mean_n']], on=['cell', 'sp'], how='inner'); V['w'] = V.mean_n / V.nsy; V['wn'] = V.n * V.w; V['wf'] = V.fl * V.w
print('fixed panel: species x cell', len(k), 'share of photographs kept', V.n.sum() / W.merge(keep, on=['cell', 'sy']).n.sum())
N2, F2 = curve(V, 'wn', 'wf'); D2 = measures(N2, F2, 'fixed composition'); battery(D2, 'fixed composition')
pd.concat([D, D2]).to_csv(clib.ROOT + 'results/h4_cellyears.tsv', sep='\t', index=False, float_format='%.4f'); pd.DataFrame(R).to_csv(clib.ROOT + 'results/h4_display.tsv', sep='\t', index=False, float_format='%.5f')
