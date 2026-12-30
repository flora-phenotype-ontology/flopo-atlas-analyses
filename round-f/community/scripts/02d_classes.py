"""POST HOC: response of onset, end and season length to the species' own windows, by class of mean onset day (cross-fitted: class from the other
half of the years). Also the placebo (climate permuted among the years of a species x cell) for the end-window terms."""
import numpy as np, pandas as pd, sys; sys.path.insert(0, '/mnt/data1/leechuck/paper-f/community/scripts'); import clib
rng = np.random.default_rng(9); g = clib.load(); R = []; g['half'] = g.py % 2; g['dur'] = g.en - g.on; g['dur10'] = g.en10 - g.on10; g['yr'] = g.py - 2020; g['A9'] = g.anomT_q90
g = g.dropna(subset=['A9']); m = g.groupby(['gid', 'half']).on.agg(['mean', 'count']).reset_index(); m['half'] = 1 - m.half; m = m[m['count'] >= 2].rename(columns={'mean': 'E'})[['gid', 'half', 'E']]
g = g.merge(m, on=['gid', 'half']); g['fg'] = g.gid * 2 + g.half; g = g[g.groupby('fg').on.transform('count') >= 2].copy()
edges = [30, 90, 120, 150, 180, 210, 240, 336]; g['cls'] = pd.cut(g.E, edges, right=False, labels=False)
print(g.groupby(['reg', 'cls']).agg(units=('sp', 'size'), species=('sp', 'nunique'), E=('E', 'mean'), dur=('dur', 'mean')))
XS = ['anomT', 'A9', 'anomP', 'yr', 'logn', 'logeff']
for reg in ['N', 'NAm', 'Eur', 'S']:
    zz = g[g.reg == reg] if reg in ('N', 'S') else g[g.cont == reg]
    for c in range(len(edges) - 1):
        z = zz[zz.cls == c]
        if z.sp.nunique() < 30: continue
        for y in ['on', 'en', 'dur', 'on10', 'en10', 'dur10']:
            r = clib.fe(z, y, XS, ['fg'])
            if r is None: continue
            # uniform degree: both windows one degree warmer -> sum of the two coefficients (delta method needs the covariance; refit with a rotated basis)
            z2 = z.copy(); z2['both'] = z2.anomT; z2['dA9'] = z2.A9 - z2.anomT; r2 = clib.fe(z2, y, ['both', 'dA9', 'anomP', 'yr', 'logn', 'logeff'], ['fg'])   # y = b1*T + b2*A9 = (b1+b2)*T + b2*(A9-T)
            for t, rr, nm in [('anomT', r, 'onset window'), ('A9', r, 'end window'), ('both', r2, 'both windows')]:
                o = clib.row(f'{reg} class {edges[c]}-{edges[c + 1]}', rr, t, outcome=y, window=nm, Emean=z.E.mean(), lo_day=edges[c], hi_day=edges[c + 1], reg=reg); R.append(o)
            if y in ('on', 'en', 'dur'): print(reg, edges[c], y, 'onsetwin %.2f endwin %.2f (%.2f, %.2f) both %.2f (%.2f, %.2f) sp %d n %d' % (r['anomT'], r['A9'], r['A9_lo'], r['A9_hi'], r2['both'], r2['both_lo'], r2['both_hi'], r['species'], r['n']), flush=True)
    # same with cell-year effects (classes pooled: class-specific slopes in one model)
    z = zz[zz.groupby('cyid').on.transform('count') >= 5].copy(); xs = []
    for c in range(len(edges) - 1):
        if (z.cls == c).sum() < 500: continue
        z[f'T_{c}'] = z.anomT * (z.cls == c); z[f'A9_{c}'] = z.A9 * (z.cls == c); z[f'yr_{c}'] = z.yr * (z.cls == c); xs += [f'T_{c}', f'A9_{c}', f'yr_{c}']
    for y in ['on', 'en', 'dur', 'dur10']:
        r = clib.fe(z, y, xs + ['logn'], ['fg', 'cyid'])
        for t in xs:
            if t.startswith('yr'): continue
            c = int(t.split('_')[1]); R.append(clib.row(f'{reg} class {edges[c]}-{edges[c + 1]}, cell-year effects', r, t, outcome=y, window='onset window' if t[0] == 'T' else 'end window', lo_day=edges[c], hi_day=edges[c + 1], reg=reg))
        print(reg, y, 'cell-year FE, end window by class', [round(r[t], 2) for t in xs if t.startswith('A9')], flush=True)
# placebo, north: permute the two anomalies jointly among the years of each species x cell-half
z = g[g.reg == 'N'].copy(); z['Ec'] = (z.E - z.groupby('cell').E.transform('mean')) / 30; d = []
for _ in range(100):
    o = np.lexsort((rng.random(len(z)), z.fg.values)); s = np.argsort(z.fg.values, kind='stable'); v = z[['anomT', 'A9']].values.copy(); v[s] = z[['anomT', 'A9']].values[o]; w = z.copy(); w['anomT'] = v[:, 0]; w['A9'] = v[:, 1]; w['AxE'] = w.anomT * w.Ec; w['A9xE'] = w.A9 * w.Ec; w['ExYr'] = w.Ec * w.yr
    r = clib.fe(w, 'en', ['anomT', 'AxE', 'A9', 'A9xE', 'anomP', 'yr', 'ExYr', 'logn', 'logeff'], ['fg']); r2 = clib.fe(w, 'dur', ['anomT', 'AxE', 'A9', 'A9xE', 'anomP', 'yr', 'ExYr', 'logn', 'logeff'], ['fg']); d.append([r['A9xE'], r['A9'], r2['A9xE']])
d = np.array(d)
for k, nm in enumerate(['en A9xE', 'en A9', 'dur A9xE']): R.append(dict(test='N placebo (climate permuted among years) ' + nm, term=nm, est=d[:, k].mean(), lo=np.percentile(d[:, k], 2.5), hi=np.percentile(d[:, k], 97.5), n=100)); print('placebo', nm, np.round([d[:, k].mean(), np.percentile(d[:, k], 2.5), np.percentile(d[:, k], 97.5)], 3))
pd.DataFrame(R).to_csv(clib.ROOT + 'results/h1_classes.tsv', sep='\t', index=False, float_format='%.4f')
