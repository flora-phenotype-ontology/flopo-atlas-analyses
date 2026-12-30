"""POST HOC (after seeing that season length rises more in late species): is that a different responsiveness, or the same response to differently
placed months? Each species on its OWN windows: anomT (3 months to the month of mean onset) and anomT_q90 (3 months to the month of mean end),
each interacted with earliness (cross-fitted, per 30 days), with species x cell effects and then also cell-year effects."""
import numpy as np, pandas as pd, sys; sys.path.insert(0, '/mnt/data1/leechuck/paper-f/community/scripts'); import clib
g = clib.load(); R = []; g['half'] = g.py % 2; g['dur'] = g.en - g.on; g['dur10'] = g.en10 - g.on10; g['yr'] = g.py - 2020
def prep(z, y):
    z = z.dropna(subset=[y, 'on', 'anomT_q90']).copy(); m = z.groupby(['gid', 'half']).on.agg(['mean', 'count']).reset_index(); m['half'] = 1 - m.half; m = m[m['count'] >= 2].rename(columns={'mean': 'E'})[['gid', 'half', 'E']]
    z = z.merge(m, on=['gid', 'half']); z['fg'] = z.gid * 2 + z.half; z = z[z.groupby('fg')[y].transform('count') >= 2]; z = z[z.groupby('cyid')[y].transform('count') >= 5].copy(); z['Ec'] = (z.E - z.groupby('cell').E.transform('mean')) / 30
    z['AxE'] = z.anomT * z.Ec; z['A9'] = z.anomT_q90; z['A9xE'] = z.A9 * z.Ec; z['ExYr'] = z.Ec * z.yr; z['TcxE'] = z.Tc * z.Ec; return z
for reg in ['N', 'NAm', 'Eur', 'S']:
    zz = g[g.reg == reg] if reg in ('N', 'S') else g[g.cont == reg]
    for y in ['on', 'en', 'dur', 'dur10']:
        z = prep(zz, y)
        for tag, xs, grp, want in [('own windows, species x cell effects', ['anomT', 'AxE', 'A9', 'A9xE', 'anomP', 'yr', 'ExYr', 'logn', 'logeff'], ['fg'], ['anomT', 'AxE', 'A9', 'A9xE']),
                                   ('own windows + cell-year effects', ['anomT', 'AxE', 'A9', 'A9xE', 'ExYr', 'logn'], ['fg', 'cyid'], ['anomT', 'AxE', 'A9', 'A9xE']),
                                   ('own onset window only, species x cell effects', ['anomT', 'AxE', 'anomP', 'yr', 'ExYr', 'logn', 'logeff'], ['fg'], ['anomT', 'AxE']),
                                   ('own windows + cell-year effects + community T x earliness', ['anomT', 'AxE', 'A9', 'A9xE', 'TcxE', 'ExYr', 'logn'], ['fg', 'cyid'], ['AxE', 'A9xE', 'TcxE'])]:
            r = clib.fe(z, y, xs, grp)
            for t in want: o = clib.row(f'{reg} {tag}', r, t, outcome=y); R.append(o); print(reg, y, tag, t, 'est %.3f (%.3f, %.3f) n %d sp %d' % (o['est'], o['lo'], o['hi'], o['n'], o['species']), flush=True)
    if reg == 'N': print('corr anomT, anomT_q90 within species x cell', np.corrcoef(clib.demean(z[['anomT', 'A9']].values, [pd.factorize(z.fg)[0]]).T)[0, 1], 'SD of Ec', z.Ec.std())
pd.DataFrame(R).to_csv(clib.ROOT + 'results/h1_own_windows.tsv', sep='\t', index=False, float_format='%.4f')
