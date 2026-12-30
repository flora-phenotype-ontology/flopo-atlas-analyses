"""H1 continued: peak and end with observer and equal-number controls, continents, placebo; season length by earliness; community spread on a
balanced panel; POST HOC: sensitivity to each species' own preseason identified within cell-year (cell-year fixed effects)."""
import numpy as np, pandas as pd, sys; sys.path.insert(0, '/mnt/data1/leechuck/paper-f/community/scripts'); import clib
rng = np.random.default_rng(2); g = clib.load(); R = []; g['half'] = g.py % 2; g['dur'] = g.en - g.on; g['dur10'] = g.en10 - g.on10
def prep(z, y, eby):
    z = z.dropna(subset=[y, eby]).copy(); m = z.groupby(['gid', 'half'])[eby].agg(['mean', 'count']).reset_index(); m['half'] = 1 - m.half; m = m[m['count'] >= 2].rename(columns={'mean': 'E'})[['gid', 'half', 'E']]
    z = z.merge(m, on=['gid', 'half']); z['fg'] = z.gid * 2 + z.half; z = z[z.groupby('fg')[y].transform('count') >= 2]; z = z[z.groupby('cyid')[y].transform('count') >= 5].copy(); z['Ec'] = (z.E - z.groupby('cell').E.transform('mean')) / 30; return z
def run(tag, z, y, eby='on', T='Tc', extra=(), shuffle=0):
    z = prep(z, y, eby)
    def one(zz):
        zz = zz.copy(); zz['TxE'] = zz[T] * zz.Ec; zz['ExYr'] = zz.Ec * (zz.py - 2020); xs = ['TxE', 'logn', 'ExYr']
        for e in extra: zz['Ex' + e] = zz.Ec * zz[e]; xs.append('Ex' + e)
        return clib.fe(zz, y, xs, ['fg', 'cyid'])
    r = one(z); o = clib.row(tag, r, 'TxE', outcome=y, Eby=eby, T=T, extra='+'.join(extra)); R.append(o); print(tag, y, 'E by', eby, T, extra, 'est %.3f (%.3f, %.3f) n %d sp %d' % (o['est'], o['lo'], o['hi'], o['n'], o['species']), flush=True)
    if shuffle:
        d = [one(clib.shuffle_cellyear(z, [T], rng))['TxE'] for _ in range(shuffle)]; R.append(dict(test=tag + ' placebo', term='TxE', est=np.mean(d), lo=np.percentile(d, 2.5), hi=np.percentile(d, 97.5), n=shuffle, outcome=y, Eby=eby, T=T)); print('   placebo', np.round([np.mean(d), np.percentile(d, 2.5), np.percentile(d, 97.5)], 3), flush=True)
N = g[g.reg == 'N']; S = g[g.reg == 'S']
for T in ['Tc', 'Tcal']:
    for y, y10, eff in [('on', 'on10', 'eff_q10'), ('md', 'md10', 'eff_med'), ('en', 'en10', 'eff_q90'), ('dur', 'dur10', 'effw')]:
        run('N', N, y, 'on', T, shuffle=100 if T == 'Tc' else 0); run('N + observer timing', N, y, 'on', T, extra=(eff,)); run('N + all observer timing', N, y, 'on', T, extra=('eff_q10', 'eff_med', 'eff_q90')); run('N equal numbers', N, y10, 'on', T); run('S', S, y, 'on', T); run('S equal numbers', S, y10, 'on', T)
        for c in ['NAm', 'Eur']: run(c, N[N.cont == c], y, 'on', T); run(c + ' equal numbers', N[N.cont == c], y10, 'on', T)
        for lab, s in [('N 2008-2019', N.py <= 2019), ('N 2020-2022', (N.py >= 2020) & (N.py <= 2022)), ('N 2023-2025', N.py >= 2023)]:
            zz = N[s].copy(); zz['half'] = 0; zz2 = zz.copy()   # within a short period: earliness from all years of the species x cell outside the period is not available; use all-years E of the full data
            E = N.groupby('gid').on.mean().rename('E'); zz = zz.join(E, on='gid'); zz['fg'] = zz.gid; zz = zz[zz.groupby('fg')[y].transform('count') >= 2]; zz = zz[zz.groupby('cyid')[y].transform('count') >= 5].copy(); zz['Ec'] = (zz.E - zz.groupby('cell').E.transform('mean')) / 30
            zz['TxE'] = zz[T] * zz.Ec; zz['ExYr'] = zz.Ec * (zz.py - 2020); r = clib.fe(zz, y, ['TxE', 'logn', 'ExYr'], ['fg', 'cyid']); o = clib.row(lab + ' (E from all years)', r, 'TxE', outcome=y, Eby='on', T=T); R.append(o); print(lab, y, T, 'est %.3f (%.3f, %.3f)' % (o['est'], o['lo'], o['hi']), flush=True)
# community spread on a balanced panel: species with a unit in each of 2019-2025 in the cell; SD and 10-90% range over species of onset, peak, end
B = g[(g.py >= 2019)]; B = B[B.groupby('gid').py.transform('count') == 7]; B = B[B.groupby('cyid').sp.transform('count') >= 15]
cy = B.groupby(['cell', 'py']).agg(sd_on=('on', 'std'), sd_md=('md', 'std'), sd_en=('en', 'std'), r_on=('on', lambda v: v.quantile(.9) - v.quantile(.1)), first=('on', lambda v: v.quantile(.1)), last=('en', lambda v: v.quantile(.9)), sd_on10=('on10', 'std'), sd_en10=('en10', 'std'),
                                 Tc=('Tc', 'first'), Tcal=('Tcal', 'first'), by=('by', 'first'), reg=('reg', 'first'), nsp=('sp', 'size'), effw=('effw', 'first'), eff_q10=('eff_q10', 'first'), eff_q90=('eff_q90', 'first'), sp=('sp', 'first')).reset_index()
cy['span'] = cy['last'] - cy['first']; cy['yr'] = cy.py - 2020; print('balanced panel', cy.groupby('reg').agg(cells=('cell', 'nunique'), cellyears=('cell', 'size'), species=('nsp', 'mean'), sd_on=('sd_on', 'mean'), span=('span', 'mean')))
for reg in ['N', 'S']:
    z = cy[cy.reg == reg]
    if z.cell.nunique() < 8: continue
    for T in ['Tc', 'Tcal']:
        for y in ['sd_on', 'sd_md', 'sd_en', 'sd_on10', 'sd_en10', 'r_on', 'first', 'last', 'span']:
            r = clib.fe(z, y, [T, 'yr', 'eff_q10', 'eff_q90'], ['cell']); o = clib.row(f'{reg} balanced panel 2019-2025', r, T, outcome=y, T=T, mean=z[y].mean()); R.append(o); print(reg, 'panel', y, T, 'est %.3f (%.3f, %.3f) n %d' % (o['est'], o['lo'], o['hi'], o['n']), flush=True)
# POST HOC: own preseason anomaly with cell-year fixed effects (identified from differences between the windows of species of one cell and year)
for reg, z in [('N', N), ('S', S)]:
    z = prep(z, 'on', 'on'); z['AxE'] = z.anomT * z.Ec; z['yr'] = z.py - 2020; z['ExYr'] = z.Ec * z.yr
    for tag, xs, grp in [('own window, species x cell effects only', ['anomT', 'AxE', 'anomP', 'yr', 'logn', 'logeff'], ['fg']), ('own window, + cell-year effects', ['anomT', 'AxE', 'anomP', 'logn', 'ExYr'], ['fg', 'cyid'])]:
        r = clib.fe(z, 'on', xs, grp)
        for t in ['anomT', 'AxE']: o = clib.row(f'{reg} {tag} (post hoc)', r, t, outcome='on', T='anomT'); R.append(o); print(reg, tag, t, 'est %.3f (%.3f, %.3f) n %d' % (o['est'], o['lo'], o['hi'], o['n']), flush=True)
    print(reg, 'SD of anomT within cell-year', (z.anomT - z.groupby('cyid').anomT.transform('mean')).std(), 'overall within species x cell', (z.anomT - z.groupby('fg').anomT.transform('mean')).std())
pd.DataFrame(R).to_csv(clib.ROOT + 'results/h1_more.tsv', sep='\t', index=False, float_format='%.4f')
