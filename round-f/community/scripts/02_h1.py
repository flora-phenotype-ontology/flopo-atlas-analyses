"""H1: do the early species of a cell advance more than its late species in a warm year?
dev(onset) ~ species x cell FE + cell-year FE + b * T(cell-year) * E(species, cell); E in units of 30 days, centred within the cell.
E definitions: 'half' (cross-fitted: mean onset in the other half of the years, odd/even), 'all' (all years), 'other' (species' mean onset in other cells)."""
import numpy as np, pandas as pd, sys; sys.path.insert(0, '/mnt/data1/leechuck/paper-f/community/scripts'); import clib
rng = np.random.default_rng(1); g = clib.load(); R = []
g['effon'] = g.eff_q10; g['half'] = g.py % 2
def prep(z, y, Edef):
    z = z.dropna(subset=[y]).copy()
    if Edef == 'all':
        z['E'] = z.groupby('gid')[y].transform('mean'); z['fg'] = z.gid
    elif Edef == 'half':
        m = z.groupby(['gid', 'half'])[y].agg(['mean', 'count']).reset_index(); m['half'] = 1 - m.half; m = m[m['count'] >= 2].rename(columns={'mean': 'E'})[['gid', 'half', 'E']]
        z = z.merge(m, on=['gid', 'half']); z['fg'] = z.gid * 2 + z.half                         # FE per species x cell x half: E is constant within it
    elif Edef == 'other':
        s = z.groupby(['sp', 'cell'])[y].mean().reset_index(); tot = s.groupby('sp')[y].agg(['sum', 'count']).reset_index(); s = s.merge(tot, on='sp'); s = s[s['count'] >= 2]; s['E'] = (s['sum'] - s[y]) / (s['count'] - 1)
        z = z.merge(s[['sp', 'cell', 'E']], on=['sp', 'cell']); z['fg'] = z.gid
    z = z[z.groupby('fg')[y].transform('count') >= 2]; z = z[z.groupby('cyid')[y].transform('count') >= 5].copy()
    z['Ec'] = (z.E - z.groupby('cell').E.transform('mean')) / 30
    return z
def run(tag, z, y, Edef, T='Tc', extra=(), shuffle=0, **kw):
    z = prep(z, y, Edef)
    def one(zz):
        zz = zz.copy(); zz['TxE'] = zz[T] * zz.Ec; xs = ['TxE', 'logn']; zz['ExYr'] = zz.Ec * (zz.py - 2020); xs.append('ExYr')
        for e in extra: zz['Ex' + e] = zz.Ec * zz[e]; xs.append('Ex' + e)
        return clib.fe(zz, y, xs, ['fg', 'cyid'])
    r = one(z); R.append(clib.row(tag, r, 'TxE', outcome=y, Edef=Edef, T=T, extra='+'.join(extra), **kw)); print(tag, y, Edef, T, extra, {k: round(v, 3) for k, v in R[-1].items() if isinstance(v, float)}, flush=True)
    if shuffle:
        d = [one(clib.shuffle_cellyear(z, [T], rng))['TxE'] for _ in range(shuffle)]; R.append(dict(test=tag + ' placebo', term='TxE', est=np.mean(d), lo=np.percentile(d, 2.5), hi=np.percentile(d, 97.5), n=shuffle, outcome=y, Edef=Edef, T=T)); print('   placebo', np.round([np.mean(d), np.std(d), np.percentile(d, 2.5), np.percentile(d, 97.5)], 3), flush=True)
N = g[g.reg == 'N']; S = g[g.reg == 'S']
for Edef in ['half', 'all', 'other']:
    for T in ['Tc', 'Tcal']:
        run('N', N, 'on', Edef, T, shuffle=200 if (Edef == 'half') else 0)
        run('N +observer onset', N, 'on', Edef, T, extra=('effon',))
        run('N equal numbers', N, 'on10', Edef, T)
        run('S', S, 'on', Edef, T, shuffle=200 if (Edef == 'half' and T == 'Tc') else 0)
for c in ['NAm', 'Eur', 'Asia']: run(c, N[N.cont == c], 'on', 'half')
run('N 2008-2019', N[N.py <= 2019], 'on', 'all'); run('N 2020-2025', N[N.py >= 2020], 'on', 'all'); run('N 2020-2022', N[(N.py >= 2020) & (N.py <= 2022)], 'on', 'all'); run('N 2023-2025', N[N.py >= 2023], 'on', 'all')
for y in ['md', 'en']:
    run('N', N, y, 'half'); run('N', N, y, 'half', 'Tcal')
# earliness by the season centre instead of the onset (classes as in round E): early third against late third of the cell
z = prep(N, 'on', 'half'); q = z.groupby('cell').E.transform(lambda v: v.rank(pct=True)); z['late'] = (q > 2 / 3) * 1.0; z['mid'] = ((q > 1 / 3) & (q <= 2 / 3)) * 1.0
for T in ['Tc', 'Tcal']:
    zz = z.copy(); zz['Txlate'] = zz[T] * zz.late; zz['Txmid'] = zz[T] * zz.mid; zz['lxyr'] = zz.late * (zz.py - 2020); zz['mxyr'] = zz.mid * (zz.py - 2020)
    r = clib.fe(zz, 'on', ['Txlate', 'Txmid', 'logn', 'lxyr', 'mxyr'], ['fg', 'cyid'])
    for t in ['Txlate', 'Txmid']: R.append(clib.row('N thirds (against early third)', r, t, outcome='on', Edef='half', T=T)); print(R[-1])
    print('mean E by third', zz.groupby(['late', 'mid']).E.mean().round(1).to_dict())
# without cell-year effects: every species on its own preseason anomaly, slope by earliness (round-E design, for comparison)
z = prep(N, 'on', 'half'); z['AxE'] = z.anomT * z.Ec; z['yr'] = z.py - 2020
r = clib.fe(z, 'on', ['anomT', 'AxE', 'anomP', 'yr', 'logn', 'logeff'], ['fg']); R.append(clib.row('N own window, no cell-year FE', r, 'AxE', outcome='on', Edef='half', T='anomT')); R.append(clib.row('N own window, no cell-year FE', r, 'anomT', outcome='on', Edef='half', T='anomT')); print(R[-2], R[-1])
pd.DataFrame(R).to_csv(clib.ROOT + 'results/h1_interaction.tsv', sep='\t', index=False, float_format='%.4f')
