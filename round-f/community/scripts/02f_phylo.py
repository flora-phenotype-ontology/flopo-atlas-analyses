"""Lineage control for the gradient of post hoc 1: family- (or genus-) specific slopes of the end-window anomaly are absorbed, so the gradient
(end-window anomaly x earliness, per 30 days) is identified among species of the same family (genus) only. Frisch-Waugh: all variables are demeaned
by species x cell x half, then residualised within each family (genus) on the demeaned end-window anomaly (and on the onset-window anomaly)."""
import numpy as np, pandas as pd, sys; sys.path.insert(0, '/mnt/data1/leechuck/paper-f/community/scripts'); import clib
g = clib.load(); R = []; g['half'] = g.py % 2; g['dur'] = g.en - g.on; g['yr'] = g.py - 2020; g['A9'] = g.anomT_q90; g = g.dropna(subset=['A9'])
m = g.groupby(['gid', 'half']).on.agg(['mean', 'count']).reset_index(); m['half'] = 1 - m.half; m = m[m['count'] >= 2].rename(columns={'mean': 'E'})[['gid', 'half', 'E']]
g = g.merge(m, on=['gid', 'half']); g['fg'] = g.gid * 2 + g.half; g = g[g.groupby('fg').on.transform('count') >= 2].copy(); g = g[g.reg == 'N'].copy()
tx = pd.read_csv('/home/leechuck/tmp/paper-d/flowering/data/obs-taxa.tsv', sep='\t').drop_duplicates('species_taxon_id').set_index('species_taxon_id').taxon
w = pd.read_csv('/mnt/data2/leechuck/flopoontology/local-corpora/wcvp/raw/wcvp_names.csv', sep='|', usecols=['family', 'genus', 'taxon_status'], dtype=str); w = w[w.taxon_status == 'Accepted']; gf = w.groupby('genus').family.agg(lambda v: v.mode().iat[0])
g['genus'] = tx.reindex(g.sp).str.split().str[0].values; g['family'] = g.genus.map(gf).fillna('unknown'); g['Ec'] = (g.E - g.groupby('cell').E.transform('mean')) / 30
print('families', g.family.nunique(), 'genera', g.genus.nunique(), 'species', g.sp.nunique())
for y in ['en', 'dur', 'on']:
    z = g.copy(); z['AxE'] = z.anomT * z.Ec; z['A9xE'] = z.A9 * z.Ec; z['ExYr'] = z.Ec * z.yr; xs = ['anomT', 'A9', 'AxE', 'A9xE', 'anomP', 'yr', 'ExYr', 'logn', 'logeff']
    r = clib.fe(z, y, xs, ['fg']); o = clib.row('N no lineage control', r, 'A9xE', outcome=y); R.append(o); print(y, 'none', 'A9xE %.3f (%.3f, %.3f)' % (o['est'], o['lo'], o['hi']))
    M = clib.demean(z[[y] + xs].values, [pd.factorize(z.fg)[0]]); D = pd.DataFrame(M, columns=[y] + xs, index=z.index)
    for lev in ['family', 'genus']:
        Q = D.copy(); keep = [c for c in [y] + xs if c not in ('anomT', 'A9')]
        for k, idx in z.groupby(lev).indices.items():
            B = D[['anomT', 'A9']].values[idx]; V = D[keep].values[idx]
            if len(idx) < 3: Q.iloc[idx, [Q.columns.get_loc(c) for c in keep]] = 0; continue
            coef = np.linalg.lstsq(B, V, rcond=None)[0]; Q.iloc[idx, [Q.columns.get_loc(c) for c in keep]] = V - B @ coef
        xk = [c for c in keep if c != y]; b, se = clib.ols_cl(Q[y].values, Q[xk].values, z.by.values); j = xk.index('A9xE'); j2 = xk.index('AxE')
        R.append(dict(test=f'N {lev}-specific slopes of both windows absorbed', term='A9xE', est=b[j], lo=b[j] - 1.96 * se[j], hi=b[j] + 1.96 * se[j], n=len(z), species=z.sp.nunique(), outcome=y, groups=z[lev].nunique()))
        print(y, lev, 'A9xE %.3f (%.3f, %.3f)  AxE %.3f (%.3f, %.3f)' % (b[j], b[j] - 1.96 * se[j], b[j] + 1.96 * se[j], b[j2], b[j2] - 1.96 * se[j2], b[j2] + 1.96 * se[j2]), flush=True)
pd.DataFrame(R).to_csv(clib.ROOT + 'results/h1_lineage.tsv', sep='\t', index=False, float_format='%.4f')
