"""POST HOC robustness of the class gradient: observer timing as covariates (10th, 50th, 90th percentile of all plant photographs of the cell in the
unit's 365 days), by period, and classes by the mean END day instead of the mean onset day."""
import numpy as np, pandas as pd, sys; sys.path.insert(0, '/mnt/data1/leechuck/paper-f/community/scripts'); import clib
g = clib.load(); R = []; g['half'] = g.py % 2; g['dur'] = g.en - g.on; g['yr'] = g.py - 2020; g['A9'] = g.anomT_q90; g = g.dropna(subset=['A9'])
m = g.groupby(['gid', 'half']).agg(E=('on', 'mean'), Eend=('en', 'mean'), cnt=('on', 'count')).reset_index(); m['half'] = 1 - m.half; m = m[m.cnt >= 2]
g = g.merge(m[['gid', 'half', 'E', 'Eend']], on=['gid', 'half']); g['fg'] = g.gid * 2 + g.half; g = g[g.groupby('fg').on.transform('count') >= 2].copy()
edges = [30, 90, 120, 150, 180, 210, 240, 336]; g['cls'] = pd.cut(g.E, edges, right=False, labels=False); e2 = [60, 150, 180, 210, 240, 270, 300, 400]; g['cls2'] = pd.cut(g.Eend, e2, right=False, labels=False)
N = g[g.reg == 'N']
def go(tag, z, xs, col='cls', ed=edges):
    for c in range(len(ed) - 1):
        w = z[z[col] == c]
        if w.sp.nunique() < 30: continue
        for y in ['en', 'dur']:
            r = clib.fe(w, y, xs, ['fg'])
            if r is None: continue
            o = clib.row(f'{tag} class {ed[c]}-{ed[c + 1]}', r, 'A9', outcome=y, lo_day=ed[c]); R.append(o); print(tag, ed[c], y, 'end window %.2f (%.2f, %.2f) sp %d' % (o['est'], o['lo'], o['hi'], o['species']), flush=True)
go('N + observer timing', N, ['anomT', 'A9', 'anomP', 'yr', 'logn', 'logeff', 'eff_q10', 'eff_med', 'eff_q90'])
for lab, s in [('2008-2021', N.py <= 2021), ('2022-2025', N.py >= 2022)]: go('N ' + lab, N[s], ['anomT', 'A9', 'anomP', 'yr', 'logn', 'logeff'])
go('N classes by mean end day', N, ['anomT', 'A9', 'anomP', 'yr', 'logn', 'logeff'], 'cls2', e2)
go('N + rain of the end window', N, ['anomT', 'A9', 'anomP', 'anomP_q90', 'yr', 'logn', 'logeff'])
pd.DataFrame(R).to_csv(clib.ROOT + 'results/h1_classes_robust.tsv', sep='\t', index=False, float_format='%.4f')
