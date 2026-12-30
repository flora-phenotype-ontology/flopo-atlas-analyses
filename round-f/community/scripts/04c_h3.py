"""H3: rank reversals per degree. Reference order of a pair from the other half of the years (odd / even)."""
import numpy as np, pandas as pd, sys; sys.path.insert(0, '/mnt/data1/leechuck/paper-f/community/scripts'); import clib
rng = np.random.default_rng(4); R = []; pp = pd.read_parquet(clib.ROOT + 'data/pair_classes.parquet').set_index('pid'); H = pd.read_parquet(clib.ROOT + 'data/h3.parquet')
H['reg'] = pd.Categorical(pp.reg.reindex(H.pid).values); H['cont'] = pd.Categorical(pp.cont.reindex(H.pid).values); H['sp'] = pp.spa.reindex(H.pid).values; H['Tabs'] = (H.Tc - H.groupby('cell').Tc.transform('mean')).abs(); H['ard'] = H.refd.abs(); H['ard10'] = H.refd10.abs()
def run(tag, z, y, T='Tc', shuffle=0):
    xs = [T, 'yr', 'lna', 'lnb', 'effw']; zz = z[[y, 'ph', 'by', 'cell', 'cyid', 'sp'] + xs].dropna()
    if len(zz) < 2000: return
    r = clib.fe(zz, y, xs, ['ph']); o = clib.row(tag, r, T, outcome=y, T=T, pairs=zz.ph.nunique(), mean=zz[y].mean()); R.append(o); print(tag, y, T, 'est %.3f (%.3f, %.3f) pair-halves %d mean %.2f' % (o['est'], o['lo'], o['hi'], o['pairs'], o['mean']), flush=True)
    if shuffle:
        d = []
        for _ in range(shuffle): zz[T] = clib.perm_T(zz, T, rng); d.append(clib.fe(zz, y, xs, ['ph'])[T])
        R.append(dict(test=tag + ' placebo', term=T, est=np.mean(d), lo=np.percentile(d, 2.5), hi=np.percentile(d, 97.5), outcome=y, T=T, n=shuffle)); print('   placebo', np.round([np.mean(d), np.percentile(d, 2.5), np.percentile(d, 97.5)], 3), flush=True)
for reg in ['N', 'S']:
    for lab, lo, hi in [('5-30 d apart', 5, 30), ('5-15 d', 5, 15), ('15-30 d', 15, 30), ('30-60 d', 30, 60)]:
        z = H[(H.reg == reg) & (H.ard >= lo) & (H.ard < hi)]
        for T in ['Tc', 'Tcal']: run(f'{reg} reversals per 100 pairs, {lab}', z, 'rev', T, shuffle=(40 if (lab == '5-30 d apart' and T == 'Tc') else 0))
        run(f'{reg} reversals per 100 pairs (equal numbers), {lab}', H[(H.reg == reg) & (H.ard10 >= lo) & (H.ard10 < hi)], 'rev10'); run(f'{reg} reversals per 100 pairs on |T deviation|, {lab}', z, 'rev', 'Tabs'); run(f'{reg} oriented onset distance, {lab}', z, 'gapo')
        pd.DataFrame(R).to_csv(clib.ROOT + 'results/h3_reversals.tsv', sep='\t', index=False, float_format='%.4f')
z = H[(H.reg == 'N') & (H.ard >= 5) & (H.ard < 30)]
for c in ['NAm', 'Eur']: run(f'{c} reversals per 100 pairs, 5-30 d apart', z[z.cont == c], 'rev'); run(f'{c} oriented onset distance, 5-30 d apart', z[z.cont == c], 'gapo')
for lab, s in [('2008-2019', z.py <= 2019), ('2020-2025', z.py >= 2020)]: run(f'N {lab} reversals per 100 pairs, 5-30 d apart', z[s], 'rev')
pd.DataFrame(R).to_csv(clib.ROOT + 'results/h3_reversals.tsv', sep='\t', index=False, float_format='%.4f')
