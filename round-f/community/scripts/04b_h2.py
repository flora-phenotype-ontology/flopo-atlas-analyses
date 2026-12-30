"""H2: overlap of co-occurring species pairs per degree; pollinator sharing (H2b) and relatedness (H2c). Arg: region N or S."""
import numpy as np, pandas as pd, sys; sys.path.insert(0, '/mnt/data1/leechuck/paper-f/community/scripts'); import clib
REG = sys.argv[1]; rng = np.random.default_rng(3); R = []
pp = pd.read_parquet(clib.ROOT + 'data/pair_classes.parquet').set_index('pid'); C = pd.read_parquet(clib.ROOT + 'data/h2.parquet'); C = C[pp.reg.reindex(C.pid).values == REG].copy()
C['rel'] = pd.Categorical(pp.rel.reindex(C.pid).values); C['share'] = pd.Categorical(pp.share.reindex(C.pid).values); C['cont'] = pd.Categorical(pp.cont.reindex(C.pid).values); C['amd'] = np.abs(pp.mdmd.reindex(C.pid).values); C['sp'] = pp.spa.reindex(C.pid).values
def run(tag, z, y, T='Tc', xs=('yr', 'lna', 'lnb', 'effw'), shuffle=0, **kw):
    xs = [T] + list(xs); zz = z[[y, 'pid', 'by', 'cell', 'cyid', 'sp'] + xs].dropna(); r = clib.fe(zz, y, xs, ['pid'])
    if r is None: return
    o = clib.row(tag, r, T, outcome=y, T=T, pairs=zz.pid.nunique(), mean=zz[y].mean(), **kw); R.append(o); print(tag, y, T, 'est %.3f (%.3f, %.3f) pairs %d mean %.2f' % (o['est'], o['lo'], o['hi'], o['pairs'], o['mean']), flush=True)
    if shuffle:
        d = []
        for _ in range(shuffle): zz[T] = clib.perm_T(zz, T, rng); d.append(clib.fe(zz, y, xs, ['pid'])[T])
        R.append(dict(test=tag + ' placebo', term=T, est=np.mean(d), lo=np.percentile(d, 2.5), hi=np.percentile(d, 97.5), outcome=y, T=T, n=shuffle)); print('   placebo', np.round([np.mean(d), np.percentile(d, 2.5), np.percentile(d, 97.5)], 3), flush=True)
def save(): pd.DataFrame(R).to_csv(clib.ROOT + f'results/h2_overlap_{REG}.tsv', sep='\t', index=False, float_format='%.4f')
for T in ['Tc', 'Tcal']:
    for y in ['ov', 'ov10', 'ovs', 'sep', 'sep10', 'sumdur', 'sumdur10']: run(f'{REG} pairs within 45 d', C, y, T, shuffle=(40 if (y in ('ov', 'ov10', 'sep') and T == 'Tc') else 0))
run(f'{REG} pairs within 45 d, no n control', C, 'ov', xs=('yr', 'effw')); run(f'{REG} pairs within 45 d, + observer season ends', C, 'ov', xs=('yr', 'lna', 'lnb', 'eff_q10', 'eff_q90')); run(f'{REG} pairs within 45 d, + observer season ends', C, 'ov10', xs=('yr', 'lna', 'lnb', 'eff_q10', 'eff_q90')); save()
if REG == 'N':
    for c in ['NAm', 'Eur', 'Asia']:
        for y in ['ov', 'ov10', 'sep']: run(c, C[C.cont == c], y)
    for lab, s in [('2008-2019', C.py <= 2019), ('2020-2025', C.py >= 2020), ('2020-2022', (C.py >= 2020) & (C.py <= 2022)), ('2023-2025', C.py >= 2023)]:
        for y in ['ov', 'ov10', 'sep']: run('N ' + lab, C[s], y)
    for lab, s in [('means within 15 d', C.amd <= 15), ('means 15-45 d', C.amd > 15)]:
        for y in ['ov', 'ov10', 'sep']: run('N ' + lab, C[s], y)
    zb = C[C.py >= 2019]; zb = zb[zb.groupby('pid').py.transform('count') == 7]
    for y in ['ov', 'ov10', 'sep']: run('N balanced 2019-2025', zb, y)
    del zb; save()
for y in ['ov', 'ov10', 'sep', 'sep10']:
    for cls, col in [(['none', 'low', 'high'], 'share'), (['other', 'family', 'congener'], 'rel')]:
        for c in cls: run(f'{REG} {col}={c}', C[C[col] == c], y)
        zz = C[C[col].isin(cls)][[y, 'pid', 'by', 'cell', 'cyid', 'sp', 'Tc', 'yr', 'lna', 'lnb', 'effw', col]].dropna().copy(); xs = ['Tc', 'yr', 'lna', 'lnb', 'effw']
        for c in cls[1:]:
            zz['Tx' + c] = (zz.Tc * (zz[col] == c)).astype('float32'); zz['yx' + c] = (zz.yr * (zz[col] == c)).astype('float32'); xs += ['Tx' + c, 'yx' + c]
        r = clib.fe(zz, y, xs, ['pid'])
        if r is None: continue
        for c in cls[1:]: R.append(clib.row(f'{REG} {col}: {c} minus {cls[0]}', r, 'Tx' + c, outcome=y, T='Tc', pairs=zz.pid.nunique())); print(R[-1]['test'], y, 'diff %.3f (%.3f, %.3f)' % (R[-1]['est'], R[-1]['lo'], R[-1]['hi']), flush=True)
        if y in ('ov10', 'sep'):
            r = clib.fe(zz, y, [x for x in xs if x not in ('Tc', 'yr', 'effw')], ['pid', 'cyid'])
            for c in cls[1:]: R.append(clib.row(f'{REG} {col}: {c} minus {cls[0]}, cell-year effects', r, 'Tx' + c, outcome=y, T='Tc', pairs=zz.pid.nunique())); print(R[-1]['test'], y, 'diff %.3f (%.3f, %.3f)' % (R[-1]['est'], R[-1]['lo'], R[-1]['hi']), flush=True)
        del zz
    save()
# pair-level slopes of the oriented distance of medians on T: spread of the true slopes by class (variance minus sampling variance)
z = C[C.groupby('pid').py.transform('count') >= 6][['pid', 'sep', 'Tc']].copy(); z['x'] = z.Tc - z.groupby('pid').Tc.transform('mean'); z['y'] = z.sep - z.groupby('pid').sep.transform('mean')
z['xx'] = z.x * z.x; z['xy'] = z.x * z.y; a = z.groupby('pid').agg(sxx=('xx', 'sum'), sxy=('xy', 'sum'), n=('x', 'size')); a = a[a.sxx > 0.5]; a['b'] = a.sxy / a.sxx
z = z.join(a.b, on='pid', how='inner'); z['e2'] = (z.y - z.b * z.x) ** 2; a['s2'] = z.groupby('pid').e2.sum() / (a.n - 2) / a.sxx; a = a.join(pp[['rel', 'share', 'cell']])
def spread(w): w = w[w.s2 < w.s2.quantile(.9)]; return w.b.mean(), np.sqrt(max(0, w.b.var() - w.s2.mean())), w.b.var(), w.s2.mean(), len(w), w.b.abs().median()
for col, cls in [('rel', ['other', 'family', 'congener']), ('share', ['none', 'low', 'high'])]:
    for c in cls:
        s = a[a[col] == c]
        if len(s) < 200: continue
        est = spread(s); cells = s.cell.unique(); bs = []; grp = {k: v for k, v in s.groupby('cell')}
        for _ in range(200): bs.append(spread(pd.concat([grp[k] for k in rng.choice(cells, len(cells))]))[1])
        R.append(dict(test=f'{REG} true SD of pair slopes, {col}={c}', term='sd', est=est[1], lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5), n=est[4], outcome='sep', T='Tc', mean=est[0])); print(R[-1]['test'], 'SD %.2f (%.2f, %.2f) n %d mean slope %.2f raw var %.1f sampling var %.1f' % (est[1], np.percentile(bs, 2.5), np.percentile(bs, 97.5), est[4], est[0], est[2], est[3]), flush=True)
save()
