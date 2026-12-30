"""H2 overlap of co-occurring pairs per degree (+ pollinator sharing, congeners); H3 rank reversals. Reads data/pairs.parquet."""
import numpy as np, pandas as pd, sys; sys.path.insert(0, '/mnt/data1/leechuck/paper-f/community/scripts'); import clib
rng = np.random.default_rng(3); P = pd.read_parquet(clib.ROOT + 'data/pairs.parquet', columns=['pid', 'py', 'cell', 'cyid', 'by', 'reg', 'cont', 'Tc', 'Tcal', 'effw', 'eff_q10', 'eff_q90', 'ov', 'ov10', 'ovs', 'dmd', 'dmd10', 'don', 'don10', 'lna', 'lnb', 'dura', 'durb', 'dur10a', 'dur10b', 'spa', 'spb']); R = []
PART = sys.argv[1]
P['yr'] = (P.py - 2020).astype('float32'); P['py'] = P.py.astype('int16'); P['cyid'] = P.cyid.astype('int32'); P['by'] = P.by.astype('int32'); P['reg'] = P.reg.astype('category'); P['cont'] = P.cont.astype('category'); P['sp'] = P.spa                                      # 'sp' only for the species count column
# names, genus, family, GloBI visitors
tx = pd.read_csv('/home/leechuck/tmp/paper-d/flowering/data/obs-taxa.tsv', sep='\t').drop_duplicates('species_taxon_id').set_index('species_taxon_id').taxon
w = pd.read_csv('/mnt/data2/leechuck/flopoontology/local-corpora/wcvp/raw/wcvp_names.csv', sep='|', usecols=['family', 'genus', 'taxon_status'], dtype=str); w = w[w.taxon_status == 'Accepted']
gf = w.groupby('genus').family.agg(lambda v: v.mode().iat[0])
E = pd.read_csv('/mnt/data1/leechuck/paper-e/insects/flower_edges.tsv', sep='\t'); vis = E.groupby('plant').species.apply(set); vis = vis[vis.map(len) >= 5]
sps = pd.unique(np.concatenate([P.spa.unique(), P.spb.unique()])); nm = tx.reindex(sps); gen = nm.str.split().str[0]; fam = gen.map(gf)
info = pd.DataFrame(dict(name=nm, genus=gen, family=fam), index=sps); print('species', len(info), 'with family', info.family.notna().sum(), 'with >= 5 visitor species', info.name.isin(vis.index).sum())
pp = P.drop_duplicates('pid')[['pid', 'spa', 'spb', 'reg', 'cell']].copy()
pp['rel'] = np.where(info.genus.reindex(pp.spa).values == info.genus.reindex(pp.spb).values, 'congener', np.where(info.family.reindex(pp.spa).values == info.family.reindex(pp.spb).values, 'family', 'other'))
pp.loc[info.family.reindex(pp.spa).isna().values | info.family.reindex(pp.spb).isna().values, 'rel'] = np.where(pp.rel == 'congener', 'congener', 'unknown')[info.family.reindex(pp.spa).isna().values | info.family.reindex(pp.spb).isna().values]
na = info.name.reindex(pp.spa).values; nb = info.name.reindex(pp.spb).values; jac = np.full(len(pp), np.nan); memo = {}
for k, (a, b) in enumerate(zip(na, nb)):
    if a in vis.index and b in vis.index:
        key = (a, b)
        if key not in memo: A = vis[a]; B = vis[b]; memo[key] = len(A & B) / len(A | B)
        jac[k] = memo[key]
pp['jac'] = jac; pp['share'] = np.where(np.isnan(jac), 'no data', np.where(jac == 0, 'none', np.where(jac >= 0.1, 'high', 'low')))
print(pp.groupby(['reg', 'rel']).size().unstack(), pp.groupby(['reg', 'share']).size().unstack(), sep='\n')
q = pp.set_index('pid'); P['rel'] = q.rel.reindex(P.pid).values; P['share'] = q.share.reindex(P.pid).values; P['rel'] = P.rel.astype('category'); P['share'] = P.share.astype('category')
P['mdmd'] = P.groupby('pid').dmd.transform('mean')
P['sgn'] = np.sign(P.mdmd).replace(0, 1).astype('float32'); P['sep'] = P.dmd * P.sgn; P['sep10'] = P.dmd10 * P.sgn; P['seps'] = P.don * P.sgn    # distance of medians (onsets), oriented so that the mean is positive
P['sumdur'] = P.dura + P.durb; P['sumdur10'] = P.dur10a + P.dur10b
def run(tag, z, y, T='Tc', xs=('yr', 'lna', 'lnb', 'effw'), shuffle=0, grp='pid', **kw):
    xs = [T] + list(xs); r = clib.fe(z, y, xs, [grp]); o = clib.row(tag, r, T, outcome=y, T=T, pairs=z[grp].nunique(), mean=z[y].mean(), **kw); R.append(o)
    print(tag, y, T, 'est %.3f (%.3f, %.3f) pairs %d mean %.2f' % (o['est'], o['lo'], o['hi'], o['pairs'], o['mean']), flush=True)
    if shuffle:
        zz = z[[y, grp, 'by', 'cell', 'cyid', 'sp'] + xs].dropna().copy(); d = []
        for _ in range(shuffle): zz[T] = clib.perm_T(zz, T, rng); d.append(clib.fe(zz, y, xs, [grp])[T])
        R.append(dict(test=tag + ' placebo', term=T, est=np.mean(d), lo=np.percentile(d, 2.5), hi=np.percentile(d, 97.5), outcome=y, T=T, n=shuffle)); print('   placebo', np.round([np.mean(d), np.percentile(d, 2.5), np.percentile(d, 97.5)], 3), flush=True)
# ---------- H2
if PART == 'h2':
  C = P[P.mdmd.abs() <= 45]; del P
  for reg in ['N', 'S']:
      z = C[C.reg == reg]
      for T in ['Tc', 'Tcal']:
          for y in ['ov', 'ov10', 'ovs', 'sep', 'sep10', 'sumdur', 'sumdur10']: run(f'{reg} pairs within 45 d', z, y, T, shuffle=(100 if (y in ('ov', 'ov10', 'sep') and T == 'Tc') else 0))
      run(f'{reg} pairs within 45 d, no n control', z, 'ov', xs=('yr', 'effw')); run(f'{reg} pairs within 45 d, + observer season ends', z, 'ov', xs=('yr', 'lna', 'lnb', 'eff_q10', 'eff_q90'))
  z = C[C.reg == 'N']
  for c in ['NAm', 'Eur', 'Asia']:
      for y in ['ov', 'ov10', 'sep']: run(c, z[z.cont == c], y)
  for lab, s in [('2008-2019', z.py <= 2019), ('2020-2025', z.py >= 2020)]:
      for y in ['ov', 'ov10', 'sep']: run('N ' + lab, z[s], y)
  for lab, s in [('means within 15 d', z.mdmd.abs() <= 15), ('means 15-45 d', z.mdmd.abs() > 15)]:
      for y in ['ov', 'ov10', 'sep']: run('N ' + lab, z[s], y)
  # balanced: pairs observed in all of 2019-2025
  zb = z[z.py >= 2019]; zb = zb[zb.groupby('pid').py.transform('count') == 7]
  for y in ['ov', 'ov10', 'sep']: run('N balanced 2019-2025', zb, y)
  # ---------- H2b pollinator sharing, H2c relatedness: interaction with T
  for reg in ['N']:
      z = C[C.reg == reg]
      for y in ['ov', 'ov10', 'sep', 'sep10']:
          for cls, col in [(['none', 'low', 'high'], 'share'), (['other', 'family', 'congener'], 'rel')]:
              for c in cls: run(f'{reg} {col}={c}', z[z[col] == c], y)
              zz = z[z[col].isin(cls)].copy(); xs = ['Tc', 'yr', 'lna', 'lnb', 'effw']
              for c in cls[1:]:
                  zz['Tx' + c] = zz.Tc * (zz[col] == c); zz['yx' + c] = zz.yr * (zz[col] == c); xs += ['Tx' + c, 'yx' + c]
              r = clib.fe(zz, y, xs, ['pid'])
              for c in cls[1:]: R.append(clib.row(f'{reg} {col}: {c} minus {cls[0]}', r, 'Tx' + c, outcome=y, T='Tc', pairs=zz.pid.nunique())); print(R[-1]['test'], y, 'diff %.3f (%.3f, %.3f)' % (R[-1]['est'], R[-1]['lo'], R[-1]['hi']), flush=True)
              if y in ('ov10', 'sep'):                                                           # same contrast with cell-year effects: only the difference between classes within a cell and year
                  r = clib.fe(zz, y, [x for x in xs if x not in ('Tc', 'yr', 'effw')], ['pid', 'cyid'])
                  for c in cls[1:]: R.append(clib.row(f'{reg} {col}: {c} minus {cls[0]}, cell-year effects', r, 'Tx' + c, outcome=y, T='Tc', pairs=zz.pid.nunique())); print(R[-1]['test'], y, 'diff %.3f (%.3f, %.3f)' % (R[-1]['est'], R[-1]['lo'], R[-1]['hi']), flush=True)
  # pair-level slopes of the oriented distance of medians on T: spread of the true slopes by class (variance minus sampling variance)
  z = C[(C.reg == 'N')].copy(); z = z[z.groupby('pid').py.transform('count') >= 6]
  def slopes(z, T='Tc'):
      d = z[['pid', 'sep', T]].copy(); d['x'] = d[T] - d.groupby('pid')[T].transform('mean'); d['y'] = d.sep - d.groupby('pid').sep.transform('mean')
      a = d.groupby('pid').agg(sxx=('x', lambda v: (v * v).sum()), n=('x', 'size')); a['sxy'] = (d.x * d.y).groupby(d.pid).sum(); a = a[a.sxx > 0.5]; a['b'] = a.sxy / a.sxx
      d = d.join(a.b, on='pid', how='inner'); d['e2'] = (d.y - d.b * d.x) ** 2; a['s2'] = d.groupby('pid').e2.sum() / (a.n - 2) / a.sxx; return a
  a = slopes(z).join(pp.set_index('pid')[['rel', 'share', 'cell']])
  def spread(a):
      w = a[a.s2 < a.s2.quantile(.9)]; return w.b.mean(), np.sqrt(max(0, w.b.var() - w.s2.mean())), w.b.var(), w.s2.mean(), len(w)
  for col, cls in [('rel', ['other', 'family', 'congener']), ('share', ['none', 'low', 'high'])]:
      for c in cls:
          s = a[a[col] == c]; est = spread(s); cells = s.cell.unique(); bs = []
          for _ in range(200):
              pick = rng.choice(cells, len(cells)); cnt = pd.Series(pick).value_counts(); ss = s.loc[s.index.repeat(s.cell.map(cnt).fillna(0).astype(int))]; bs.append(spread(ss)[1])
          R.append(dict(test=f'N true SD of pair slopes, {col}={c}', term='sd', est=est[1], lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5), n=est[4], outcome='sep', T='Tc', mean=est[0])); print(R[-1], 'raw var %.2f sampling var %.2f' % (est[2], est[3]), flush=True)
  pd.DataFrame(R).to_csv(clib.ROOT + 'results/h2_overlap.tsv', sep='\t', index=False, float_format='%.4f')
# ---------- H3 rank reversals: reference order from the other half of the years (odd / even)
if PART == 'h3':
  R = []; P['half'] = P.py % 2
  ref = P.groupby(['pid', 'half']).don.agg(['mean', 'count']).reset_index(); ref['half'] = 1 - ref.half; ref = ref[ref['count'] >= 2].rename(columns={'mean': 'refd'})[['pid', 'half', 'refd']]
  ref10 = P.groupby(['pid', 'half']).don10.mean().reset_index(); ref10['half'] = 1 - ref10.half; ref10 = ref10.rename(columns={'don10': 'refd10'})
  H = P.merge(ref, on=['pid', 'half']).merge(ref10, on=['pid', 'half'], how='left'); H['ph'] = H.pid * 2 + H.half; H = H[H.groupby('ph').py.transform('count') >= 2]
  H['rev'] = ((np.sign(H.don) != np.sign(H.refd)) & (H.don != 0)) * 100.0; H['rev10'] = np.where(H.don10.notna() & H.refd10.notna(), ((np.sign(H.don10) != np.sign(H.refd10))) * 100.0, np.nan)
  H['Tabs'] = (H.Tc - H.groupby('cell').Tc.transform('mean')).abs(); H['gapo'] = H.don * np.sign(H.refd)                       # oriented onset distance: later species minus earlier species
  for reg in ['N', 'S']:
      for lab, lo, hi in [('5-30 d apart', 5, 30), ('5-15 d', 5, 15), ('15-30 d', 15, 30), ('30-60 d', 30, 60)]:
          z = H[(H.reg == reg) & (H.refd.abs() >= lo) & (H.refd.abs() < hi)]
          if len(z) < 1000: continue
          for T in ['Tc', 'Tcal']:
              run(f'{reg} reversals per 100 pairs, {lab}', z, 'rev', T, grp='ph', shuffle=(100 if (lab == '5-30 d apart' and T == 'Tc') else 0)); 
          run(f'{reg} reversals per 100 pairs (equal numbers), {lab}', z[(z.refd10.abs() >= lo) & (z.refd10.abs() < hi)], 'rev10', grp='ph'); run(f'{reg} reversals per 100 pairs on |T deviation|, {lab}', z, 'rev', 'Tabs', grp='ph'); run(f'{reg} oriented onset distance, {lab}', z, 'gapo', grp='ph')
  z = H[(H.reg == 'N') & (H.refd.abs() >= 5) & (H.refd.abs() < 30)]
  for c in ['NAm', 'Eur']: run(f'{c} reversals per 100 pairs, 5-30 d apart', z[z.cont == c], 'rev', grp='ph'); run(f'{c} oriented onset distance, 5-30 d apart', z[z.cont == c], 'gapo', grp='ph')
  pd.DataFrame(R).to_csv(clib.ROOT + 'results/h3_reversals.tsv', sep='\t', index=False, float_format='%.4f')
