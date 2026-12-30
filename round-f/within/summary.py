import pandas as pd, numpy as np, glob
from scipy import stats
D = pd.concat([pd.read_csv(f, sep='\t') for f in sorted(glob.glob('out-main/slopes-*.tsv'))])
A = pd.read_csv('/mnt/data1/leechuck/paper-f/climlink/out/climate_labels_pred.tsv', sep='\t'); A['column'] = A.trait + '=' + A.value
out = []
def P(*x):
    s = ' '.join(str(v) for v in x); print(s); out.append(s)
def bh(p):
    p = np.asarray(p); o = np.argsort(p); q = np.empty(len(p)); q[o] = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]; return q
W = {v: d.set_index('column') for v, d in D.groupby('variant')}
for d in W.values():
    d['z1'] = d.b1 / d.se1; d['z2'] = d.b2 / d.se2; d['e1'] = d.b1 / d.sd_within; d['e2'] = d.b2 / d.sd_within
keep = [c for c in W['T'].index if (c.startswith('size:') or W['T'].loc[c, 'mean'] >= 0.005)]
P('outcomes', len(keep), '| photographs T', int(W['T'].n.iloc[0]), 'species-cells', int(W['T'].groups.iloc[0]), 'cells', int(W['T'].cells.iloc[0]), '| S', int(W['S'].n.iloc[0]), 'species', int(W['S'].groups.iloc[0]))
P('\n== counts over outcomes: |z|>3 and BH 5% discoveries; median |effect| in within-group sd per unit (1 C or 1 log unit of rain)')
for v in W:
    d = W[v].loc[[c for c in keep if c in W[v].index]]
    for k, nm in ((1, 'temperature'), (2, 'rain')):
        z = d[f'z{k}']; q = bh(2 * stats.norm.sf(z.abs()))
        P(f'{v:11s} {nm:11s} n={int(d.n.iloc[0]):>9d} |z|>3: {(z.abs() > 3).sum():3d}  BH: {(q < .05).sum():3d} of {len(d)}  median|e|={d[f"e{k}"].abs().median():.4f}  median se/sd={(d[f"se{k}"] / d.sd_within).median():.4f}')
def cor(x, y, grp, nb=2000, seed=0):
    r = np.corrcoef(x, y)[0, 1]; g = pd.factorize(grp)[0]; rng = np.random.default_rng(seed); bs = []
    for _ in range(nb):
        pick = rng.integers(0, g.max() + 1, g.max() + 1); idx = np.concatenate([np.flatnonzero(g == k) for k in pick])
        bs.append(np.corrcoef(x[idx], y[idx])[0, 1])
    return r, np.nanpercentile(bs, 2.5), np.nanpercentile(bs, 97.5)
P('\n== W1 clines against rules among species (trait values present in both; interval by resampling traits)')
cat = [c for c in keep if '=' in c and c in A.column.values]; a = A.set_index('column').loc[cat]; tr = np.array([c.split('=')[0] for c in cat])
for v in ('S', 'S_nocov', 'S_pos0', 'S_observer', 'S_flower', 'S_NAm', 'S_Eur', 'S_rest'):
    d = W[v].loc[cat]
    for sc, ac, nm in (('e1', 'bT_label', 'temperature, flora labels'), ('e1', 'bT_pred', 'temperature, image species values'), ('e2', 'bP_label', 'rain, flora labels'), ('e2', 'bP_pred', 'rain, image species values')):
        r, lo, hi = cor(d[sc].values, a[ac].values, tr); P(f'{v:11s} {nm:34s} r={r:+.2f} ({lo:+.2f} to {hi:+.2f}) same sign {np.mean(np.sign(d[sc].values) == np.sign(a[ac].values)):.2f} n={len(cat)}')
P('\n== W2 years against clines (all outcomes; interval by resampling traits)')
tr2 = np.array([c.split('=')[0] for c in keep])
for tv, sv in (('T', 'S'), ('T_nocov', 'S_nocov'), ('T_pos0', 'S_pos0'), ('T_observer', 'S_observer'), ('T_lead', 'S'), ('T_shuffle', 'S'), ('T_NAm', 'S_NAm'), ('T_Eur', 'S_Eur'), ('T_rest', 'S_rest')):
    for k, nm in ((1, 'temperature'), (2, 'rain')):
        x, y = W[sv].loc[keep, f'e{k}'].values, W[tv].loc[keep, f'e{k}'].values; r, lo, hi = cor(x, y, tr2); sl = np.polyfit(x, y, 1)[0]
        P(f'{tv:11s} on {sv:11s} {nm:11s} r={r:+.2f} ({lo:+.2f} to {hi:+.2f}) slope={sl:+.3f}')
P('\n== strongest T outcomes (main), with controls: z in T, T_nocov, T_pos0, T_observer, T_lead, T_shuffle, NAm, Eur, rest; S')
for k, nm in ((1, 'temperature'), (2, 'rain')):
    d = W['T'].loc[keep]; top = d[f'z{k}'].abs().sort_values(ascending=False).index[:15]
    P(nm)
    for c in top:
        P(f'  {c:34s} b={d.loc[c, f"b{k}"]:+.5f} e={d.loc[c, f"e{k}"]:+.4f} z=' + ' '.join(f'{W[v].loc[c, f"z{k}"]:+5.1f}' for v in ('T', 'T_nocov', 'T_pos0', 'T_observer', 'T_lead', 'T_shuffle', 'T_NAm', 'T_Eur', 'T_rest', 'S')))
P('\n== W3 named contrasts: b (z) per variant')
named = ['leaf_margin=toothed', 'leaf_margin=entire', 'leaf_margin=lobed', 'size:leaf_length', 'size:leaf_width', 'size:height', 'leaf_hair=hairy', 'stem_hair=hairy', 'flower_colour=white', 'flower_colour=pink', 'flower_colour=purple', 'flower_colour=blue', 'flower_colour=red', 'flower_colour=yellow', 'size:flower_diameter', 'size:petal_length', 'spines=present', 'leaf_texture=succulent', 'habit=tree', 'habit=herb']
named = [c for c in named if c in W['T'].index]; P('available', [c for c in W['T'].index if c.split('=')[0] in ('leaf_margin', 'leaf_hair', 'stem_hair', 'flower_colour', 'spines', 'habit', 'leaf_texture')])
for v in ('S', 'S_nocov', 'S_pos0', 'S_observer', 'S_dry', 'S_flower', 'S_NAm', 'S_Eur', 'S_rest', 'T', 'T_nocov', 'T_pos0', 'T_observer', 'T_cold', 'T_flower', 'T_lead', 'T_shuffle', 'T_NAm', 'T_Eur', 'T_rest'):
    P(v)
    for c in named:
        d = W[v].loc[c]; P(f'  {c:26s} temp {d.b1:+.5f} ({d.z1:+5.1f})  rain {d.b2:+.5f} ({d.z2:+5.1f})  mean {d["mean"]:.3f} sd {d.sd_within:.3f}')
open('out/summary.txt', 'w').write('\n'.join(out) + '\n')
