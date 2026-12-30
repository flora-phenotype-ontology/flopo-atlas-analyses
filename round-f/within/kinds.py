"""Response to past-year rainfall by kind of outcome: leaf size and height, flower and fruit characters (set R of hypotheses.md), others."""
import glob, sys, numpy as np, pandas as pd
from scipy import stats
D = pd.concat([pd.read_csv(f, sep='\t') for d in ('out-main', 'out-close', 'out-joint', 'out-fx') for f in sorted(glob.glob(d + '/slopes-*.tsv'))]).drop_duplicates(['variant', 'column'])
W = {v: d.set_index('column') for v, d in D.groupby('variant')}
keep = [c for c in W['T'].index if c.startswith('size:') or W['T'].loc[c, 'mean'] >= 0.005]
PRE = ('corolla_shape', 'flower_colour', 'flower_position', 'fruit_colour', 'fruit_shape', 'fruit_type', 'inflorescence')
SZ = tuple('size:' + s for s in ('fruit_length', 'fruit_width', 'seed_length', 'n_stamens', 'n_petals', 'n_sepals', 'n_seeds', 'n_styles', 'n_carpels', 'n_ray_flowers'))
LS = ('size:leaf_length', 'size:leaf_width', 'size:height', 'size:leaflet_length', 'size:leaflet_width')
kind = pd.Series({c: 'leaf size and height' if c in LS else 'flower and fruit characters' if (c.split('=')[0] in PRE or c in SZ) else 'other traits' for c in keep})
def bh(p):
    p = np.asarray(p); o = np.argsort(p); q = np.empty(len(p)); q[o] = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]; return q
rows = []
for v in ('T', 'T_observer', 'T_leaf', 'T_shuffle', 'J_rain', 'T_fx', 'T_leaf_fx'):
    if v not in W: continue
    d = W[v].loc[keep]; k = 1 if v == 'J_rain' else 2; e = (d[f'b{k}'] / d.sd_within).abs(); z = d[f'b{k}'] / d[f'se{k}']; q = bh(2 * stats.norm.sf(z.abs()))
    for g in ('leaf size and height', 'other traits', 'flower and fruit characters'):
        m = (kind == g).values; rows.append((v, g, int(m.sum()), round(e[m].median(), 4), round(float(z.abs()[m].median()), 1), int((q[m] < .05).sum())))
R = pd.DataFrame(rows, columns=['variant', 'kind', 'outcomes', 'median_abs_effect', 'median_abs_z', 'responding']); print(R.to_string(index=False)); R.to_csv('out/kinds.tsv', sep='\t', index=False)
for v in ('T', 'T_leaf', 'T_fx', 'T_leaf_fx'):
    if v in W: print(v, ' '.join(f"{c.split(':')[1]} {W[v].loc[c, 'b2'] / W[v].loc[c, 'sd_within']:+.4f} (z {W[v].loc[c, 'b2'] / W[v].loc[c, 'se2']:+.1f})" for c in LS[:3]))
