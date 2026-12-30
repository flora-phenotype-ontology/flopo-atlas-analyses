import glob, numpy as np, pandas as pd
from scipy import stats
D = pd.concat([pd.read_csv(f, sep='\t') for f in sorted(glob.glob('out-main/slopes-*.tsv')) + sorted(glob.glob('out-close/slopes-*.tsv'))]).drop_duplicates(['variant', 'column'])
W = {v: d.set_index('column') for v, d in D.groupby('variant')}
for d in W.values(): d['e1'] = d.b1 / d.sd_within; d['e2'] = d.b2 / d.sd_within; d['z1'] = d.b1 / d.se1; d['z2'] = d.b2 / d.se2
A = pd.read_csv('/mnt/data1/leechuck/paper-f/climlink/out/climate_labels_pred.tsv', sep='\t'); A['column'] = A.trait + '=' + A.value; A = A.set_index('column')
keep = [c for c in W['T'].index if c.startswith('size:') or W['T'].loc[c, 'mean'] >= 0.005]; cat = [c for c in keep if c in A.index]
def nbh(v, k):
    d = W[v].loc[keep]; p = 2 * stats.norm.sf(np.abs(d[f'z{k}'])); o = np.argsort(p); q = np.empty(len(p)); q[o] = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]; return int((q < .05).sum())
r = lambda x, y: np.corrcoef(x, y)[0, 1]
names = {'S': 'all photographs', 'S_nocov': 'without organ scores', 'S_pos0': 'first photograph of an observation', 'S_observer': 'observer effects', 'S_flower': 'flower in view', 'S_close': 'close-ups', 'S_leaf': 'leaf close-ups',
         'S_dry': 'cells below 750 mm', 'S_NAm': 'North America', 'S_Eur': 'Europe', 'S_rest': 'other regions'}
out = []
out.append(r'\begin{tabular}{lrrrrrr}\toprule Photographs across places & Photographs (million) & Species & \multicolumn{2}{c}{Outcomes responding} & \multicolumn{2}{c}{$r$ with slopes among species} \\ & & & temperature & rainfall & temperature & rainfall \\ \midrule')
for v, nm in names.items():
    d = W[v]; out.append(f"{nm} & {d.n.iloc[0] / 1e6:.1f} & {int(d.groups.iloc[0]):,} & {nbh(v, 1)} & {nbh(v, 2)} & {r(A.loc[cat, 'bT_label'], d.loc[cat, 'b1']):.2f} & {r(A.loc[cat, 'bP_label'], d.loc[cat, 'b2']):.2f} \\\\".replace('S_observer', ''))
out.append(r'\bottomrule\end{tabular}')
out.append('%%%%')
tn = {'T': ('all photographs', 'S'), 'T_nocov': ('without organ scores', 'S_nocov'), 'T_pos0': ('first photograph of an observation', 'S_pos0'), 'T_observer': ('observer effects', 'S_observer'), 'T_flower': ('flower in view', 'S_flower'),
      'T_close': ('close-ups', 'S_close'), 'T_leaf': ('leaf close-ups', 'S_leaf'), 'T_cold': ('cells below 5\\,$^\\circ$C', 'S'), 'T_NAm': ('North America', 'S_NAm'), 'T_Eur': ('Europe', 'S_Eur'), 'T_rest': ('other regions', 'S_rest'),
      'T_lead': ('weather of the following year', 'S'), 'T_shuffle': ('years permuted within cells', 'S')}
out.append(r'\begin{tabular}{lrrrrrrrr}\toprule Photographs across years & Photographs (million) & Groups & \multicolumn{2}{c}{Outcomes responding} & \multicolumn{2}{c}{$r$ with slopes across places} & \multicolumn{2}{c}{Slope on those} \\ & & & temperature & rainfall & temperature & rainfall & temperature & rainfall \\ \midrule')
for v, (nm, sv) in tn.items():
    d = W[v]; s = W[sv]; x1, y1, x2, y2 = s.loc[keep, 'e1'], d.loc[keep, 'e1'], s.loc[keep, 'e2'], d.loc[keep, 'e2']
    out.append(f"{nm} & {d.n.iloc[0] / 1e6:.1f} & {int(d.groups.iloc[0]):,} & {nbh(v, 1)} & {nbh(v, 2)} & {r(x1, y1):.2f} & {r(x2, y2):.2f} & {np.polyfit(x1, y1, 1)[0]:.2f} & {np.polyfit(x2, y2, 1)[0]:.2f} \\\\")
out.append(r'\bottomrule\end{tabular}')
out.append('%%%%')
oc = [('size:leaf_length', 'Leaf length'), ('size:leaf_width', 'Leaf width'), ('size:height', 'Plant height'), ('leaf_texture=membranous', 'Leaf membranous'), ('leaf_hair=hairy', 'Leaf hairy'), ('posture=climbing', 'Climbing'),
      ('habit=shrub', 'Shrub'), ('branching=branched', 'Branched'), ('leaf_persistence=evergreen', 'Evergreen'), ('leaf_margin=toothed', 'Leaf margin toothed'), ('leaf_margin=entire', 'Leaf margin entire'), ('flower_colour=white', 'Flower white')]
f = lambda d, c, k: f"{d.loc[c, f'e{k}']:+.3f} ({d.loc[c, f'z{k}']:+.1f})"
out.append(r'\begin{tabular}{lrrrrrrr}\toprule Outcome & \multicolumn{2}{c}{Across places} & \multicolumn{2}{c}{Across years} & \multicolumn{3}{c}{Across years, rainfall, $z$} \\ & temperature & rainfall & temperature & rainfall & N. America & Europe & other \\ \midrule')
for c, nm in oc:
    out.append(f"{nm} & {f(W['S'], c, 1)} & {f(W['S'], c, 2)} & {f(W['T'], c, 1)} & {f(W['T'], c, 2)} & {W['T_NAm'].loc[c, 'z2']:+.1f} & {W['T_Eur'].loc[c, 'z2']:+.1f} & {W['T_rest'].loc[c, 'z2']:+.1f} \\\\")
out.append(r'\bottomrule\end{tabular}')
c = 'T_cold'; out.append('%%%% cold: ' + '; '.join(f"{nm} T {f(W[c], k, 1)}" for k, nm in oc[:3]))
out.append('%%%% lead vs T r: ' + f"{r(W['T'].loc[keep, 'e1'], W['T_lead'].loc[keep, 'e1']):.2f} {r(W['T'].loc[keep, 'e2'], W['T_lead'].loc[keep, 'e2']):.2f}")
open('out-main/note_tables.tex', 'w').write('\n'.join(out)); print('\n'.join(out))
