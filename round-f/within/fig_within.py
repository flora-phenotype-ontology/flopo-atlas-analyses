#!/usr/bin/env python
"""Main figure (fig-within): form within species across places and years. 183 mm wide, 7 pt, Okabe-Ito.
Reads out-main/slopes-*.tsv, climlink/out/climate_labels_pred.tsv, out/validity_try.tsv."""
import glob, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 7, 'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans', 'Arial', 'Helvetica'], 'axes.linewidth': 0.5, 'xtick.major.width': 0.5,
                     'ytick.major.width': 0.5, 'pdf.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False})
OI = dict(blue='#0072B2', orange='#E69F00', green='#009E73', verm='#D55E00', sky='#56B4E9', purple='#CC79A7', grey='#777777')
D = pd.concat([pd.read_csv(f, sep='\t') for f in sorted(glob.glob('out-main/slopes-*.tsv'))])
W = {v: d.set_index('column') for v, d in D.groupby('variant')}
for d in W.values(): d['e1'] = d.b1 / d.sd_within; d['e2'] = d.b2 / d.sd_within; d['s1'] = d.se1 / d.sd_within; d['s2'] = d.se2 / d.sd_within
A = pd.read_csv('/mnt/data1/leechuck/paper-f/climlink/out/climate_labels_pred.tsv', sep='\t'); A['column'] = A.trait + '=' + A.value; A = A.set_index('column')
keep = [c for c in W['T'].index if c.startswith('size:') or W['T'].loc[c, 'mean'] >= 0.005]
cat = [c for c in keep if c in A.index]
fig, ax = plt.subplots(2, 3, figsize=(183 / 25.4, 128 / 25.4)); fig.subplots_adjust(left=0.085, right=0.985, top=0.94, bottom=0.115, wspace=0.46, hspace=0.62)
def letter(a, s): a.text(-0.24, 1.06, s, transform=a.transAxes, fontweight='bold', fontsize=8, va='bottom')
def scatter(a, x, y, col, xl, yl):
    a.axhline(0, color='0.8', lw=0.4, zorder=0); a.axvline(0, color='0.8', lw=0.4, zorder=0)
    a.scatter(x, y, s=7, color=col, alpha=0.75, lw=0, zorder=2); b = np.polyfit(x, y, 1); xs = np.array([x.min(), x.max()]); a.plot(xs, np.polyval(b, xs), color='0.2', lw=0.8, zorder=3)
    a.text(0.04, 0.96, f'r = {np.corrcoef(x, y)[0, 1]:.2f}', transform=a.transAxes, va='top', fontsize=7); a.set_xlabel(xl); a.set_ylabel(yl); a.tick_params(length=2)
    a.ticklabel_format(style='sci', scilimits=(-2, 2), axis='both'); a.xaxis.get_offset_text().set_fontsize(6); a.yaxis.get_offset_text().set_fontsize(6)
S, T = W['S'], W['T']
scatter(ax[0, 0], A.loc[cat, 'bT_label'].values, S.loc[cat, 'b1'].values, OI['verm'], 'Among species: change of share\nper °C of the range', 'Within species: change of score\nper °C across places')
scatter(ax[0, 1], A.loc[cat, 'bP_label'].values, S.loc[cat, 'b2'].values, OI['blue'], 'Among species: change of share\nper log unit of rainfall', 'Within species: change of score\nper log unit across places')
ax[0, 0].set_title('Temperature', fontsize=7.5, pad=3); ax[0, 1].set_title('Rainfall', fontsize=7.5, pad=3)
scatter(ax[1, 0], S.loc[keep, 'e2'].values, T.loc[keep, 'e2'].values, OI['blue'], 'Across places (s.d. per log unit)', 'Across years (s.d. per log unit)')
ax[1, 0].set_title('Rainfall: places and years', fontsize=7.5, pad=3)
x = S.loc[keep, 'e2'].values; lim = np.abs(x).max(); ax[1, 0].plot([-lim, lim], [-lim, lim], color='0.6', lw=0.5, ls=':', zorder=1)
# c: share of outcomes that respond across years, against controls
a = ax[0, 2]; from scipy import stats
def nbh(v, k):
    d = W[v].loc[keep]; p = 2 * stats.norm.sf(np.abs(d[f'b{k}'] / d[f'se{k}'])); o = np.argsort(p); q = np.empty(len(p)); q[o] = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]; return (q < .05).sum()
lab = ['All', 'One observer', 'First photograph', 'Years shuffled']; var = ['T', 'T_observer', 'T_pos0', 'T_shuffle']; yy = np.arange(len(var))[::-1]
for k, (col, nm, off) in enumerate(((OI['blue'], 'Rainfall', 0.19), (OI['verm'], 'Temperature', -0.19))):
    v = [nbh(x, 2 - k) for x in var]; a.barh(yy + off, v, height=0.34, color=col, label=nm)
    for y, n in zip(yy + off, v): a.text(n + 2, y, str(n), va='center', fontsize=6.3)
a.set_yticks(yy); a.set_yticklabels(lab); a.set_xlim(0, len(keep) + 12); a.set_xlabel(f'Traits and sizes that respond (of {len(keep)})'); a.legend(fontsize=6.3, loc='lower right', handlelength=1); a.tick_params(length=2)
a.set_title('Response to the past 12 months', fontsize=7.5, pad=3)
# e: response to rainfall by kind of outcome (kinds.py): leaf size and height, other traits, flower and fruit characters
a = ax[1, 1]; K = pd.read_csv('out/kinds.tsv', sep='\t'); kinds = [('leaf size and height', 'Leaf size,\nheight'), ('other traits', 'Other\ntraits'), ('flower and fruit characters', 'Flower, fruit\ncharacters')]
vs = [('T', 'All photographs', OI['blue']), ('T_leaf', 'Leaf close-ups', OI['sky']), ('T_shuffle', 'Years shuffled', OI['grey'])]
vs = [v for v in vs if (K.variant == v[0]).any()]; h = 0.8 / len(vs)
for j, (v, vn, col) in enumerate(vs):
    val = [K[(K.variant == v) & (K.kind == k)].median_abs_effect.iloc[0] for k, _ in kinds]
    a.barh(-np.arange(3) + 0.4 - h / 2 - j * h, val, height=h * 0.9, color=col, label=vn)
a.set_yticks([0, -1, -2]); a.set_yticklabels([k[1] for k in kinds]); a.set_xlabel('Median absolute change (within-species\ns.d. per log unit of rainfall)'); a.tick_params(length=2)
a.set_xlim(0, 0.105); a.set_xticks([0, 0.02, 0.04, 0.06]); a.legend(fontsize=5.4, loc='center right', handlelength=1, borderaxespad=0, handletextpad=0.3); a.set_title('Response by kind of trait', fontsize=7.5, pad=3)
# f: validity against TRY (validity_try2.py: log10 units, flora-derived datasets and duplicates removed)
a = ax[1, 2]; V = pd.read_csv('out/validity_try2.tsv', sep='\t'); V = V[~V.measure.str.contains('TraitID')]; nm = {'height': 'Plant height', 'leaf_length': 'Leaf length', 'leaf_width': 'Leaf width'}
for i, r in enumerate(V.itertuples()):
    a.errorbar(r.slope_within, -i, xerr=1.96 * r.se, fmt='o', color=OI['green'], ms=3.5, lw=0.8); a.plot([-1.96 * r.sd_permuted, 1.96 * r.sd_permuted], [-i - 0.25, -i - 0.25], color=OI['grey'], lw=2.2, solid_capstyle='butt')
    a.text(r.slope_within, -i + 0.16, f'{r.species:,} species', fontsize=5.8, ha='center', color='0.3')
a.axvline(0, color='0.6', lw=0.5); a.set_yticks([0, -1, -2]); a.set_yticklabels([nm[m] for m in V.measure]); a.set_ylim(-2.6, 1.15); a.tick_params(length=2)
a.set_xlabel('Score per tenfold difference of\nmeasured size, within species'); a.set_title('Field measurements', fontsize=7.5, pad=3)
a.plot([], [], color=OI['grey'], lw=2.2, label='measurements permuted'); a.legend(fontsize=5.8, loc='upper right', borderaxespad=0)
for a, s in zip([ax[0, 0], ax[0, 1], ax[0, 2], ax[1, 0], ax[1, 1], ax[1, 2]], 'abcdef'): letter(a, s)
fig.savefig('fig-within.pdf'); fig.savefig('fig-within.png', dpi=200)
print('outcomes', len(keep), 'trait values with among-species slope', len(cat), {v: (nbh(v, 2), nbh(v, 1)) for v in var})
