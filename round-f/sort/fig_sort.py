#!/usr/bin/env python
"""Main figure (fig-sort): which species are photographed in warm years. 183 mm wide, 7 pt, Okabe-Ito. Reads out/y_main.tsv, out/z_main.tsv, out/y_classes.tsv."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 7, 'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans', 'Arial', 'Helvetica'], 'axes.linewidth': 0.5, 'xtick.major.width': 0.5,
                     'ytick.major.width': 0.5, 'pdf.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False})
OI = dict(blue='#0072B2', orange='#E69F00', green='#009E73', verm='#D55E00', sky='#56B4E9', purple='#CC79A7', grey='#777777')
Y = pd.read_csv('out/y_main.tsv', sep='\t'); Z = pd.read_csv('out/z_main.tsv', sep='\t'); K = pd.read_csv('out/y_classes.tsv', sep='\t')
fig, ax = plt.subplots(1, 3, figsize=(183 / 25.4, 66 / 25.4), gridspec_kw=dict(width_ratios=[0.6, 1.0, 0.85])); fig.subplots_adjust(left=0.085, right=0.975, top=0.9, bottom=0.27, wspace=0.95)
def letter(a, s, x=-0.3): a.text(x, 1.06, s, transform=a.transAxes, fontweight='bold', fontsize=8, va='bottom')
# a: response of the mean index of the photographed plants, as a share of its difference across cells
a = ax[0]; sp = Y[Y.test.str.startswith('space')].set_index('outcome').est; M = Y[(Y.test == 'main') & (Y.term == 'aT')].set_index('outcome'); out = []
for i, (v, lab, col) in enumerate((('mat', 'Range\ntemperature', OI['verm']), ('fti', 'Form', OI['blue']))):
    e, lo, hi = 100 * M.loc[v, ['est', 'lo', 'hi']] / sp[v]; a.errorbar([i], [e], yerr=[[e - lo], [hi - e]], fmt='o', ms=4, color=col, lw=0.9, capsize=2); out.append((v, e, lo, hi))
a.axhline(0, color='0.6', lw=0.5); a.set_xlim(-0.6, 1.6); a.set_xticks([0, 1]); a.set_xticklabels(['Range\ntemperature', 'Form']); a.set_ylabel('Change per °C of a warm year (% of\nthe difference per °C among places)'); a.tick_params(length=2)
print(out)
# b: a species gains where the cell is cold for it
a = ax[1]; A = Z[(Z.term == 'D x aT')]; rowsb = [('All species', 'Z1', 'sc+cyr'), ('Same species and year,\nacross its cells', 'Z1', 'sc+cyr+sy'), ('North America', 'Z1 NAm', 'sc+cyr'), ('Europe', 'Z1 Eur', 'sc+cyr'), ('Elsewhere', 'Z1 rest', 'sc+cyr'),
                                             ('Flowering photographs', 'Z4 flowering photographs', 'sc+cyr'), ('Other photographs', 'Z4 other photographs', 'sc+cyr')]
for i, (lab, t, m) in enumerate(rowsb):
    r = A[(A.test == t) & (A.model == m)].iloc[0]; a.errorbar([500 * r.est], [-i], xerr=[[500 * (r.est - r.lo)], [500 * (r.hi - r.est)]], fmt='o', ms=3.5, color=OI['verm'] if i < 2 else OI['grey'], lw=0.9, capsize=1.5)
r = Z[(Z.test == 'Z1 joint with following year') & (Z.term == 'D x aT next') & (Z.model == 'sc+cyr')].iloc[0]; i = len(rowsb)
a.errorbar([500 * r.est], [-i], xerr=[[500 * (r.est - r.lo)], [500 * (r.hi - r.est)]], fmt='s', ms=3.2, mfc='white', color=OI['grey'], lw=0.9, capsize=1.5)
a.axvline(0, color='0.6', lw=0.5); a.set_yticks([-k for k in range(i + 1)]); a.set_yticklabels([x[0] for x in rowsb] + ['Following year (control)'], fontsize=6.3); a.set_xlabel('Change of the share of a species per °C\nof a warm year, where the place is\n5 °C colder than its range (%)'); a.tick_params(length=2)

# c: classes
a = ax[2]; x, y = 100 * K.A_T.values, 100 * K.bT.values; a.axhline(0, color='0.8', lw=0.4); a.axvline(0, color='0.8', lw=0.4); a.scatter(x, y, s=3, color=OI['blue'], alpha=0.35, lw=0)
b = np.polyfit(x, y, 1); xs = np.array([x.min(), x.max()]); a.plot(xs, np.polyval(b, xs), color='0.2', lw=0.8); a.text(0.04, 0.96, f'r = {np.corrcoef(x, y)[0, 1]:.2f}', transform=a.transAxes, va='top')
a.set_xlabel('Among species: share with the\nclass per s.d. of range\ntemperature (points)'); a.set_ylabel('Photographed plants with the class\nper °C of a warm year (points)'); a.tick_params(length=2)
letter(ax[0], 'a', -0.6); letter(ax[1], 'b', -0.85); letter(ax[2], 'c', -0.45)
fig.savefig('fig-sort.pdf'); fig.savefig('fig-sort.png', dpi=200)
