#!/usr/bin/env python
"""Main figure (fig-sort), second version: range sorts species in warm years, form does not. Reads out/y_main.tsv, z_main.tsv, e1.tsv, f1.tsv, s1b_scan.tsv."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 7, 'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans', 'Arial', 'Helvetica'], 'axes.linewidth': 0.5, 'xtick.major.width': 0.5,
                     'ytick.major.width': 0.5, 'pdf.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False})
OI = dict(blue='#0072B2', verm='#D55E00', grey='#777777')
Y = pd.read_csv('out/y_main.tsv', sep='\t'); Z = pd.read_csv('out/z_main.tsv', sep='\t'); E = pd.read_csv('out/e1.tsv', sep='\t'); F = pd.read_csv('out/f1.tsv', sep='\t'); S = pd.read_csv('out/s1b_scan.tsv', sep='\t')
fig = plt.figure(figsize=(183 / 25.4, 128 / 25.4)); gs = fig.add_gridspec(1, 2, width_ratios=[0.62, 1.0], left=0.1, right=0.98, top=0.95, bottom=0.6, wspace=0.74); gs2 = fig.add_gridspec(1, 2, width_ratios=[1.0, 0.72], left=0.27, right=0.98, top=0.45, bottom=0.14, wspace=0.42)
def letter(a, s, x): p = a.get_position(); fig.text(p.x0 - x, p.y1 + 0.012, s, fontweight='bold', fontsize=8, va='bottom')
# a
a = fig.add_subplot(gs[0, 0]); sp = Y[Y.test.str.startswith('space')].set_index('outcome').est; M = Y[(Y.test == 'main') & (Y.term == 'aT')].set_index('outcome')
for i, (v, col) in enumerate((('mat', OI['verm']), ('fti', OI['blue']))):
    e, lo, hi = 100 * M.loc[v, ['est', 'lo', 'hi']] / sp[v]; a.errorbar([i], [e], yerr=[[e - lo], [hi - e]], fmt='o', ms=4, color=col, lw=0.9, capsize=2)
a.axhline(0, color='0.6', lw=0.5); a.set_xlim(-0.6, 1.6); a.set_xticks([0, 1]); a.set_xticklabels(['Range\ntemperature', 'Warm-climate\nform']); a.set_ylabel('Change per °C of a warm year (% of\nthe difference per °C among places)'); a.tick_params(length=2); letter(a, 'a', 0.09)
# b: gain and loss by thermal position
a = fig.add_subplot(gs[0, 1]); e = E[E.test == 'E1 all cells']; order = ['cell > 4 C warmer than range', 'cell 2 to 4 C warmer', None, 'cell 2 to 4 C colder', 'cell > 4 C colder than range']
for nm, off, kw, lab in (('A', -0.09, dict(fmt='o', ms=4, color=OI['verm']), 'Against other species of the place'), ('B', 0.09, dict(fmt='o', ms=4, color=OI['verm'], mfc='white'), 'Against itself in the same year, across places')):
    d = e[e.model == nm].set_index('term'); xs, ys, lo, hi = [], [], [], []
    for k, t in enumerate(order):
        if t is None: continue
        r = d.loc[t]; xs.append(k + off); ys.append(100 * r.est); lo.append(100 * (r.est - r.lo)); hi.append(100 * (r.hi - r.est))
    a.errorbar(xs, ys, yerr=[lo, hi], lw=0.9, capsize=1.5, ls='none', label=lab, **kw)
a.plot([2], [0], marker='_', color='0.3', ms=7); a.text(2, -0.45, 'reference', ha='center', va='top', fontsize=6, color='0.3'); a.axhline(0, color='0.6', lw=0.5); a.set_xticks(range(5))
a.set_xticklabels(['more than\n4 °C warmer', '2 to 4 °C\nwarmer', 'within\n2 °C', '2 to 4 °C\ncolder', 'more than\n4 °C colder']); a.set_xlabel('Place relative to the range of the species'); a.set_ylabel('Change of the share of a species\nper °C of a warm year (%)'); a.tick_params(length=2)
a.legend(loc='upper left', fontsize=6.3, handletextpad=0.3, borderaxespad=0.1); a.set_xlim(-0.5, 4.5); letter(a, 'b', 0.075)
# c: range against form as the position, and checks
a = fig.add_subplot(gs2[0, 0]); rows = []
def fr(spec, model):
    r = F[(F.rows_set == 'all') & (F.model == model) & (F.spec == spec)].iloc[0]; se = abs(r.est / r.z_species); return 500 * r.est, 500 * 1.96 * se
def zr(t, m='sc+cyr', term='D x aT'):
    r = Z[(Z.test == t) & (Z.model == m) & (Z.term == term)].iloc[0]; return 500 * r.est, 500 * (r.hi - r.est)
items = [('Range, all species', fr('range alone', 'A'), OI['verm'], 'o', True), ('Range, same species and year', fr('range alone', 'B'), OI['verm'], 'o', False), ('Form index, all species', fr('form alone', 'A'), OI['blue'], 'o', True), ('Form index, same species and year', fr('form alone', 'B'), OI['blue'], 'o', False),
         ('North America', zr('Z1 NAm'), OI['grey'], 'o', True), ('Europe', zr('Z1 Eur'), OI['grey'], 'o', True), ('Elsewhere', zr('Z1 rest'), OI['grey'], 'o', True), ('Flowering photographs', zr('Z4 flowering photographs'), OI['grey'], 'o', True), ('Other photographs', zr('Z4 other photographs'), OI['grey'], 'o', True),
         ('Following year (control)', zr('Z1 joint with following year', term='D x aT next'), OI['grey'], 's', False)]
for i, (lab, (est, h), col, mk, fill) in enumerate(items): a.errorbar([est], [-i], xerr=[[h], [h]], fmt=mk, ms=3.5, color=col, mfc=col if fill else 'white', lw=0.9, capsize=1.5)
a.axvline(0, color='0.6', lw=0.5); a.set_yticks([-k for k in range(len(items))]); a.set_yticklabels([x[0] for x in items], fontsize=6.3); a.set_xlabel('Change of the share of a species per °C of a warm year,\nwhere the place is 5 °C colder than its range or form index (%)'); a.tick_params(length=2); letter(a, 'c', 0.26)
# d: classes with the species as the unit
a = fig.add_subplot(gs2[0, 1]); z = S.z.dropna().values; zn = np.concatenate([(S[f'bs{q}'] / S[f'sd_bs{q}']).dropna().values for q in range(3)]); bins = np.arange(-6, 6.01, 0.4)
a.hist(zn, bins=bins, weights=np.full(len(zn), 1 / 3), histtype='stepfilled', color='0.85', lw=0, label='Years permuted'); a.hist(z, bins=bins, histtype='step', color=OI['blue'], lw=0.9, label='Observed')
for zz in S.z[S.disc]: a.plot([zz], [14], marker='v', ms=3.5, color=OI['blue'], lw=0)
a.set_xlabel('Gain in warm years of the species\nwith a trait class, against relatives\nwithout it (z)'); a.set_ylabel('Trait classes'); a.legend(loc='upper right', fontsize=6, handlelength=1.0, borderaxespad=0.0, bbox_to_anchor=(1.03, 1.0)); a.tick_params(length=2); a.set_xlim(-6, 6); letter(a, 'd', 0.07)
print('classes', len(z), 'discoveries', int(S.disc.sum()), [round(v, 2) for v in S.z[S.disc]])
fig.savefig('fig-sort.pdf'); fig.savefig('fig-sort.png', dpi=200)
