#!/usr/bin/env python
"""Main figure: introduced plants rebuild the relation of form and temperature. Reads out/fig_countries.tsv, g5_flora.tsv, ../out/g5_photo.tsv, h_g6.log, i_g7.log, j.log."""
import re, ast, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 7, 'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans'], 'axes.linewidth': 0.5, 'xtick.major.width': 0.5, 'ytick.major.width': 0.5, 'pdf.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False})
NAT, INT, PH = '#777777', '#0072B2', '#D55E00'
fig = plt.figure(figsize=(183 / 25.4, 140 / 25.4)); gs = fig.add_gridspec(2, 2, left=0.085, right=0.985, top=0.95, bottom=0.095, hspace=0.42, wspace=0.42, width_ratios=[1.1, 1])
def letter(a, s, x=0.065): p = a.get_position(); fig.text(p.x0 - x, p.y1 + 0.012, s, fontweight='bold', fontsize=8, va='bottom')
d = pd.read_csv('out/fig_countries.tsv', sep='\t'); a = fig.add_subplot(gs[0, 0]); xx = np.array([d['T'].min(), d['T'].max()])
for v, c, m, l in (('nat', NAT, 's', 'Native species'), ('int', INT, 'o', 'Species introduced from other continents')):
    a.scatter(d['T'], d[v], s=8, c=c, marker=m, alpha=.55, lw=0, label=l); a.plot(xx, np.polyval(np.polyfit(d['T'], d[v], 1), xx), color=c, lw=1.4)
a.set_xlabel('Mean annual temperature of the country (°C)'); a.set_ylabel('Mean form index of the species (°C)'); a.legend(loc='upper left', fontsize=6.3, handletextpad=0.1, borderaxespad=0); a.set_ylim(top=d[['nat', 'int']].max().max() + 1.6); letter(a, 'a')
a = fig.add_subplot(gs[0, 1]); F = pd.read_csv('out/g5_flora.tsv', sep='\t'); P = pd.read_csv('../out/g5_photo.tsv', sep='\t')
for D, c, m, l in ((F, INT, 'o', 'Stated in floras'), (P, PH, '^', 'Read from photographs')):
    q = D[D.set == 'other continents only'].dropna(); a.scatter(q.nat, q.intro, s=9, c=c, marker=m, alpha=.7, lw=0, label=l); print(l, len(q), np.corrcoef(q.nat, q.intro)[0, 1])
a.plot([-1.7, 1.7], [-1.7, 1.7], color='0.6', lw=.6, ls=(0, (4, 3))); a.axhline(0, color='0.8', lw=.5, zorder=0); a.axvline(0, color='0.8', lw=.5, zorder=0)
q = F[F.set == 'other continents only'].set_index(['trait', 'value'])
for t, v, lab, dx, ha in (('leaf_attachment', 'sessile', 'sessile leaf', .07, 'left'), ('leaf_attachment', 'petiolate', 'stalked leaf', -.07, 'right'), ('habit', 'herb', 'herb', -.07, 'right'), ('habit', 'tree', 'tree', .07, 'left')): r = q.loc[(t, v)]; a.text(r.nat + dx, r.intro, lab, fontsize=6, ha=ha, va='center')
a.set_xlabel('Native species: change of the share of\na trait state (points per °C)'); a.set_ylabel('Introduced species: change of\nthe share (points per °C)'); a.legend(loc='upper left', fontsize=6.3, handletextpad=0.1, borderaxespad=0); a.set_xlim(-1.75, 1.75); a.set_ylim(-1.75, 2.1); letter(a, 'b', 0.075)
a = fig.add_subplot(gs[1, 0]); L = [l for l in open('out/h_g6.log') if l.startswith('other continents form')][0]; num = lambda k: float(re.search(rf"'{k}': \(+(-?[\d.]+)", L).group(1)); n0 = num('native'); lo, hi = [float(x) for x in re.search(r'ratio [\d.]+ \[([\d.]+), ([\d.]+)\]', open('out/i_g7.log').read()).groups()]
rows = [('Native species', 1, None, NAT, 's'), ('Introduced species, observed', num('introduced') / n0, (lo, hi), INT, 'o'), ('Drawn from species of the same\nhome climate', num('native_climate') / n0, None, 'w', 'o'), ('Drawn from species of the same\nfamily', num('within_families') / n0, None, 'w', 'o'), ('Drawn at random', num('random') / n0, None, 'w', 'o')]
for i, (l, e, ci, c, m) in enumerate(rows):
    if ci: a.plot(ci, [-i, -i], color=c, lw=1)
    a.plot([e], [-i], marker=m, ms=5, color=INT if c == 'w' else c, mfc=c, lw=0)
    print(l.replace('\n', ' '), round(e, 3), ci)
a.axvline(0, color='0.6', lw=.5); a.axvline(1, color='0.6', lw=.5, ls=(0, (4, 3))); a.set_yticks([-i for i in range(5)]); a.set_yticklabels([r[0] for r in rows], fontsize=6.3); a.set_xlabel('Slope of form on temperature\n(native species = 1)'); a.set_ylim(-4.5, .5); a.tick_params(length=2)
p = a.get_position(); a.set_position([p.x0 + .15, p.y0, p.width - .15, p.height]); letter(a, 'c', .215)
a = fig.add_subplot(gs[1, 1]); J = [l for l in open('out/j.log') if l.startswith('fti [')][0].replace('np.float64', ''); R = ast.literal_eval(J[4:])
for i, (p, nl, nr, e, ci) in enumerate(R): a.plot([i, i], ci, color=INT, lw=1); a.plot([i], [e], 'o', ms=5, color=INT)
a.axhline(0, color='0.6', lw=.5); a.set_xticks(range(5)); a.set_xticklabels([r[0].replace('-', '–\n') for r in R]); a.set_xlabel('Year of the first record in the country'); a.set_ylabel('Slope of form on temperature\n(°C per °C)'); a.set_ylim(-.005, .27); letter(a, 'd', 0.075)
fig.savefig('fig-intro.pdf'); fig.savefig('fig-intro.png', dpi=170)
