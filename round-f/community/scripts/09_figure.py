"""Figure: (a) response of the end of flowering to warmth late in the season, by flowering-date class; (b) change of season length in a uniformly
warmer year; (c) frost days after onset. 183 mm wide, 7 pt sans serif, Okabe-Ito colours. Writes figs/fig_community.{pdf,png} and the data table."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
ROOT = '/mnt/data1/leechuck/paper-f/community/'
plt.rcParams.update({'font.size': 7, 'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans', 'Arial', 'Helvetica'], 'axes.linewidth': 0.5, 'xtick.major.width': 0.5, 'ytick.major.width': 0.5, 'pdf.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False})
BLUE, VERM, GREEN, GREY, ORANGE = '#0072B2', '#D55E00', '#009E73', '#666666', '#E69F00'
C = pd.read_csv(ROOT + 'results/h1_classes.tsv', sep='\t'); C = C[~C.test.str.contains('cell-year|placebo', na=False)]
lab = {30: 'before\nApril', 90: 'April', 120: 'May', 150: 'June', 180: 'July', 210: 'August', 240: 'later'}
def get(reg, y, win): d = C[(C.reg == reg) & (C.outcome == y) & (C.window == win)].sort_values('lo_day'); return d
fig, ax = plt.subplots(1, 3, figsize=(183 / 25.4, 62 / 25.4), gridspec_kw=dict(width_ratios=[1.15, 1.15, 0.9], wspace=0.5, left=0.075, right=0.995, bottom=0.2, top=0.9)); out = []
for k, (y, win, col, ttl, yl) in enumerate([('en', 'end window', VERM, 'End of flowering', 'Shift of the end of flowering\n(days per °C late in the season)'), ('dur', 'both windows', GREEN, 'Season length, uniform warming', 'Change of season length\n(days per °C)')]):
    a = ax[k]; a.axhline(0, color='k', lw=0.5)
    d = get('N', y, win); x = np.arange(len(d)); a.fill_between(x, d.lo, d.hi, color=col, alpha=0.2, lw=0); a.plot(x, d.est, '-o', color=col, ms=3, lw=1, label='30-65° N, %s species' % format(5442, ','))
    for reg, mk, nm in [('NAm', 's', 'North America'), ('Eur', '^', 'Europe, western Asia')]:
        e = get(reg, y, win); e = e[e.species >= 50]; xx = [list(d.lo_day).index(v) for v in e.lo_day]; a.plot(xx, e.est, mk, mfc='none', mec=GREY, ms=3.2, mew=0.6, lw=0, label=nm)
    a.set_xticks(x); a.set_xticklabels([lab[v] for v in d.lo_day], fontsize=6); a.set_xlabel('Month in which the species starts to flower'); a.set_ylabel(yl, labelpad=2); a.set_title(ttl, fontsize=7, loc='left', pad=3); a.text(-0.2, 1.06, 'abc'[k], transform=a.transAxes, fontsize=8, fontweight='bold')
    if k == 0: a.legend(frameon=False, fontsize=6, loc='upper left', handlelength=1.5, borderaxespad=0.1)
    for reg in ['N', 'NAm', 'Eur']: e = get(reg, y, win); e = e.assign(panel='abc'[k]); out.append(e[['panel', 'reg', 'outcome', 'window', 'lo_day', 'hi_day', 'est', 'lo', 'hi', 'species', 'n']])
F = pd.read_csv(ROOT + 'results/h5_frost_more.tsv', sep='\t'); a = ax[2]; a.axhline(0, color='k', lw=0.5)
for q, (tag, nm) in enumerate([('N frost-exposed', '30-65° N'), ('NAm frost-exposed', 'North\nAmerica'), ('Eur frost-exposed', 'Europe')]):
    for j, (y, col, lb) in enumerate([('F30_mean', BLUE, 'date of flowering unchanged'), ('cost', ORANGE, 'added by the earlier date'), ('F30_act', 'k', 'net')]):
        r = F[(F.test == tag) & (F.outcome == y) & (F.term == 'uniform')].iloc[0]; xx = q + (j - 1) * 0.27; a.bar(xx, r.est, 0.25, color=col, label=lb if q == 0 else None); a.plot([xx, xx], [r.lo, r.hi], color=GREY if col == 'k' else 'k', lw=0.6)
        out.append(pd.DataFrame([dict(panel='c', reg=tag, outcome=y, window='uniform degree', est=r.est, lo=r.lo, hi=r['hi'], species=r.species, n=r.n)]))
a.set_xticks(range(3)); a.set_xticklabels(['30-65° N', 'North\nAmerica', 'Europe'], fontsize=6); a.set_ylabel('Frost days in the 30 days after\nonset (per °C, uniform warming)', labelpad=2); a.set_title('Frost after onset', fontsize=7, loc='left', pad=3); a.legend(frameon=False, fontsize=6, loc='upper left', handlelength=1, borderaxespad=0.1); a.text(-0.3, 1.06, 'c', transform=a.transAxes, fontsize=8, fontweight='bold'); a.set_ylim(-2.3, 2.6)
fig.savefig(ROOT + 'figs/fig_community.pdf'); fig.savefig(ROOT + 'figs/fig_community.png', dpi=300); pd.concat(out).to_csv(ROOT + 'figs/fig_community_data.tsv', sep='\t', index=False, float_format='%.3f')
