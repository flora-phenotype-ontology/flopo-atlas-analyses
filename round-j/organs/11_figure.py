"""Figure: lineage signal against climate response for all traits, organs marked. -> fig_organs.pdf, fig_organs.png (183 mm wide)"""
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from lib import W
plt.rcParams.update({'font.size': 6.5, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.5, 'xtick.major.width': 0.5, 'ytick.major.width': 0.5, 'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42})
A = pd.read_csv(W + 'out/traits_wide.tsv', sep='\t', index_col=0); A = A[A.ok].copy(); C = pd.read_csv(W + 'out/contrasts_wide.tsv', sep='\t'); DEC = pd.read_csv(W + 'out/h1_tree_decay_wide.tsv', sep='\t'); H5 = pd.read_csv(W + 'out/h5_circularity_wide.tsv', sep='\t')
VEG, REP = '#0072B2', '#D55E00'; rng = np.random.default_rng(1)
MK = {'leaf': ('o', 0), 'stem': ('s', 0), 'whole plant': ('^', 0), 'inflorescence': ('v', 1), 'flower': ('o', 1), 'calyx': ('o', 1), 'corolla': ('o', 1), 'androecium': ('o', 1), 'gynoecium': ('o', 1), 'fruit': ('D', 1), 'seed': ('P', 1)}
LEG = [('leaf', 'leaf'), ('stem', 'stem'), ('whole plant', 'whole plant'), ('inflorescence', 'inflorescence'), ('flower', 'flower and its parts'), ('fruit', 'fruit'), ('seed', 'seed')]
fig = plt.figure(figsize=(183 / 25.4, 135 / 25.4)); gs = fig.add_gridspec(3, 2, width_ratios=[1.55, 1], left=0.095, right=0.99, top=0.965, bottom=0.095, hspace=0.75, wspace=0.42)
ax = fig.add_subplot(gs[:, 0]); FLOOR = 1e-4; y = A.adjR2_family.clip(lower=FLOOR) * 100
for o, (m, rep) in MK.items():
    d = A[A.organ == o]; ax.scatter(d.sG, y[d.index], marker=m, s=13, facecolors=REP if rep else 'white', edgecolors=REP if rep else VEG, linewidths=0.7, alpha=0.85, zorder=3 if rep else 2)
ax.set_yscale('log'); ax.set_ylim(FLOOR * 100 * 0.8, 90); ax.set_xlim(0, 1.12); ax.set_xlabel('Lineage signal: similarity of congeners described by different floras,\nrelative to the same species described twice (r$_G$/r$_S$)'); ax.set_ylabel('Climate response: variation inside families explained\nby temperature and rainfall of the range (%)')
ax.set_yticks([0.01, 0.1, 1, 10]); ax.set_yticklabels(['≤0.01', '0.1', '1', '10']); ax.axvline(1, lw=0.4, color='0.6', ls=':')
lab = {'size:PO:0000003:PATO:0000119': 'plant height', 'size:PO:0020039:PATO:0000921': 'leaf blade width', 'size:PO:0020039:PATO:0000122': 'leaf blade length', 'count:PO:0009029:PATO:0000070': 'stamen number', 'bin:PO:0000003:FLOPO:0991007': 'tufted habit',
       'bin:PO:0030107:PATO:0000467': 'fruit an achene', 'bin:PO:0030091:PATO:0000467': 'fruit a capsule', 'size:PO:0009059:PATO:0000122': 'corolla length', 'bin:PO:0009072:PATO:0001320': 'ovary pubescent', 'bin:PO:0009047:PATO:0002343': 'stem decumbent',
       'bin:PO:0020039:PATO:0001249': 'leaf dark green', 'size:PO:0009001:PATO:0000122': 'fruit length', 'bin:PO:0000003:FLOPO:0987001': 'tree', }
for t, s in lab.items():
    if t in A.index: ax.annotate(s, (A.sG[t], y[t]), xytext=(3, 2), textcoords='offset points', fontsize=5.5, color='0.15', zorder=5)
h = [plt.Line2D([], [], marker=MK[o][0], ls='', ms=4, mfc=REP if MK[o][1] else 'white', mec=REP if MK[o][1] else VEG, mew=0.7, label=l) for o, l in LEG]
ax.legend(handles=h, loc='upper left', frameon=False, ncol=2, columnspacing=0.8, handletextpad=0.2, title='open: vegetative    filled: reproductive', title_fontsize=6)
from scipy.stats import spearmanr
ax.text(0.04, 0.80, f'{len(A)} traits; rank correlation {spearmanr(A.sG, A.adjR2_family)[0]:+.2f}', transform=ax.transAxes, ha="left", va="top", fontsize=6); ax.text(-0.14, 1.0, 'a', transform=ax.transAxes, fontweight='bold', fontsize=9)
# b: by quality type
bx = fig.add_subplot(gs[0, 1]); order = A.groupby('qt').sG.mean().sort_values().index; order = [q for q in order if q != 'other'] + ['other']; names = {'other': 'count, type,\nother'}
for i, q in enumerate(order):
    for k, off, col in ((0, -0.16, VEG), (1, 0.16, REP)):
        v = A[(A.qt == q) & (A.repro == k)].sG.values
        if len(v) < 3: continue
        bs = [rng.choice(v, len(v)).mean() for _ in range(1000)]; lo, hi = np.percentile(bs, [2.5, 97.5]); bx.plot([i + off, i + off], [lo, hi], color=col, lw=0.8); bx.plot(i + off, v.mean(), 'o', ms=3.5, mfc=col if k else 'white', mec=col, mew=0.8)
bx.set_xticks(range(len(order))); bx.set_xticklabels([names.get(q, q) for q in order], rotation=35, ha='right'); bx.set_ylabel('r$_G$/r$_S$'); bx.set_ylim(0, 1.0); bx.set_title('Kind of quality, not organ, sets the signal', fontsize=6.5, loc='left', pad=2); bx.text(-0.75, 1.05, 'b', transform=bx.transAxes, fontweight='bold', fontsize=9)
# c: reproductive minus vegetative at equal quality type
cx = fig.add_subplot(gs[1, 1]); rowsc = [('noise ceiling r_S', 'repeatability between\nfloras (r$_S$)'), ('uncorrected r_G', 'congeners, as described\n(r$_G$)'), ('signal between genera r_G/r_S', 'congeners, corrected\n(r$_G$/r$_S$)'), ('signal between families r_F/r_S', 'same family, corrected\n(r$_F$/r$_S$)'), ('family_excess_species_tree (rank excess)', 'same family beyond\nequal age (tree)')]
for i, (m, l) in enumerate(rowsc):
    r = C[(C.measure == m) & (C.model == 'equal quality type')].iloc[0]; cx.plot([r.lo, r.hi], [i, i], color='0.2', lw=0.9); cx.plot(r['diff'], i, 's', ms=3.5, color='0.1' if (r.lo > 0 or r.hi < 0) else 'white', mec='0.1', mew=0.8)
cx.axvline(0, lw=0.5, color='0.5'); cx.set_yticks(range(len(rowsc))); cx.set_yticklabels([l for _, l in rowsc], fontsize=5.8); cx.invert_yaxis(); cx.set_xlabel('reproductive minus vegetative,\nat equal kind of quality'); cx.text(-0.75, 1.05, 'c', transform=cx.transAxes, fontweight='bold', fontsize=9)
# d: decay with age on the species tree
dx = fig.add_subplot(gs[2, 1]); d = DEC[DEC.tree.str.startswith('species')]; xs = np.arange(len(d))
dx.plot(xs, d.vegetative, '-o', color=VEG, mfc='white', ms=3.5, lw=0.9, label='vegetative'); dx.plot(xs, d.reproductive, '--o', color=REP, ms=3.5, lw=0.9, label='reproductive'); dx.set_xticks(xs); dx.set_xticklabels(d.age_My)
dx.set_xlabel('age of the common ancestor (million years)'); dx.set_ylabel('similarity / r$_S$'); dx.legend(frameon=False, loc='upper right'); dx.set_ylim(0, 0.7); dx.text(-0.75, 1.05, 'd', transform=dx.transAxes, fontweight='bold', fontsize=9)
fig.savefig(W + 'fig_organs.pdf'); fig.savefig(W + 'fig_organs.png', dpi=300); print('ok')
