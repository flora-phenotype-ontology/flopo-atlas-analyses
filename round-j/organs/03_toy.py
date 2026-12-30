"""Toy: threshold traits simulated on the GBMB species tree with known depth of signal and known flora noise, scored on the real records
(real floras, genera, families). Do the rank measure, the tree measure and D order the traits alike; does the noise correction hold?
-> out/toy.tsv"""
import numpy as np, pandas as pd, pickle, sys
from lib import *
rng = np.random.default_rng(11); R, T, pos, uni, num = load(); R = R[R.indep]; tr = pickle.load(open(W + 'data/trees.pkl', 'rb'))['gbmb']
R = R[R.species.isin(tr.tipindex)].copy(); R['tip'] = R.species.map(tr.tipindex).values
for c in ('species', 'genus', 'family', 'order', 'flora', 'grp'): R[c + '_c'] = pd.factorize(R[c])[0]
sp = R.drop_duplicates('tip').sort_values('tip'); assert len(sp) == tr.ntip
genus_node = np.zeros(tr.n, bool)
bins = [(0, 0, 'same species'), (0, 5, '<5 My'), (5, 15, '5-15'), (15, 40, '15-40'), (40, 80, '40-80'), (80, 200, '>80')]
def true_rank(zt):
    ge, fa = sp.genus_c.values, sp.family_c.values; nge, nfa = ge.max() + 1, fa.max() + 1; f_of_g = np.zeros(nge, int); f_of_g[ge] = fa
    Sg = np.bincount(ge, zt, nge); ng = np.bincount(ge, minlength=nge).astype(float); Xg = Sg ** 2 - np.bincount(ge, zt ** 2, nge); Ng = ng ** 2 - ng
    Sf = np.bincount(fa, zt, nfa); nf = np.bincount(fa, minlength=nfa).astype(float); Xf = Sf ** 2 - np.bincount(fa, zt ** 2, nfa) - np.bincount(f_of_g, Xg, nfa); Nf = nf ** 2 - nf - np.bincount(f_of_g, Ng, nfa)
    return wmean(Xg, Ng, Ng > 0)[0], wmean(Xf, Nf, Nf > 0)[0]
def measures(y_rec, y_true):
    out = {}; z, keep = standardise(y_rec, R.flora_c.values); d = R[keep]
    F, O, rest = rank_products(z, d.species_c.values, d.genus_c.values, d.family_c.values, d.order_c.values, d.grp_c.values); rS, rG, rF = rhos(F)
    out.update(r_S=rS, raw_G=rG, raw_F=rF, sig_G=rG / rS, sig_F=rF / rS)
    X, N = tree_products(z, d.tip.values, d.grp_c.values, tr); tS = wmean(X, N, tr.tip)[0]
    for lo, hi, nm in bins[1:]: out['tree ' + nm] = wmean(X, N, ~tr.tip & (tr.age > lo) & (tr.age <= hi))[0] / tS
    out['tree r_S'] = tS
    # truth: the same pair products on the noise-free species values, all pairs allowed (every species its own 'flora')
    zt = (y_true - y_true.mean()) / y_true.std(); g1 = np.arange(len(zt))
    tG, tF = true_rank(zt); out.update(true_G=tG, true_F=tF)
    c1 = np.concatenate([[0], np.cumsum(zt)]); c2 = np.concatenate([[0], np.cumsum(zt ** 2)]); k = (tr.hi - tr.lo).astype(float); Xt = (c1[tr.hi] - c1[tr.lo]) ** 2 - (c2[tr.hi] - c2[tr.lo]); Nt = k ** 2 - k
    ch = tr.parent >= 0; Xt = Xt - np.bincount(tr.parent[ch], Xt[ch], tr.n); Nt = Nt - np.bincount(tr.parent[ch], Nt[ch], tr.n)
    for lo, hi, nm in bins[1:3]: out['true tree ' + nm] = wmean(Xt, Nt, ~tr.tip & (tr.age > lo) & (tr.age <= hi))[0]
    one = d.assign(y=y_rec[keep], u=rng.random(len(d))).sort_values('u').drop_duplicates('tip'); t2 = Tree(tr.parent, tr.length, tr.name, keep=set(one.species))
    yv = one.set_index('species').y.reindex(t2.tipnames).values; out['1-D'] = 1 - fp_D(t2, yv, rng, P=30)
    return out
rows = []
deepL = np.where(tr.age[np.maximum(tr.parent, 0)] > 30, tr.length - np.maximum(30 - tr.age, 0), 0); deepL = np.maximum(deepL, 0)  # only the part of each branch older than 30 My
for depth, L in (('whole tree', None), ('older than 30 My only', deepL)):
    for lam in (0.2, 0.5, 0.9):
        bm = sim_bm(tr, 1, rng, L)[:, 0]; bm = (bm - bm.mean()) / bm.std(); liab = np.sqrt(lam) * bm + np.sqrt(1 - lam) * rng.standard_normal(tr.ntip)
        for prev in (0.5, 0.15):
            yt = (liab > np.quantile(liab, 1 - prev)).astype(float)
            for err, shift in ((0, 0), (0.1, 0), (0.25, 0), (0.1, 0.15)):
                yr = yt[R.tip.values].copy(); flip = rng.random(len(yr)) < err; yr[flip] = 1 - yr[flip]
                if shift:  # flora vocabulary: each flora drops the state with its own probability
                    pf = rng.uniform(0, 2 * shift, R.flora_c.max() + 1); yr = yr * (rng.random(len(yr)) > pf[R.flora_c.values])
                m = measures(yr, yt); m.update(depth=depth, lam=lam, prevalence=prev, error=err, flora_bias=shift); rows.append(m); print(m, flush=True)
D = pd.DataFrame(rows); c = ['depth', 'lam', 'prevalence', 'error', 'flora_bias']; D = D[c + [x for x in D.columns if x not in c]]; D.to_csv(W + 'out/toy.tsv', sep='\t', index=False, float_format='%.3f')
pd.set_option('display.width', 300); print(D.round(2).to_string())
from scipy.stats import spearmanr
a = D[(D.error == 0)]; print('error-free traits: Spearman sig_G ~ true_G', spearmanr(a.sig_G, a.true_G)[0].round(3), '; tree<5My ~ true_G', spearmanr(a['tree <5 My'], a.true_G)[0].round(3), '; 1-D ~ sig_G', spearmanr(a['1-D'], a.sig_G)[0].round(3), '; 1-D ~ sig_F', spearmanr(a['1-D'], a.sig_F)[0].round(3))
print('all: mean abs error of corrected sig_G against truth', (D.sig_G - D.true_G).abs().mean().round(3), 'of uncorrected', (D.raw_G - D.true_G).abs().mean().round(3), '; sig_F', (D.sig_F - D.true_F).abs().mean().round(3), 'raw_F', (D.raw_F - D.true_F).abs().mean().round(3))
