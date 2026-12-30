"""Tests H0-H7 from the per-trait tables. Family bootstrap from the stored per-family sums. -> out/traits.tsv and out/h*.tsv, log/07.log"""
import numpy as np, pandas as pd, sys, warnings
warnings.filterwarnings('ignore')
from scipy.stats import spearmanr
from lib import *
pd.set_option('display.width', 250); pd.set_option('display.max_rows', 500); rng = np.random.default_rng(7); B = 500
tag = sys.argv[1] if len(sys.argv) > 1 else 'main'; filt = sys.argv[2] if len(sys.argv) > 2 else 'strict'; sfx = ('' if tag == 'main' else '_' + tag) + ('' if filt == 'strict' else '_' + filt); NSE = 5 if filt == 'strict' else 3
S = pd.read_csv(W + f'out/signal_{tag}.tsv', sep='\t', index_col=0); Z = np.load(W + f'data/F_{tag}.npz', allow_pickle=True); F = Z['F'].astype(float); assert list(Z['traits']) == list(S.index)
nfa = F.shape[1]; Wb = rng.multinomial(nfa, np.ones(nfa) / nfa, B).astype(float)                      # families resampled
def rr(j): return (Wb @ F[:, :, j + 2].T) / np.maximum(Wb @ F[:, :, j + 3].T, 1e-12)               # B x traits
bS, bG, bF = rr(0), rr(4), rr(8); S['se_S'] = bS.std(0); S['sG'] = S.r_G / S.r_S; S['sF'] = S.r_F / S.r_S; S['sO'] = S.r_O / S.r_S; S['deep'] = S.r_F / S.r_G
isb = S.index.str.startswith('bin:'); ok = (S.pairs_S >= 300) & (S.r_S >= 0.15) & (S.r_S >= NSE * S.se_S) & (~isb | ((S.freq >= 0.02) & (S.freq <= 0.98))) & (S.organ != 'other') & S.repro.notna()
base = (S.pairs_S >= 300) & (~isb | ((S.freq >= 0.02) & (S.freq <= 0.98))) & (S.organ != 'other') & S.repro.notna()
print('filter', filt, '; traits computed', len(S), '; 300+ species in two floras, frequency, organ known', base.sum(), '; also r_S >= 0.15', (base & (S.r_S >= 0.15)).sum(), '; pass all', ok.sum())
S['ok'] = ok; qn = S[ok].qtype.value_counts(); S['qt'] = np.where(S.qtype.map(qn).fillna(0) >= 8, S.qtype, 'other'); S['rarity'] = np.where(isb, (S.freq - 0.5).abs(), 0.0)
S['sG_lo'], S['sG_hi'] = np.percentile(bG / bS, [2.5, 97.5], 0); S['sF_lo'], S['sF_hi'] = np.percentile(bF / bS, [2.5, 97.5], 0)
if tag == 'main':
    C = pd.read_csv(W + 'out/climate.tsv', sep='\t', index_col=0); S = S.join(C); CZ = np.load(W + 'data/C.npz', allow_pickle=True); M = CZ['M'].astype(float); cidx = pd.Series(np.arange(len(CZ['traits'])), index=CZ['traits'])
    try: S = S.join(pd.read_csv(W + 'out/D.tsv', sep='\t', index_col=0)); S['oneminusD'] = 1 - S.D; S['oneminusD_corr'] = (1 - S.D) / S.s_same
    except FileNotFoundError: pass
    S['clim_true_genus'] = S.adjR2_genus * S.var_in_genus / (S.r_S - S.r_G).where((S.r_S - S.r_G) > 0.05)
A = S[ok].copy(); ia = np.flatnonzero(ok.values); print(pd.crosstab(A.organ, A.qt, margins=True).to_string())
out = open(W + f'out/verdicts{sfx}.txt', 'w')
def say(*a):
    s = ' '.join(str(x) for x in a); print(s); out.write(s + '\n')
# ---------- design matrices
VEG = ['leaf', 'stem', 'root', 'whole plant']; ORGS = ['leaf', 'stem', 'whole plant', 'inflorescence', 'flower', 'calyx', 'corolla', 'androecium', 'gynoecium', 'fruit', 'seed']
qd = pd.get_dummies(A.qt, drop_first=True).astype(float); X1 = np.column_stack([np.ones(len(A)), A.repro.values, qd.values, A.rarity.values]); X0 = np.column_stack([np.ones(len(A)), A.repro.values])
def coef(X, y, j=1):
    m = np.isfinite(y); return np.linalg.lstsq(X[m], y[m], rcond=None)[0][j]
def ci(v): return f'{np.percentile(v, 2.5):+.3f} to {np.percentile(v, 97.5):+.3f}'
def contrast(name, y, yb, X=None, rows=None, sel=None):
    """repro minus vegetative: raw and at equal quality type; intervals from families (yb: B x traits) and from resampling traits"""
    res = {}; sel = np.ones(len(A), bool) if sel is None else sel; y = np.asarray(y, float)[sel]; yb = yb[:, sel] if yb is not None else None
    for lab, XX in (('raw', X0[sel]), ('equal quality type', X1[sel])):
        est = coef(XX, y); fb = np.array([coef(XX, yb[b]) for b in range(B)]) if yb is not None else None
        tb = []
        for _ in range(B): k = rng.integers(0, len(y), len(y)); tb.append(coef(XX[k], y[k]))
        both = []
        if yb is not None:
            for b in range(B): k = rng.integers(0, len(y), len(y)); both.append(coef(XX[k], yb[b][k]))
        say(f'{name} | reproductive minus vegetative, {lab}: {est:+.3f}; families {ci(fb) if fb is not None else "-"}; traits {ci(tb)}; both {ci(both) if both else "-"}; n traits {int(np.isfinite(y).sum())}')
        res[lab] = (est, np.percentile(both if both else tb, [2.5, 97.5]))
        if rows is not None: rows.append(dict(measure=name, model=lab, diff=est, lo=res[lab][1][0], hi=res[lab][1][1], interval='families and traits resampled' if both else 'traits resampled', n_traits=int(np.isfinite(y).sum())))
    return res
# ---------- H0
say('== H0 noise ceiling'); h0 = A.groupby('organ').agg(traits=('r_S', 'size'), r_S=('r_S', 'mean'), r_S_median=('r_S', 'median')).reindex(ORGS); h0q = A.groupby('qt').agg(traits=('r_S', 'size'), r_S=('r_S', 'mean'), r_S_median=('r_S', 'median'))
pd.concat([h0.assign(by='organ'), h0q.assign(by='quality type')]).to_csv(W + f'out/h0_noise{sfx}.tsv', sep='\t', float_format='%.3f'); say(h0.round(3).to_string()); say(h0q.round(3).to_string())
say('r_S reproductive', round(A[A.repro == 1].r_S.mean(), 3), 'vegetative', round(A[A.repro == 0].r_S.mean(), 3), '; Spearman uncorrected r_G against corrected r_G/r_S', round(spearmanr(A.r_G, A.sG)[0], 3), '; r_F against r_F/r_S', round(spearmanr(A.r_F, A.sF)[0], 3))
rows = []; contrast('noise ceiling r_S', A.r_S.values, bS[:, ia], rows=rows)
# ---------- pooled ratios: all traits with 300+ species in two floras, no filter on r_S (sums are not hurt by noisy single ratios)
Pm = S[base].copy(); ip = np.flatnonzero(base.values); qnp = Pm.qtype.value_counts(); Pm['qt'] = np.where(Pm.qtype.map(qnp) >= 8, Pm.qtype, 'other')
def pooled(name, num, den, numb, denb):
    cells = [(q, np.flatnonzero(((Pm.qt == q) & (Pm.repro == 1)).values), np.flatnonzero(((Pm.qt == q) & (Pm.repro == 0)).values)) for q in sorted(Pm.qt.unique())]; cells = [c for c in cells if len(c[1]) >= 4 and len(c[2]) >= 4]
    def est(n_, d_, res=False):
        ds = []; ws = []; ar = []; av = []
        for q, a, b in cells:
            if res: a = rng.choice(a, len(a)); b = rng.choice(b, len(b))
            ra = n_[a].sum() / d_[a].sum(); rb = n_[b].sum() / d_[b].sum(); ds.append(ra - rb); ws.append(len(a) * len(b) / (len(a) + len(b))); ar.append(ra); av.append(rb)
        return np.average(ds, weights=ws), ds, ar, av
    e, ds, ar, av = est(num, den); bs = [est(numb[b], denb[b], True)[0] for b in range(B)]; r1 = (Pm.repro == 1).values; raw = num[r1].sum() / den[r1].sum() - num[~r1].sum() / den[~r1].sum()
    say(f'{name} | pooled ratio, reproductive minus vegetative: raw {raw:+.3f}; at equal quality type {e:+.3f} ({ci(bs)}; families and traits resampled); traits {len(Pm)}; by type: ' + '; '.join(f'{c[0]} {r:.2f} vs {v:.2f} (n {len(c[1])}/{len(c[2])})' for c, r, v in zip(cells, ar, av)))
    rows.append(dict(measure=name + ', pooled ratio over all traits with 300+ species in two floras', model='equal quality type', diff=e, lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5), interval='families and traits resampled', n_traits=len(Pm)))
    return pd.DataFrame({'quality_type': [c[0] for c in cells], 'reproductive': ar, 'vegetative': av, 'n_repro': [len(c[1]) for c in cells], 'n_veg': [len(c[2]) for c in cells], 'measure': name})
# ---------- H1
say('== H1 lineage signal by organ')
def organ_table(cols):
    g = A.groupby('organ'); t = g[cols].mean().add_prefix('mean '); t['traits'] = g.size(); t['pooled r_G/r_S'] = g.r_G.sum() / g.r_S.sum(); t['pooled r_F/r_S'] = g.r_F.sum() / g.r_S.sum(); t['median r_G/r_S'] = g.sG.median(); t['median r_F/r_S'] = g.sF.median(); return t.reindex(ORGS)
h1 = organ_table(['sG', 'sF', 'r_G', 'r_F', 'r_S']); g = A.groupby('repro'); h1b = g[['sG', 'sF', 'r_G', 'r_F', 'r_S']].mean().add_prefix('mean '); h1b['traits'] = g.size(); h1b['pooled r_G/r_S'] = g.r_G.sum() / g.r_S.sum(); h1b['pooled r_F/r_S'] = g.r_F.sum() / g.r_S.sum()
h1b['median r_G/r_S'] = g.sG.median(); h1b['median r_F/r_S'] = g.sF.median(); h1b.index = ['vegetative', 'reproductive']; h1 = pd.concat([h1, h1b]); h1.to_csv(W + f'out/h1_organ{sfx}.tsv', sep='\t', float_format='%.3f'); say(h1.round(3).to_string())
contrast('signal between genera r_G/r_S', A.sG.values, (bG / bS)[:, ia], rows=rows); contrast('signal between families r_F/r_S', A.sF.values, (bF / bS)[:, ia], rows=rows)
contrast('uncorrected r_G', A.r_G.values, bG[:, ia], rows=rows); contrast('uncorrected r_F', A.r_F.values, bF[:, ia], rows=rows)
pl = pd.concat([pooled('r_G/r_S', Pm.r_G.values, Pm.r_S.values, bG[:, ip], bS[:, ip]), pooled('r_F/r_S', Pm.r_F.values, Pm.r_S.values, bF[:, ip], bS[:, ip]), pooled('r_F/r_G', Pm.r_F.values, Pm.r_G.values, bF[:, ip], bG[:, ip])]); pl.to_csv(W + f'out/h1_pooled{sfx}.tsv', sep='\t', index=False, float_format='%.3f')
go = Pm.groupby('organ'); po = pd.DataFrame({'traits': go.size(), 'pooled r_G/r_S': go.r_G.sum() / go.r_S.sum(), 'pooled r_F/r_S': go.r_F.sum() / go.r_S.sum(), 'pooled r_F/r_G': go.r_F.sum() / go.r_G.sum(), 'mean r_S': go.r_S.mean()}); po.to_csv(W + f'out/h1_pooled_organ{sfx}.tsv', sep='\t', float_format='%.3f'); say(po.round(3).to_string())
hi = (A.r_S >= 0.3).values; say('traits with r_S >= 0.3:', hi.sum()); contrast('r_G/r_S, traits with r_S>=0.3', A.sG.values, (bG / bS)[:, ia], sel=hi, rows=rows); contrast('r_F/r_S, traits with r_S>=0.3', A.sF.values, (bF / bS)[:, ia], sel=hi, rows=rows)
# organ x quality type
ct = A.pivot_table(index='organ', columns='qt', values='sG', aggfunc='mean').reindex(ORGS); cf = A.pivot_table(index='organ', columns='qt', values='sF', aggfunc='mean').reindex(ORGS)
pd.concat([ct.assign(measure='r_G/r_S'), cf.assign(measure='r_F/r_S'), A.pivot_table(index='organ', columns='qt', values='sG', aggfunc='size').reindex(ORGS).assign(measure='traits')]).to_csv(W + f'out/h1_organ_by_type{sfx}.tsv', sep='\t', float_format='%.3f')
say('r_G/r_S by organ and quality type'); say(ct.round(2).to_string()); say('r_F/r_S'); say(cf.round(2).to_string())
qrows = []
for q, d in A.groupby('qt'):
    for m in ('sG', 'sF'):
        a, b = d[d.repro == 1][m], d[d.repro == 0][m]
        if len(a) >= 4 and len(b) >= 4:
            bs = [a.sample(len(a), replace=True, random_state=int(rng.integers(1e9))).mean() - b.sample(len(b), replace=True, random_state=int(rng.integers(1e9))).mean() for _ in range(B)]
            qrows.append(dict(quality_type=q, measure=m, reproductive=a.mean(), vegetative=b.mean(), diff=a.mean() - b.mean(), lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5), n_repro=len(a), n_veg=len(b)))
Q = pd.DataFrame(qrows); Q.to_csv(W + f'out/h1_within_type{sfx}.tsv', sep='\t', index=False, float_format='%.3f'); say(Q.round(3).to_string()); say('same sign in', (Q[Q.measure == 'sG']['diff'] > 0).sum(), 'of', (Q.measure == 'sG').sum(), 'types (genus);', (Q[Q.measure == 'sF']['diff'] > 0).sum(), 'of', (Q.measure == 'sF').sum(), '(family)')
# ---------- H2
say('== H2 organ against quality type')
def R2(X, y): b = np.linalg.lstsq(X, y, rcond=None)[0]; return 1 - ((y - X @ b) ** 2).sum() / ((y - y.mean()) ** 2).sum()
od = pd.get_dummies(A.organ, drop_first=True).astype(float).values; one = np.ones((len(A), 1)); h2 = []
for m in ('sG', 'sF', 'r_S'):
    y = A[m].values; full = R2(np.column_stack([one, od, qd.values]), y); ro = R2(np.column_stack([one, od]), y); rq = R2(np.column_stack([one, qd.values]), y)
    # chance level of each block: labels shuffled among traits
    po = [R2(np.column_stack([one, od[rng.permutation(len(y))], qd.values]), y) - rq for _ in range(300)]; pq = [R2(np.column_stack([one, od, qd.values[rng.permutation(len(y))]]), y) - ro for _ in range(300)]
    h2.append(dict(measure=m, R2_organ_alone=ro, R2_type_alone=rq, R2_both=full, organ_after_type=full - rq, type_after_organ=full - ro, organ_after_type_chance95=np.percentile(po, 95), type_after_organ_chance95=np.percentile(pq, 95), df_organ=od.shape[1], df_type=qd.shape[1]))
H2 = pd.DataFrame(h2); H2.to_csv(W + f'out/h2_organ_vs_type{sfx}.tsv', sep='\t', index=False, float_format='%.3f'); say(H2.round(3).to_string())
g = A.groupby('qt'); tq = g[['sG', 'sF', 'r_S']].mean(); tq['traits'] = g.size(); tq['pooled r_G/r_S'] = g.r_G.sum() / g.r_S.sum(); tq['pooled r_F/r_S'] = g.r_F.sum() / g.r_S.sum(); tq.sort_values('sG').to_csv(W + f'out/h2_by_type{sfx}.tsv', sep='\t', float_format='%.3f'); say(tq.sort_values('sG').round(3).to_string())
# ---------- H6 depth
say('== H6 depth'); A['deep'] = A.r_F / A.r_G; gd = A.groupby('repro'); say('pooled r_F/r_G: vegetative', round(gd.r_F.sum()[0] / gd.r_G.sum()[0], 3), 'reproductive', round(gd.r_F.sum()[1] / gd.r_G.sum()[1], 3))
dm = (A.r_G >= 0.05).values; contrast('share of the between-genus signal that lies between families r_F/r_G (traits with r_G>=0.05)', A.deep.values, (bF / bG)[:, ia], sel=dm, rows=rows)
contrast('between orders r_O/r_S', A.sO.values, None, rows=rows)
d6 = A.groupby('organ').apply(lambda d: pd.Series({'traits': len(d), 'pooled r_F/r_G': d.r_F.sum() / d.r_G.sum(), 'pooled r_O/r_G': d.r_O.sum() / d.r_G.sum(), 'pooled r_O/r_S': d.r_O.sum() / d.r_S.sum()})).reindex(ORGS); d6.to_csv(W + f'out/h6_depth{sfx}.tsv', sep='\t', float_format='%.3f'); say(d6.round(3).to_string())
if tag != 'main':
    pd.DataFrame(rows).to_csv(W + f'out/contrasts{sfx}.tsv', sep='\t', index=False, float_format='%.4f'); S.to_csv(W + f'out/traits{sfx}.tsv', sep='\t', float_format='%.5g'); sys.exit()
# ---------- trees
say('== trees: do the measures agree')
ZB = [0, 15, 30, 50, 80, 110]; SBb = [0, 2, 5, 10, 20, 40, 80]; tk = (A.sn_same >= 150) & (A.s_same >= 0.15); say('traits usable on the species tree (150+ same-species pairs, r_S there >= 0.15):', tk.sum())
for b in ZB: A[f'zs{b}'] = A[f'z{b}'] / A.r_S
for b in SBb: A[f'ss{b}'] = (A[f's{b}'] / A.s_same).where(tk)
A['ss_gen'] = (A.s_gen / A.s_same).where(tk); A['ss_fam'] = (A.s_fam / A.s_same).where(tk); A['ss_young'] = ((A.s0 * np.sqrt(A.sn0) + A.s2 * np.sqrt(A.sn2) + A.s5 * np.sqrt(A.sn5)) / (np.sqrt(A.sn0) + np.sqrt(A.sn2) + np.sqrt(A.sn5)) / A.s_same).where(tk)
A['ss_mid'] = ((A.s10 * np.sqrt(A.sn10) + A.s20 * np.sqrt(A.sn20)) / (np.sqrt(A.sn10) + np.sqrt(A.sn20)) / A.s_same).where(tk); A['zs_young'] = (A.z0 * np.sqrt(A.zn0) + A.z15 * np.sqrt(A.zn15)) / (np.sqrt(A.zn0) + np.sqrt(A.zn15)) / A.r_S
ag = []
def agree(a, b, la, lb):
    m = A[a].notna() & A[b].notna(); r = spearmanr(A[a][m], A[b][m])[0]; ag.append(dict(measure_1=la, measure_2=lb, spearman=r, pearson=np.corrcoef(A[a][m], A[b][m])[0, 1], traits=int(m.sum()))); say(f'{la} ~ {lb}: Spearman {r:.3f}, n {m.sum()}')
agree('sG', 'ss_young', 'rank: between genera r_G/r_S', 'species tree: pairs younger than 10 My / same species'); agree('sG', 'ss_gen', 'rank: between genera r_G/r_S', 'species tree: nodes inside one genus')
agree('sF', 'ss_mid', 'rank: between families r_F/r_S', 'species tree: pairs 10-40 My'); agree('sF', 'zs_young', 'rank: between families r_F/r_S', 'genus tree: pairs in different genera younger than 30 My')
agree('sF', 'zs30', 'rank: between families r_F/r_S', 'genus tree: 30-50 My'); agree('sO', 'zs80', 'rank: between orders r_O/r_S', 'genus tree: 80-110 My')
if 'oneminusD' in A:
    agree('sG', 'oneminusD', 'rank: between genera r_G/r_S', '1 - D, uncorrected'); agree('r_G', 'oneminusD', 'rank: uncorrected r_G', '1 - D, uncorrected'); agree('sG', 'oneminusD_corr', 'rank: between genera r_G/r_S', '(1 - D) / r_S'); agree('ss_young', 'oneminusD_corr', 'species tree: younger than 10 My', '(1 - D) / r_S'); agree('r_S', 'oneminusD', 'noise ceiling r_S', '1 - D, uncorrected')
pd.DataFrame(ag).to_csv(W + f'out/tree_agreement{sfx}.tsv', sep='\t', index=False, float_format='%.3f')
# decay with age by organ class
dec = []
for lab, cols, ages in (('genus tree (Zuntini 2024), pairs in different genera', [f'zs{b}' for b in ZB], ['0-15', '15-30', '30-50', '50-80', '80-110', '>110']), ('species tree (Smith and Brown 2018)', [f'ss{b}' for b in SBb], ['0-2', '2-5', '5-10', '10-20', '20-40', '40-80', '>80'])):
    for c, a in zip(cols, ages):
        y = A[c].values; m = np.isfinite(y); est = coef(X1[m], y[m]); raw = coef(X0[m], y[m]); tb = []
        for _ in range(B): k = rng.choice(np.flatnonzero(m), m.sum()); tb.append(coef(X1[k], y[k]))
        dec.append(dict(tree=lab, age_My=a, vegetative=np.nanmean(y[A.repro.values == 0]), reproductive=np.nanmean(y[A.repro.values == 1]), diff_raw=raw, diff_equal_type=est, lo=np.percentile(tb, 2.5), hi=np.percentile(tb, 97.5), traits=int(m.sum())))
DEC = pd.DataFrame(dec); DEC.to_csv(W + f'out/h1_tree_decay{sfx}.tsv', sep='\t', index=False, float_format='%.3f'); say(DEC.round(3).to_string()); say('(intervals: traits resampled)')
do = A.groupby('organ')[[f'zs{b}' for b in ZB] + [f'ss{b}' for b in SBb] + ['ss_gen', 'ss_fam']].mean().reindex(ORGS); do.to_csv(W + f'out/tree_decay_by_organ{sfx}.tsv', sep='\t', float_format='%.3f'); say(do.round(2).to_string())
if 'oneminusD' in A: contrast('1 - D uncorrected (species tree)', A.oneminusD.values, None, rows=rows); contrast('(1 - D)/r_S (species tree)', A.oneminusD_corr.where(tk).values, None, rows=rows)
contrast('species tree, pairs younger than 10 My', A.ss_young.values, None, rows=rows); contrast('species tree, pairs 10-40 My', A.ss_mid.values, None, rows=rows); contrast('genus tree, pairs younger than 30 My', A.zs_young.values, None, rows=rows); contrast('genus tree, pairs 30-50 My', A.zs30.values, None, rows=rows)
# ---------- H5 circularity
say('== H5 circular taxonomy: at equal age, pairs inside one family minus pairs in different families')
h5 = []
def excess(cols, name, minpairs=200):
    num = np.zeros(len(A)); den = np.zeros(len(A)); ins = np.zeros(len(A)); outs = np.zeros(len(A))
    for i_, o_, ni, no in cols:
        m = ((A[ni] >= minpairs) & (A[no] >= minpairs)).values; w = np.where(m, np.sqrt(np.minimum(A[ni], A[no]).clip(lower=0)), 0); num += np.nan_to_num(w * (A[i_] - A[o_]).values); den += w; ins += np.nan_to_num(w * A[i_].values); outs += np.nan_to_num(w * A[o_].values)
    A[name] = np.where(den > 0, num / np.maximum(den, 1e-9), np.nan) / A.r_S; A[name + '_in'] = np.where(den > 0, ins / np.maximum(den, 1e-9), np.nan) / A.r_S; A[name + '_out'] = np.where(den > 0, outs / np.maximum(den, 1e-9), np.nan) / A.r_S
    g = A.groupby('repro')[[name + '_in', name + '_out', name]].mean(); say(name); say(g.round(3).to_string()); r = contrast(name + ' (rank excess)', A[name].values, None, rows=rows)
    for k in (0, 1): h5.append(dict(test=name, group=['vegetative', 'reproductive'][k], inside=g.iloc[k, 0], outside=g.iloc[k, 1], excess=g.iloc[k, 2], traits=int((A[name].notna() & (A.repro == k)).sum())))
    h5.append(dict(test=name, group='reproductive minus vegetative, equal quality type', excess=r['equal quality type'][0], lo=r['equal quality type'][1][0], hi=r['equal quality type'][1][1], traits=int(A[name].notna().sum())))
excess([(f'z{b}_in', f'z{b}_out', f'zn{b}_in', f'zn{b}_out') for b in (15, 30, 50, 80)], 'family_excess_genus_tree'); excess([(f's{b}_in', f's{b}_out', f'sn{b}_in', f'sn{b}_out') for b in (10, 20, 40)], 'family_excess_species_tree', 100)
excess([(f's{b}_gin', f's{b}_gout', f'sn{b}_gin', f'sn{b}_gout') for b in (2, 5, 10)], 'genus_excess_species_tree', 100)
pd.DataFrame(h5).to_csv(W + f'out/h5_circularity{sfx}.tsv', sep='\t', index=False, float_format='%.3f')
eo = A.groupby('organ')[['family_excess_genus_tree', 'family_excess_species_tree', 'genus_excess_species_tree']].mean().reindex(ORGS); eo.to_csv(W + f'out/h5_by_organ{sfx}.tsv', sep='\t', float_format='%.3f'); say(eo.round(3).to_string())
# ---------- H3 climate
say('== H3 climate with lineage fixed'); ci_ = cidx.reindex(A.index).values.astype(int); Mg = M[ci_, 0]; Mf = M[ci_, 1]
def adjr2(Mx, w):
    s = np.einsum('f,tfk->tk', w, Mx); n, c, yy, ay, by, aa, ab, bb = s.T; det = aa * bb - ab ** 2; ex = (ay * (bb * ay - ab * by) + by * (aa * by - ab * ay)) / det; R2_ = ex / yy; df = n - c; return 1 - (1 - R2_) * df / np.maximum(df - 2, 1)
cg = np.array([adjr2(Mg, Wb[b]) for b in range(B)]); cf_ = np.array([adjr2(Mf, Wb[b]) for b in range(B)])
A['clim_g_lo'], A['clim_g_hi'] = np.percentile(cg, [2.5, 97.5], 0); A['clim_f_lo'], A['clim_f_hi'] = np.percentile(cf_, [2.5, 97.5], 0)
say('share of traits whose family-bootstrap interval of the within-genus climate share excludes zero:', round((A.clim_g_lo > 0).mean(), 3), '; within family:', round((A.clim_f_lo > 0).mean(), 3), '; permuted climate, mean adjusted share', round(A.adjR2_genus_perm.mean(), 5), 'max', round(A.adjR2_genus_perm.max(), 4))
g = A.groupby('organ'); h3 = g[['adjR2_genus', 'adjR2_family', 'clim_true_genus']].mean(); h3['median within genus'] = g.adjR2_genus.median(); h3['median within family'] = g.adjR2_family.median(); h3['traits'] = g.size(); h3 = h3.reindex(ORGS)
g = A.groupby('repro'); h3b = g[['adjR2_genus', 'adjR2_family', 'clim_true_genus']].mean(); h3b['median within genus'] = g.adjR2_genus.median(); h3b['median within family'] = g.adjR2_family.median(); h3b['traits'] = g.size(); h3b.index = ['vegetative', 'reproductive']
g = A.groupby('qt'); h3q = g[['adjR2_genus', 'adjR2_family', 'clim_true_genus']].mean(); h3q['median within genus'] = g.adjR2_genus.median(); h3q['median within family'] = g.adjR2_family.median(); h3q['traits'] = g.size()
pd.concat([h3, h3b, h3q]).to_csv(W + f'out/h3_climate{sfx}.tsv', sep='\t', float_format='%.4f'); say(pd.concat([h3, h3b, h3q]).round(4).to_string())
contrast('climate share within genus (adjusted R2)', A.adjR2_genus.values, cg, rows=rows); contrast('climate share within family (adjusted R2)', A.adjR2_family.values, cf_, rows=rows); contrast('climate share within genus, corrected for noise', A.clim_true_genus.values, None, rows=rows)
contrast('log10 climate share within family (floored at 1e-4)', np.log10(A.adjR2_family.clip(lower=1e-4)).values, np.log10(np.clip(cf_, 1e-4, None)), rows=rows)
# ---------- H4 trade-off
say('== H4 lineage signal against climate response across traits'); h4 = []
def tr_off(a, b, lab, ab_=None, bb_=None, sel=None):
    m = (A[a].notna() & A[b].notna()).values if sel is None else sel & (A[a].notna() & A[b].notna()).values
    if m.sum() < 8: return
    r = spearmanr(A[a][m], A[b][m])[0]; tb = []
    for q in range(B):
        k = rng.choice(np.flatnonzero(m), m.sum())
        tb.append(spearmanr(ab_[q][k], bb_[q][k])[0] if ab_ is not None else spearmanr(A[a].values[k], A[b].values[k])[0])
    h4.append(dict(test=lab, spearman=r, lo=np.percentile(tb, 2.5), hi=np.percentile(tb, 97.5), traits=int(m.sum()), interval='families and traits resampled' if ab_ is not None else 'traits resampled')); say(f'{lab}: Spearman {r:+.3f} ({ci(tb)}), n {m.sum()}')
sGb = (bG / bS)[:, ia]; sFb = (bF / bS)[:, ia]
tr_off('sG', 'adjR2_genus', 'signal between genera against climate share within genus', sGb, cg); tr_off('sF', 'adjR2_family', 'signal between families against climate share within family', sFb, cf_); tr_off('sG', 'adjR2_family', 'signal between genera against climate share within family', sGb, cf_)
tr_off('sG', 'clim_true_genus', 'signal between genera against noise-corrected climate share within genus'); tr_off('r_S', 'adjR2_genus', 'noise ceiling against climate share within genus (control)', bS[:, ia], cg)
for q in sorted(A.qt.unique()): tr_off('sG', 'adjR2_family', f'  within quality type {q}: genera signal against climate within family', sGb, cf_, sel=(A.qt == q).values)
for k, nm in ((0, 'vegetative'), (1, 'reproductive')): tr_off('sG', 'adjR2_family', f'  {nm} traits only', sGb, cf_, sel=(A.repro == k).values)
pd.DataFrame(h4).to_csv(W + f'out/h4_tradeoff{sfx}.tsv', sep='\t', index=False, float_format='%.3f')
# partial: climate share on signal with type and organ
yv = A.adjR2_family.values; Xp = np.column_stack([X1, A.sG.values]); bp = np.linalg.lstsq(Xp, yv, rcond=None)[0]; tb = []
for _ in range(B): k = rng.integers(0, len(yv), len(yv)); tb.append(np.linalg.lstsq(Xp[k], yv[k], rcond=None)[0][-1])
say(f'slope of climate share within family on r_G/r_S at equal organ class and quality type: {bp[-1]:+.4f} ({ci(tb)}; traits resampled)')
# ---------- H7 exceptions
say('== H7 exceptions'); cols = ['organ', 'qt', 'entity', 'quality', 'n_rec', 'freq', 'r_S', 'sG', 'sG_lo', 'sG_hi', 'sF', 'adjR2_genus', 'clim_g_lo', 'adjR2_family', 'clim_f_lo', 'bT_family', 'bP_family']
q9c = A.adjR2_family.quantile(0.9); q9s = A.sG.quantile(0.9); e1 = A[(A.repro == 1) & (A.adjR2_family >= q9c) & (A.clim_f_lo > 0)].sort_values('adjR2_family', ascending=False)[cols]; e2 = A[(A.repro == 0) & (A.sG >= q9s)].sort_values('sG', ascending=False)[cols]
e3 = A[(A.repro == 1) & (A.sG <= A.sG.quantile(0.1))].sort_values('sG')[cols]; e4 = A[(A.sG >= A.sG.median()) & (A.adjR2_family >= q9c) & (A.clim_f_lo > 0)].sort_values('adjR2_family', ascending=False)[cols]
pd.concat([e1.assign(list='reproductive, top tenth of climate response'), e2.assign(list='vegetative, top tenth of lineage signal'), e3.assign(list='reproductive, bottom tenth of lineage signal'), e4.assign(list='conserved above the median AND top tenth of climate response')]).to_csv(W + f'out/h7_exceptions{sfx}.tsv', sep='\t', float_format='%.4g')
for nm, e in (('reproductive that follow climate', e1), ('vegetative, strongly conserved', e2), ('reproductive, least conserved', e3), ('conserved and climate-following', e4)): say(nm); say(e.round(3).to_string())
say('share of top-tenth climate traits (within family) that are reproductive:', round(A[A.adjR2_family >= q9c].repro.mean(), 3), 'against', round(A.repro.mean(), 3), 'of all traits; share of top-tenth signal traits that are reproductive:', round(A[A.sG >= q9s].repro.mean(), 3))
pd.DataFrame(rows).to_csv(W + f'out/contrasts{sfx}.tsv', sep='\t', index=False, float_format='%.4f')
S = S.join(A[[c for c in A.columns if c not in S.columns]]); S.to_csv(W + f'out/traits{sfx}.tsv', sep='\t', float_format='%.5g'); out.close()
