"""Lineage similarity of every trait by rank and by tree, from pairs of records in different floras.
usage: 05_signal.py TAG [overall] [coarse] [subset=monocot|nonmonocot|woody|herb|twoflora|single:<flora>|wfo]
-> out/signal_TAG.tsv, data/F_TAG.npz (per-family sums for the family bootstrap)"""
import numpy as np, pandas as pd, pickle, sys
from lib import *
tag = sys.argv[1]; opts = sys.argv[2:]; within = 'overall' not in opts; coarse = 'coarse' in opts; subset = next((o[7:] for o in opts if o.startswith('subset=')), '')
R, T, pos, uni, num = load(coarse=coarse); T = pd.read_csv(W + 'data/trait_organ.tsv', sep='\t', index_col=0)
MONO = {'Acorales', 'Alismatales', 'Petrosaviales', 'Dioscoreales', 'Pandanales', 'Liliales', 'Asparagales', 'Arecales', 'Poales', 'Commelinales', 'Zingiberales'}
single = subset.startswith('single:') or subset == 'wfo'
if subset == 'wfo': R = R[R.flora == 'wfo']
elif single: R = R[R.flora == subset[7:]]
else: R = R[R.indep]
if subset == 'monocot': R = R[R.order.isin(MONO)]
if subset == 'nonmonocot': R = R[~R.order.isin(MONO)]
if subset in ('woody', 'herb'):
    P = pd.read_parquet('/mnt/data2/leechuck/paper-g/f/climlink/data/pool.parquet').drop_duplicates('taxon').set_index('taxon').wc_woody; wv = R.species.map(P)
    R = R[(wv >= 0.5) if subset == 'woody' else (wv < 0.5)]
if subset == 'twoflora': n2 = R.groupby('species').grp.nunique(); R = R[R.species.isin(n2[n2 >= 2].index)]
R = R.reset_index(drop=True)
for c in ('species', 'genus', 'family', 'order', 'flora', 'grp'): R[c + '_c'] = pd.factorize(R[c])[0]
if single: R['grp_c'] = np.arange(len(R))      # within one flora every pair of records counts (no noise ceiling possible)
posn = -np.ones(R.r.max() + 1, int); posn[R.r.values] = np.arange(len(R)); fams = pd.factorize(R.family)[1]; nfa = len(fams)
trees = pickle.load(open(W + 'data/trees.pkl', 'rb')); gz, sb = trees['zuntini'], trees['gbmb']
gtip = R.genus.map(gz.tipindex).fillna(-1).astype(int).values; stip = R.species.map(sb.tipindex).fillna(-1).astype(int).values
def node_status(tr, lab_of_tip):
    """1 if all tips under the node carry the same label"""
    c = pd.factorize(pd.Series(lab_of_tip))[0]; lo = np.full(tr.n, 10 ** 9); hi = np.full(tr.n, -1); lo[tr.tip] = c; hi[tr.tip] = c
    for i in range(tr.n - 1, 0, -1): p = tr.parent[i]; lo[p] = min(lo[p], lo[i]); hi[p] = max(hi[p], hi[i])
    return lo == hi
g2f = R.drop_duplicates('genus').set_index('genus').family; s2g = R.drop_duplicates('species').set_index('species')
gz_in = node_status(gz, [g2f.get(t, t) for t in gz.tipnames]); sb_fam = node_status(sb, [s2g.family.get(t, t) for t in sb.tipnames]); sb_gen = node_status(sb, [s2g.genus.get(t, t) for t in sb.tipnames])
ZB = [(0, 15), (15, 30), (30, 50), (50, 80), (80, 110), (110, 400)]; SB_ = [(0, 2), (2, 5), (5, 10), (10, 20), (20, 40), (40, 80), (80, 400)]
rows = []; Fs = []; names = []
for t in T.index:
    r, y = trait_values(t, T, pos, uni, num, coarse); p = posn[r[r < len(posn)]]; y = y[r < len(posn)][p >= 0]; p = p[p >= 0]
    if len(p) < 500: continue
    isbin = t.startswith('bin:'); freq = y.mean() if isbin else np.nan
    if isbin and (y.sum() < 100 or freq > 0.995): continue
    z, keep = standardise(y, R.flora_c.values[p], within=within and not single); p = p[keep]
    if len(p) < 500 or not np.isfinite(z).all() or z.std() == 0: continue
    F, O, rest = rank_products(z, R.species_c.values[p], R.genus_c.values[p], R.family_c.values[p], R.order_c.values[p], R.grp_c.values[p])
    Ff = np.zeros((nfa, 12)); fc = pd.factorize(R.family.values[p])  # rank_products indexes families by the global code; rows beyond max code are missing
    Ff[:F.shape[0]] = F; rS, rG, rF = rhos(Ff); pS, pG, pF = rhos(Ff, weighted=False)
    okO = O[:, 1] > 0; wO = np.sqrt(O[okO, 1]); rO = (wO * O[okO, 0] / O[okO, 1]).sum() / wO.sum() if okO.any() else np.nan
    d = dict(trait=t, n_rec=len(p), freq=freq, n_floras=len(np.unique(R.flora_c.values[p])), pairs_S=Ff[:, 1].sum() / 2, pairs_G=Ff[:, 5].sum() / 2, pairs_F=Ff[:, 9].sum() / 2, r_S=rS, r_G=rG, r_F=rF, r_O=rO, r_0=rest[0] / max(rest[1], 1),
             pw_S=pS, pw_G=pG, pw_F=pF, n_fam=int((np.bincount(R.family_c.values[p], minlength=nfa) > 0).sum()))
    if not single:
        # genus tree: pairs in different genera, by age of the common ancestor and by whether the node lies inside one family
        m = gtip[p] >= 0; X, N = tree_products(z[m], gtip[p][m], R.grp_c.values[p][m], gz) if m.sum() > 200 else (np.zeros(gz.n), np.zeros(gz.n))
        for lo, hi in ZB:
            a = ~gz.tip & (gz.age > lo) & (gz.age <= hi)
            for nm, s in (('', a), ('_in', a & gz_in), ('_out', a & ~gz_in)): d[f'z{lo}{nm}'], d[f'zn{lo}{nm}'] = wmean(X, N, s)
        d['z_in_all'] = wmean(X, N, ~gz.tip & gz_in)[0]
        # species tree with sequences: no taxonomy needed
        m = stip[p] >= 0
        if m.sum() > 200:
            X, N = tree_products(z[m], stip[p][m], R.grp_c.values[p][m], sb); d['s_same'], d['sn_same'] = wmean(X, N, sb.tip)
            for lo, hi in SB_:
                a = ~sb.tip & (sb.age > lo) & (sb.age <= hi); d[f's{lo}'], d[f'sn{lo}'] = wmean(X, N, a)
            d['s_gen'], d['sn_gen'] = wmean(X, N, ~sb.tip & sb_gen); d['s_fam'], d['sn_fam'] = wmean(X, N, ~sb.tip & sb_fam & ~sb_gen)
            for lo, hi in ((10, 20), (20, 40), (40, 80)):
                a = ~sb.tip & (sb.age > lo) & (sb.age <= hi); d[f's{lo}_in'], d[f'sn{lo}_in'] = wmean(X, N, a & sb_fam & ~sb_gen); d[f's{lo}_out'], d[f'sn{lo}_out'] = wmean(X, N, a & ~sb_fam)
            for lo, hi in ((2, 5), (5, 10), (10, 20)):
                a = ~sb.tip & (sb.age > lo) & (sb.age <= hi); d[f's{lo}_gin'], d[f'sn{lo}_gin'] = wmean(X, N, a & sb_gen); d[f's{lo}_gout'], d[f'sn{lo}_gout'] = wmean(X, N, a & ~sb_gen & sb_fam)
    rows.append(d); Fs.append(Ff.astype('float32')); names.append(t)
    if len(rows) % 100 == 0: print(len(rows), flush=True)
D = pd.DataFrame(rows).set_index('trait').join(T[['kind', 'qtype', 'organ', 'repro', 'entity', 'quality']]); D.to_csv(W + f'out/signal_{tag}.tsv', sep='\t', float_format='%.5g')
np.savez_compressed(W + f'data/F_{tag}.npz', F=np.stack(Fs), traits=np.array(names), families=np.array(fams, dtype=str)); print('traits', len(D), 'records', len(R), 'species', R.species.nunique())
