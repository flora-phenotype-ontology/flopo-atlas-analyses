"""E1-E3: where a species gains and loses in warm years, and which trait classes change it. -> out/e1.tsv, out/e2.tsv, out/e3_scan.tsv"""
import numpy as np, pandas as pd, scipy.sparse as sps, os, sys
from multiprocessing import Pool
rng = np.random.default_rng(21)
G = pd.read_parquet('data/spcellyear.parquet'); i = (G.cy.values + 45).clip(0, 89); j = (G.cx.values + 90).clip(0, 179)
Pr = np.load('/mnt/data2/leechuck/paper-g/e/sens/data/cru2_pre.npy'); G['annP'] = np.nanmean(Pr[12:372].reshape(30, 12, 90, 180), 0).sum(0)[i, j]
def demean(v, F, it=40):
    v = v.astype(float).copy()
    for _ in range(it):
        for f, n, c in F: v -= (np.bincount(f, v, n) / c)[f]
    return v
def FE(d, fes):
    out = []
    for f in fes: x = pd.factorize(d[f])[0]; n = x.max() + 1; out.append((x, n, np.maximum(np.bincount(x, minlength=n), 1)))
    return out
def ols(X, Y, blk):
    XtXi = np.linalg.pinv(X.T @ X); b = XtXi @ (X.T @ Y); u = Y - X @ b; c = pd.factorize(blk)[0]; nc_ = c.max() + 1
    s = np.column_stack([np.bincount(c, X[:, k] * u, nc_) for k in range(X.shape[1])]); V = XtXi @ (s.T @ s) @ XtXi * nc_ / (nc_ - 1); return b, np.sqrt(np.diag(V))
def fit(d, xs, fes, y='y'):
    F = FE(d, fes); return ols(np.column_stack([demean(x, F) for x in xs]), demean(d[y].values, F), d.blk.values)
A_, B_ = ['sc', 'cyr'], ['sc', 'cyr', 'sy']; rows = []; SCAN = len(sys.argv) > 1
# E1
bins = [(-99, -4, 'cell > 4 C warmer than range'), (-4, -2, 'cell 2 to 4 C warmer'), (2, 4, 'cell 2 to 4 C colder'), (4, 99, 'cell > 4 C colder than range')]
for tag, d in () if SCAN else (('all cells', G), ('dry cells (<500 mm)', G[G.annP < 500]), ('other cells', G[G.annP >= 500]), ('NAm', G[G.region == 'NAm']), ('Eur', G[G.region == 'Eur']), ('rest', G[G.region == 'rest'])):
    for nm, F in (('A', A_), ('B', B_)):
        xs = [((d.D.values >= lo) & (d.D.values < hi)) * d.aT.values for lo, hi, _ in bins]; b, se = fit(d, xs, F)
        for (lo, hi, lab), bb, ss in zip(bins, b, se): rows.append(dict(test='E1 ' + tag, model=nm, term=lab, est=bb, lo=bb - 1.96 * ss, hi=bb + 1.96 * ss, z=bb / ss, rows=len(d), n_bin=int(((d.D >= lo) & (d.D < hi)).sum())))
E1 = pd.DataFrame(rows)
if not SCAN: E1.to_csv('out/e1.tsv', sep='\t', index=False, float_format='%.5g'); print(E1.round(4).to_string(), flush=True)
# classes
D0 = '/mnt/data2/leechuck/paper-g/f/climlink/data/'; taxa = pd.read_parquet(D0 + 'taxa.parquet'); cls = pd.read_csv(D0 + 'classes.tsv', sep='\t'); tc = pd.read_parquet(D0 + 'tc.parquet')
tx = pd.read_csv(os.path.expanduser('~/tmp/paper-d/flowering/data/obs-taxa.tsv'), sep='\t'); tx.columns = ['sp', 'taxon']; T = taxa[taxa.n_statements >= 10].merge(tx, on='taxon')
G = G[G.sp.isin(T.sp)].reset_index(drop=True); spu, sidx = np.unique(G.sp.values, return_inverse=True); T = T.set_index('sp').loc[spu]; t2s = pd.Series(np.arange(len(spu)), index=T.t.values)
tc = tc[tc.t.isin(t2s.index)]; X = sps.csc_matrix((np.ones(len(tc), bool), (t2s.reindex(tc.t).values, tc.k.values)), shape=(len(spu), len(cls))); obits = T.obits.values.astype('int64'); k_of = pd.Series(cls.k.values, index=cls.c.values)
print('described rows', len(G), 'species', len(spu), flush=True)
def members(ks):
    has = np.zeros(len(spu), bool); ob = 0
    for k in ks: has[X.indices[X.indptr[k]:X.indptr[k + 1]]] = True; ob |= int(cls.obits.iloc[k])
    return has, has | ((obits & ob) != 0)
def contrast(d, has_s, sel_s, fes, three=False, aT=None):
    m = sel_s[sidx[d.index.values]] if False else sel_s[d.s.values]; d = d[m]; h = has_s[d.s.values].astype(float); a = d.aT.values if aT is None else aT[m]
    if h.sum() < 1 or (1 - h).sum() < 1: return None
    xs = [d.D.values * a, h * a] + ([h * d.D.values * a] if three else []); b, se = fit(d, xs, fes); return b, se, len(d), int(d.s[h > 0].nunique()), int(d.s[h == 0].nunique())
G['s'] = sidx
named = [('woody axes', ['FLOPO:0900039'], 1), ('succulent', ['FLOPO:0989008', 'FLOPO:0989015', 'FLOPO:0989077'], 1), ('storage organs (bulb, tuber, corm, rhizome)', ['FLOPO:0002255', 'FLOPO:0000341', 'FLOPO:0002487', 'FLOPO:0000194'], 1),
         ('coriaceous leaves', ['FLOPO:0989004', 'FLOPO:0980848', 'FLOPO:0992702'], 1), ('hairy leaves', ['FLOPO:0002367', 'FLOPO:0989175', 'FLOPO:0003160'], 1), ('thorns', ['FLOPO:0001761'], 1), ('annual', ['FLOPO:0980071'], -1)]
rows = []; W = G[G.D < -2]
for lab, cs, sign in ([] if SCAN else named):
    has, sel = members([int(k_of[c]) for c in cs])
    for tag, d in (('warm edge (D < -2)', W), ('warm edge NAm', W[W.region == 'NAm']), ('warm edge Eur', W[W.region == 'Eur']), ('warm edge rest', W[W.region == 'rest']), ('cold edge (D > 2)', G[G.D > 2]), ('all rows', G)):
        r = contrast(d, has, sel, A_)
        if r is None: continue
        b, se, n, nh, nr = r; rows.append(dict(contrast=lab, predicted=sign, rows_set=tag, est=b[1], lo=b[1] - 1.96 * se[1], hi=b[1] + 1.96 * se[1], z=b[1] / se[1], rows=n, species_with=nh, species_without=nr))
E2 = pd.DataFrame(rows)
if not SCAN: E2.to_csv('out/e2.tsv', sep='\t', index=False, float_format='%.5g'); print(E2.round(4).to_string(), flush=True)
# E3 scan
S = pd.read_csv('/mnt/data2/leechuck/paper-g/f/climlink/out/climate_scan.tsv', sep='\t'); S['k'] = k_of.reindex(S.cls).values
def one(arg):
    k, variant = arg; has, sel = members([k]); out = {}
    nh = has.sum(); nr = (sel & ~has).sum()
    if nh < 40 or nr < 40: return None
    for tag, d, F, aT in VAR[variant]:
        r = contrast(d, has, sel, F, three=True, aT=aT)
        if r is None: continue
        b, se, n, a1, a2 = r; out.update({f'b_{tag}': b[1], f'se_{tag}': se[1], f'b3_{tag}': b[2], f'se3_{tag}': se[2]}); out['with'] = a1; out['without'] = a2
    out['k'] = k; return out
def shuf():
    V = G[['cell', 'year', 'aT']].drop_duplicates(['cell', 'year']).copy(); V['aTs'] = V.groupby('cell').aT.transform(lambda s: rng.permutation(s.values)); return V.set_index(['cell', 'year']).aTs.reindex(pd.MultiIndex.from_frame(G[['cell', 'year']])).values
VAR = {'main': [('A', G, A_, None), ('B', G, B_, None), ('NAm', G[G.region == 'NAm'], A_, None), ('Eur', G[G.region == 'Eur'], A_, None), ('rest', G[G.region == 'rest'], A_, None)]}
for q in range(3): VAR[f'shuf{q}'] = [('A', G, A_, shuf())]
if __name__ == '__main__' and SCAN:
    for variant in VAR:
        with Pool(6) as p: res = [r for r in p.map(one, [(int(k), variant) for k in S.k.values], chunksize=8) if r]
        R = pd.DataFrame(res).merge(S[['k', 'cls', 'label', 'bT']], on='k'); R.to_csv(f'out/e3_scan_{variant}.tsv', sep='\t', index=False, float_format='%.5g'); print(variant, len(R), flush=True)
