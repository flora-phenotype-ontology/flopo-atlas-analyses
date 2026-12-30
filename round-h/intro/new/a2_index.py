"""Form rain index (FRI) with the folds and rule of the form temperature index (climlink s2_climate.py, S4); FTI rebuilt as a check.
-> data/index.parquet (taxon, family, genus, mat, logmap, fti_old, fti, fri)"""
import numpy as np, pandas as pd, scipy.sparse as sps
D = '/mnt/data2/leechuck/paper-g/f/climlink/data/'
taxa = pd.read_parquet(D + 'taxa.parquet'); cls = pd.read_csv(D + 'classes.tsv', sep='\t'); tc = pd.read_parquet(D + 'tc.parquet')
M = pd.read_parquet('/mnt/data1/leechuck/paper-f/climlink/data/pool.parquet').drop_duplicates('taxon'); S = taxa.merge(M, on='taxon', how='inner')
S = S[(S.n_statements >= 10) & S.mat.notna() & S.logmap.notna() & S.family.notna()].reset_index(drop=True); S['s'] = np.arange(len(S)); nS = len(S)
t2s = pd.Series(S.s.values, index=S.t.values); tc = tc[tc.t.isin(t2s.index)].copy(); tc['s'] = t2s.reindex(tc.t).values
X = sps.csc_matrix((np.ones(len(tc), np.float32), (tc.s.values, tc.k.values)), shape=(nS, len(cls))); nk = np.asarray(X.sum(0)).ravel()
fam = pd.factorize(S.family)[0]
keep = np.flatnonzero((nk >= 200) & (nk <= 0.9 * nS)); Xk = X[:, keep].tocsr().astype('float64'); fams = np.unique(fam); rng = np.random.default_rng(5); fold_of_f = rng.integers(0, 10, fams.max() + 1); fold = fold_of_f[fam]
def ridge(Xa, y, alpha):
    n = Xa.shape[0]; mu = np.asarray(Xa.mean(0)).ravel(); ym = y.mean(); G = (Xa.T @ Xa).toarray() - n * np.outer(mu, mu); b = np.linalg.solve(G + alpha * np.eye(len(mu)), Xa.T @ (y - ym)); return b, ym - mu @ b
def build(y):
    out = np.zeros(nS)
    for f in range(10):
        tr = fold != f; inner = (fold[tr] == (f + 1) % 10); Xt = Xk[tr]; yt = y[tr]; sc = {}
        for a in (10., 100., 1000.):
            b, c = ridge(Xt[~inner], yt[~inner], a); sc[a] = np.corrcoef(Xt[inner] @ b + c, yt[inner])[0, 1]
        a = max(sc, key=sc.get); b, c = ridge(Xt, yt, a); out[~tr] = Xk[~tr] @ b + c; print(f, a, round(sc[a], 3), flush=True)
    return out
S['fti'] = build(S.mat.values); S['fri'] = build(S.logmap.values)
old = pd.read_parquet('/mnt/data1/leechuck/paper-f/climlink/out/fti.parquet').set_index('taxon').fti; S['fti_old'] = old.reindex(S.taxon).values
fm = lambda v: v - pd.Series(v).groupby(fam).transform('mean').values
print('species', nS, 'classes', len(keep), 'fti new vs old r', np.corrcoef(S.fti, S.fti_old.fillna(S.fti))[0, 1])
for nm, tg in (('fti', 'mat'), ('fri', 'logmap')): print(nm, 'r', round(np.corrcoef(S[nm], S[tg])[0, 1], 3), 'within family', round(np.corrcoef(fm(S[nm].values), fm(S[tg].values))[0, 1], 3))
S[['taxon', 'family', 'genus', 'mat', 'logmap', 'fti_old', 'fti', 'fri', 'wc_woody', 'wc_annual']].to_parquet('data/index.parquet', index=False)
