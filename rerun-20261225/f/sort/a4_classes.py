"""Y4: class by class, response of the share of photographed described plants with the class to the weather of the past 12 months,
against the among-species slope of the class on range climate (climlink climate_scan.tsv). -> out/y_classes.tsv, out/y4.txt"""
import numpy as np, pandas as pd, scipy.sparse as sps, os
rng = np.random.default_rng(3)
D = '/mnt/data2/leechuck/paper-g/f/climlink/data/'
taxa = pd.read_parquet(D + 'taxa.parquet'); cls = pd.read_csv(D + 'classes.tsv', sep='\t'); tc = pd.read_parquet(D + 'tc.parquet')
M = pd.read_parquet(D + 'pool.parquet').drop_duplicates('taxon'); S = taxa.merge(M, on='taxon', how='inner')
S = S[(S.n_statements >= 10) & S.mat.notna() & S.logmap.notna() & S.family.notna()].reset_index(drop=True); S['s'] = np.arange(len(S)); nS = len(S)
t2s = pd.Series(S.s.values, index=S.t.values); tc = tc[tc.t.isin(t2s.index)].copy(); tc['s'] = t2s.reindex(tc.t).values
X = sps.csc_matrix((np.ones(len(tc), np.float32), (tc.s.values, tc.k.values)), shape=(nS, len(cls))).tocsc(); obits = S.obits.values.astype('int64')
A = pd.read_csv('/mnt/data2/leechuck/paper-g/f/climlink/out/climate_scan.tsv', sep='\t'); k_of = pd.Series(cls.k.values, index=cls.c.values); A['k'] = k_of.reindex(A.cls).values
tx = pd.read_csv(os.path.expanduser('~/tmp/paper-d/flowering/data/obs-taxa.tsv'), sep='\t'); tx.columns = ['sp', 'taxon']; sp2s = tx.merge(S[['taxon', 's']], on='taxon').set_index('sp').s
C = pd.read_parquet('data/counts.parquet'); C = C[C.sp.isin(sp2s.index)]; U = pd.read_parquet('data/units.parquet'); K = ['cy', 'cx', 'year', 'm']
U['u'] = np.arange(len(U)); C = C.merge(U[K + ['u']], on=K); N = sps.csr_matrix((C.n.values.astype('float32'), (C.u.values, sp2s.reindex(C.sp).values)), shape=(len(U), nS))
print('units', len(U), 'species with observations', (np.asarray(N.sum(0)).ravel() > 0).sum(), 'classes', len(A), flush=True)
g = pd.factorize(U.cm)[0]; yd = pd.get_dummies(U.year, drop_first=True).values.astype(float); blk = pd.factorize(U.blk)[0]
base = np.column_stack([U.aT.values, U.aP.values, U.logn.values, U['where'].values, yd])
def fit(y, ok):
    gg = pd.factorize(g[ok])[0]; ng = gg.max() + 1; cnt = np.bincount(gg, minlength=ng); keep = cnt[gg] >= 5
    if keep.sum() < 2000: return None
    idx = np.flatnonzero(ok)[keep]; gg = pd.factorize(g[idx])[0]; ng = gg.max() + 1; cnt = np.bincount(gg, minlength=ng); dm = lambda v: v - (np.bincount(gg, v, ng) / cnt)[gg]
    Xd = np.column_stack([dm(base[idx, j]) for j in range(base.shape[1])]); Y = dm(y[idx]); XtXi = np.linalg.pinv(Xd.T @ Xd); b = XtXi @ (Xd.T @ Y); u = Y - Xd @ b
    c = pd.factorize(blk[idx])[0]; nc_ = c.max() + 1; s = np.column_stack([np.bincount(c, Xd[:, j] * u, nc_) for j in range(2)]); V = XtXi[:2] @ 0 if False else None
    s = np.column_stack([np.bincount(c, Xd[:, j] * u, nc_) for j in range(Xd.shape[1])]); V = XtXi @ (s.T @ s) @ XtXi * nc_ / (nc_ - 1)
    return b[0], np.sqrt(V[0, 0]), b[1], np.sqrt(V[1, 1]), len(idx)
rows = []
for r in A.itertuples():
    k = int(r.k); c = cls.iloc[k]; has = np.zeros(nS, 'float32'); has[X.indices[X.indptr[k]:X.indptr[k + 1]]] = 1; sel = ((has > 0) | ((obits & int(c.obits)) != 0)).astype('float32')
    num = N @ has; den = N @ sel; ok = den >= 30; y = np.where(ok, num / np.maximum(den, 1), np.nan); f = fit(y, ok)
    if f is None: continue
    rows.append(dict(cls=r.cls, label=r.label, share_photo=np.nanmean(y), bT=f[0], seT=f[1], bP=f[2], seP=f[3], units=f[4], A_T=r.bT, A_seT=r.seT, A_P=r.bP, A_seP=r.seP, n_has=r.n_has))
    if len(rows) % 500 == 0: print(len(rows), flush=True)
R = pd.DataFrame(rows); R.to_csv('out/y_classes.tsv', sep='\t', index=False, float_format='%.5g')
out = []
def corr(a, b, tag):
    r = np.corrcoef(a, b)[0, 1]; bs = [np.corrcoef(a[i], b[i])[0, 1] for i in (rng.integers(0, len(a), len(a)) for _ in range(2000))]; from scipy import stats
    out.append(f'{tag}: classes {len(a)}, r {r:.3f} ({np.percentile(bs, 2.5):.3f} to {np.percentile(bs, 97.5):.3f}), Spearman {stats.spearmanr(a, b)[0]:.3f}, same sign {np.mean(np.sign(a) == np.sign(b)):.3f}')
for v in ('T', 'P'):
    a, b = R['A_' + v].values, R['b' + v].values; corr(a, b, f'{v} all classes'); za = np.abs(R['A_' + v] / R['A_se' + v]).values; zb = np.abs(R['b' + v] / R['se' + v]).values
    corr(a[za > 3], b[za > 3], f'{v} classes with among-species |z| > 3'); corr(a[(za > 3) & (zb > 2)], b[(za > 3) & (zb > 2)], f'{v} both clear (|z_A| > 3, |z_b| > 2)')
    corr((R['A_' + v] / R['A_se' + v]).values, (R['b' + v] / R['se' + v]).values, f'{v} z against z')
    from statsmodels.stats.multitest import multipletests; from scipy import stats
    q = multipletests(2 * stats.norm.sf(zb), method='fdr_bh')[1]; out.append(f'{v}: classes responding to the year (BH 5%) {int((q < .05).sum())} of {len(R)}')
open('out/y4.txt', 'w').write('\n'.join(out) + '\n'); print('\n'.join(out))
