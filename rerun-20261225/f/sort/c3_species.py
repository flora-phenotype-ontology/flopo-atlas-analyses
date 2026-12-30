"""S1: class scan with the species as the unit. -> out/s1_slopes.parquet, out/s1_scan.tsv"""
import numpy as np, pandas as pd, scipy.sparse as sps, os
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests
rng = np.random.default_rng(5)
G = pd.read_parquet('data/spcellyear.parquet')
D0 = '/mnt/data2/leechuck/paper-g/f/climlink/data/'; taxa = pd.read_parquet(D0 + 'taxa.parquet'); cls = pd.read_csv(D0 + 'classes.tsv', sep='\t'); tc = pd.read_parquet(D0 + 'tc.parquet')
tx = pd.read_csv(os.path.expanduser('~/tmp/paper-d/flowering/data/obs-taxa.tsv'), sep='\t'); tx.columns = ['sp', 'taxon']
P = pd.read_parquet(D0 + 'pool.parquet').drop_duplicates('taxon').merge(tx, on='taxon').drop_duplicates('sp').set_index('sp')
def demean(v, F, it=40):
    v = v.astype(float).copy()
    for _ in range(it):
        for f in F: n = f.max() + 1; v -= (np.bincount(f, v, n) / np.maximum(np.bincount(f, minlength=n), 1))[f]
    return v
def slopes(d, a):
    F = [pd.factorize(d.sc)[0], pd.factorize(d.cyr)[0]]; y = demean(d.y.values, F); da = demean(d.D.values * a, F); y = y - da * (da @ y) / (da @ da)
    ac = a - (np.bincount(F[0], a) / np.bincount(F[0]))[F[0]]; s, si = np.unique(d.sp.values, return_inverse=True); w = np.bincount(si, ac * ac); return pd.DataFrame({'sp': s, 'beta': np.bincount(si, ac * y) / np.maximum(w, 1e-9), 'w': w})
B = slopes(G, G.aT.values).rename(columns={'beta': 'b', 'w': 'w'})
for r in ('NAm', 'Eur', 'rest'):
    d = G[G.region == r]; B = B.merge(slopes(d, d.aT.values).rename(columns={'beta': 'b_' + r, 'w': 'w_' + r}), on='sp', how='left')
V = G[['cell', 'year', 'aT']].drop_duplicates(['cell', 'year']); key = pd.MultiIndex.from_frame(G[['cell', 'year']])
for q in range(3):
    Vq = V.copy(); Vq['a'] = Vq.groupby('cell').aT.transform(lambda s: rng.permutation(s.values)); B = B.merge(slopes(G, Vq.set_index(['cell', 'year']).a.reindex(key).values).rename(columns={'beta': f'bs{q}', 'w': f'ws{q}'}), on='sp')
B['family'] = P.family.reindex(B.sp).values; B['mat'] = P.mat.reindex(B.sp).values
T = taxa[taxa.n_statements >= 10].merge(tx, on='taxon').drop_duplicates('sp').set_index('sp'); B = B[B.sp.isin(T.index) & B.family.notna() & (B.w > 0)].reset_index(drop=True); B.to_parquet('out/s1_slopes.parquet', index=False)
print('species', len(B), 'weighted mean slope', np.average(B.b, weights=B.w).round(4), 'weighted sd', np.sqrt(np.average((B.b - np.average(B.b, weights=B.w)) ** 2, weights=B.w)).round(3), flush=True)
t2i = pd.Series(np.arange(len(B)), index=T.t.reindex(B.sp).values); tcd = tc[tc.t.isin(t2i.index)]; X = sps.csc_matrix((np.ones(len(tcd), bool), (t2i.reindex(tcd.t).values, tcd.k.values)), shape=(len(B), len(cls)))
ob = T.obits.reindex(B.sp).values.astype('int64'); fam = pd.factorize(B.family)[0]; nf = fam.max() + 1
def wreg(y, w, h, f, fe=False):
    ok = np.isfinite(y) & (w > 0); y, w, h, f = y[ok], w[ok], h[ok], f[ok]
    if h.sum() < 10 or (1 - h).sum() < 10: return np.nan, np.nan
    if fe:
        sw = np.bincount(f, w, nf); y = y - (np.bincount(f, w * y, nf) / np.maximum(sw, 1e-12))[f]; x = h - (np.bincount(f, w * h, nf) / np.maximum(sw, 1e-12))[f]
    else: y = y - np.average(y, weights=w); x = h - np.average(h, weights=w)
    sxx = (w * x * x).sum()
    if sxx <= 0: return np.nan, np.nan
    b = (w * x * y).sum() / sxx; u = y - b * x; g = np.bincount(f, w * x * u, nf); return b, np.sqrt((g ** 2).sum()) / sxx
S = pd.read_csv(D0 + '../out/climate_scan.tsv', sep='\t'); k_of = pd.Series(cls.k.values, index=cls.c.values); S['k'] = k_of.reindex(S.cls).values; rows = []
for k, c, lab, bT in zip(S.k, S.cls, S.label, S.bT):
    k = int(k); has = np.zeros(len(B), bool); has[X.indices[X.indptr[k]:X.indptr[k + 1]]] = True; sel = has | ((ob & int(cls.obits.iloc[k])) != 0)
    if has.sum() < 40 or (sel & ~has).sum() < 40: continue
    d = B[sel]; h = has[sel].astype(float); f = fam[sel]; r = dict(cls=c, label=lab, bT=bT, n_with=int(has.sum()), n_without=int((sel & ~has).sum()))
    r['b'], r['se'] = wreg(d.b.values, d.w.values, h, f); r['b_fam'], r['se_fam'] = wreg(d.b.values, d.w.values, h, f, fe=True)
    for g in ('NAm', 'Eur', 'rest'): r['b_' + g], r['se_' + g] = wreg(d['b_' + g].values, d['w_' + g].fillna(0).values, h, f)
    for q in range(3): r[f'bs{q}'], r[f'ses{q}'] = wreg(d[f'bs{q}'].values, d[f'ws{q}'].values, h, f)
    for q in range(5): r[f'bp{q}'], r[f'sep{q}'] = wreg(d.b.values, d.w.values, rng.permutation(h), f)
    rows.append(r)
R = pd.DataFrame(rows)
def disc(b, se):
    z = (R[b] / R[se]).values; p = 2 * norm.sf(abs(z)); ok = np.isfinite(p); d = np.zeros(len(R), bool); d[ok] = multipletests(p[ok], 0.05, 'fdr_bh')[0]; return z, d
R['z'], R['disc'] = disc('b', 'se'); R['z_fam'] = R.b_fam / R.se_fam; same = sum((np.sign(R['b_' + g]) == np.sign(R.b)).astype(int) for g in ('NAm', 'Eur', 'rest'))
R['confirmed'] = R.disc & (np.sign(R.z_fam) == np.sign(R.z)) & (R.z_fam.abs() > 1.96) & (same >= 2)
print('classes', len(R), 'discoveries', R.disc.sum(), 'confirmed', R.confirmed.sum(), 'sd z', np.nanstd(R.z).round(2), 'sd z within family', np.nanstd(R.z_fam).round(2))
print('permuted years: discoveries', [int(disc(f'bs{q}', f'ses{q}')[1].sum()) for q in range(3)], 'sd z', [np.nanstd(R[f'bs{q}'] / R[f'ses{q}']).round(2) for q in range(3)])
print('permuted labels: discoveries', [int(disc(f'bp{q}', f'sep{q}')[1].sum()) for q in range(5)], 'sd z', [np.nanstd(R[f'bp{q}'] / R[f'sep{q}']).round(2) for q in range(5)])
R.to_csv('out/s1_scan.tsv', sep='\t', index=False, float_format='%.5g'); pd.set_option('display.width', 250)
print(R[R.confirmed].assign(az=R.z.abs()).sort_values('az', ascending=False)[['label', 'b', 'z', 'z_fam', 'b_NAm', 'b_Eur', 'b_rest', 'n_with', 'bT']].head(60).round(3).to_string(index=False))
