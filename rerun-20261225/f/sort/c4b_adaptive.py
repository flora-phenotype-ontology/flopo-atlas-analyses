"""S1b, tail of the permutation test: classes with p < 0.05 at 300 permutations get 100,000 permutations within families; false discovery rate from the empirical p of all classes,
for the observed slopes and for the three runs with years permuted. -> out/s1b_adaptive.tsv"""
import os, numpy as np, pandas as pd
from multiprocessing import Pool
from statsmodels.stats.multitest import multipletests
B = pd.read_parquet('out/s1_slopes.parquet'); D0 = '/mnt/data2/leechuck/paper-g/f/climlink/data/'; taxa = pd.read_parquet(D0 + 'taxa.parquet'); cls = pd.read_csv(D0 + 'classes.tsv', sep='\t'); tc = pd.read_parquet(D0 + 'tc.parquet')
tx = pd.read_csv(os.path.expanduser('~/tmp/paper-d/flowering/data/obs-taxa.tsv'), sep='\t'); tx.columns = ['sp', 'taxon']; T = taxa[taxa.n_statements >= 10].merge(tx, on='taxon').drop_duplicates('sp').set_index('sp').loc[B.sp]
R = pd.read_csv('out/s1b_scan.tsv', sep='\t'); N = 100_000; COL = {'b': 'w', 'bs0': 'ws0', 'bs1': 'ws1', 'bs2': 'ws2'}; tt = T.t.values; ob = T.obits.values.astype('int64'); fam = B.family.values
def one(t):
    k, col, b0 = t; has = np.isin(tt, tc.t.values[tc.k.values == k]); y, w = B[col].values, np.nan_to_num(B[COL[col]].values)
    sel = (has | ((ob & int(cls.obits.iloc[k])) != 0)) & np.isfinite(y) & (w > 0); rng = np.random.default_rng([k, list(COL).index(col), 25122026]); num, den = np.zeros(N + 1), np.zeros(N + 1)
    f = pd.factorize(fam[sel])[0]; ys, ws, hs = y[sel], w[sel], has[sel].astype(np.float32)
    for g in range(f.max() + 1):
        q = f == g; h = hs[q]
        if h.min() == h.max(): continue
        wg = ws[q]; v = wg * (ys[q] - np.average(ys[q], weights=wg))
        for s in range(0, N + 1, 4096):
            n = min(4096, N + 1 - s); m = rng.permuted(np.broadcast_to(h, (n, len(h))), axis=1)
            if s == 0: m[0] = h
            wt = m @ wg; num[s:s + n] += m @ v; den[s:s + n] += wt * (1 - wt / wg.sum())
    b = num / np.maximum(den, 1e-12); assert abs(b[0] - b0) < 1e-4 * max(1, abs(b0)), (k, col, b[0], b0)
    return k, col, (1 + int((np.abs(b[1:]) >= abs(b[0]) - 1e-12).sum())) / (N + 1)
if __name__ == '__main__':
    jobs = [(int(r.k), c, getattr(r, c)) for c in COL for r in R[R['p_' + c] < 0.05].itertuples()]; print('tail tests', len(jobs), flush=True)
    with Pool(8) as p: res = p.map(one, jobs, chunksize=2)
    for c in COL:
        new = {k: v for k, cc, v in res if cc == c}; R['pa_' + c] = [new.get(k, v) for k, v in zip(R.k, R['p_' + c])]; ok = R['pa_' + c].notna() & R[c].notna(); d = np.zeros(len(R), bool); d[ok] = multipletests(R['pa_' + c][ok], 0.05, 'fdr_bh')[0]; R['disc_' + c] = d
        print(c, 'classes', int(ok.sum()), 'selected at 5%', int(d.sum()), 'smallest p', R['pa_' + c].min())
    same = sum((np.sign(R['b_' + g]) == np.sign(R.b)).astype(int) for g in ('NAm', 'Eur', 'rest')); R['regions_same_sign'] = same
    print(R.sort_values('pa_b')[['label', 'b', 'z', 'pa_b', 'disc_b', 'regions_same_sign', 'n_with', 'families_mixed']].head(15).to_string(index=False)); R.to_csv('out/s1b_adaptive.tsv', sep='\t', index=False, float_format='%.6g')
