"""S1b: within-family class contrast of the species slopes, null by permuting the class within families. -> out/s1b_scan.tsv"""
import numpy as np, pandas as pd, scipy.sparse as sps, os, sys
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests
from multiprocessing import Pool
B = pd.read_parquet('out/s1_slopes.parquet'); D0 = '/mnt/data2/leechuck/paper-g/f/climlink/data/'; taxa = pd.read_parquet(D0 + 'taxa.parquet'); cls = pd.read_csv(D0 + 'classes.tsv', sep='\t'); tc = pd.read_parquet(D0 + 'tc.parquet')
tx = pd.read_csv(os.path.expanduser('~/tmp/paper-d/flowering/data/obs-taxa.tsv'), sep='\t'); tx.columns = ['sp', 'taxon']; T = taxa[taxa.n_statements >= 10].merge(tx, on='taxon').drop_duplicates('sp').set_index('sp')
t2i = pd.Series(np.arange(len(B)), index=T.t.reindex(B.sp).values); tcd = tc[tc.t.isin(t2i.index)]; X = sps.csc_matrix((np.ones(len(tcd), bool), (t2i.reindex(tcd.t).values, tcd.k.values)), shape=(len(B), len(cls)))
ob = T.obits.reindex(B.sp).values.astype('int64'); fam = pd.factorize(B.family)[0]
S = pd.read_csv(D0 + '../out/climate_scan.tsv', sep='\t'); k_of = pd.Series(cls.k.values, index=cls.c.values); S['k'] = k_of.reindex(S.cls).values
COLS = [('b', 'w'), ('b_NAm', 'w_NAm'), ('b_Eur', 'w_Eur'), ('b_rest', 'w_rest'), ('bs0', 'ws0'), ('bs1', 'ws1'), ('bs2', 'ws2')]
def one(k):
    rng = np.random.default_rng(1000 + k); has = np.zeros(len(B), bool); has[X.indices[X.indptr[k]:X.indptr[k + 1]]] = True; sel = has | ((ob & int(cls.obits.iloc[k])) != 0)
    if has.sum() < 40 or (sel & ~has).sum() < 40: return None
    f = pd.factorize(fam[sel])[0]; nf = f.max() + 1; h = has[sel].astype(float); o = np.argsort(f, kind='stable'); hs = h[o]; out = dict(k=k, n_with=int(has.sum()), n_without=int((sel & ~has).sum()))
    # families with both states
    mix = np.bincount(f, h, nf); cnt = np.bincount(f, minlength=nf); inf = (mix > 0) & (mix < cnt); out['families_mixed'] = int(inf.sum()); out['with_in_mixed'] = int(mix[inf].sum())
    if inf.sum() < 3: return None
    H = np.empty((301, len(h))); H[0] = h
    for q in range(1, 301): H[q, np.lexsort((rng.random(len(h)), f))] = hs
    for b, w in COLS:
        y = B[b].values[sel]; ww = np.nan_to_num(B[w].values[sel]); ok = np.isfinite(y) & (ww > 0); y = np.where(ok, y, 0); ww = np.where(ok, ww, 0)
        sw = np.maximum(np.bincount(f, ww, nf), 1e-12); yc = y - (np.bincount(f, ww * y, nf) / sw)[f]
        num = (H * (ww * yc)).sum(1); hm = np.stack([np.bincount(f, ww * H[q], nf) for q in range(0, 301, 1)]) / sw; sxx = (H * H * ww).sum(1) - (hm * hm * sw).sum(1)
        est = num / np.maximum(sxx, 1e-12); out[b] = est[0]; out['sd_' + b] = est[1:].std(); out['p_' + b] = (1 + (np.abs(est[1:]) >= abs(est[0])).sum()) / 301
    return out
if __name__ == '__main__':
    with Pool(6) as p: res = [r for r in p.map(one, [int(k) for k in S.k.values], chunksize=8) if r]
    R = pd.DataFrame(res).merge(S[['k', 'cls', 'label', 'bT']], on='k')
    def disc(b):
        z = (R[b] / R['sd_' + b]).values; p = 2 * norm.sf(abs(z)); ok = np.isfinite(p); d = np.zeros(len(R), bool); d[ok] = multipletests(p[ok], 0.05, 'fdr_bh')[0]; return z, d
    R['z'], R['disc'] = disc('b'); same = sum((np.sign(R['b_' + g]) == np.sign(R.b)).astype(int) for g in ('NAm', 'Eur', 'rest')); R['confirmed'] = R.disc & (same >= 2)
    print('classes', len(R), 'discoveries', R.disc.sum(), 'confirmed', R.confirmed.sum(), 'sd z', np.nanstd(R.z).round(2), 'share perm p<0.05', (R.p_b < 0.05).mean().round(3))
    print('permuted years: discoveries', [int(disc(f'bs{q}')[1].sum()) for q in range(3)], 'sd z', [np.nanstd(R[f'bs{q}'] / R[f'sd_bs{q}']).round(2) for q in range(3)], 'share p<0.05', [(R[f'p_bs{q}'] < 0.05).mean().round(3) for q in range(3)])
    R.to_csv('out/s1b_scan.tsv', sep='\t', index=False, float_format='%.5g'); pd.set_option('display.width', 250)
    print(R[R.disc].assign(az=R.z.abs()).sort_values('az', ascending=False)[['label', 'b', 'z', 'p_b', 'b_NAm', 'b_Eur', 'b_rest', 'n_with', 'families_mixed', 'confirmed', 'bT']].head(70).round(3).to_string(index=False))
