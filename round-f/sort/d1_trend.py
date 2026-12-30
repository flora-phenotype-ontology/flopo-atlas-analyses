"""T1: trend part and year-to-year part of the temperature anomaly. -> out/t1.tsv"""
import numpy as np, pandas as pd
U = pd.read_parquet('data/units.parquet').dropna(subset=['aT']).reset_index(drop=True)
def tr(g):
    x = g.year + g.m / 12; return pd.Series(np.polyval(np.polyfit(x, g.aT, 1), x) - g.aT.mean() if g.year.nunique() >= 5 else np.nan, index=g.index)
U['trend'] = U.groupby('cell', group_keys=False)[['year', 'm', 'aT']].apply(tr); U = U.dropna(subset=['trend']).reset_index(drop=True); U['rest'] = U.aT - U.trend
def demean(v, F, w, it=60):
    v = v.astype(float).copy()
    for _ in range(it):
        for f in F: n = f.max() + 1; v -= (np.bincount(f, v * w, n) / np.bincount(f, w, n))[f]
    return v
F = [pd.factorize(U.cm)[0], pd.factorize(U.year)[0]]; w = np.sqrt(U.n.values).clip(max=30.0); rows = []
X = np.column_stack([demean(U[c].values, F, w) for c in ('trend', 'rest')]); c = pd.factorize(U.blk)[0]; nc = c.max() + 1
print('units', len(U), 'cells', U.cell.nunique(), 'sd trend part', U.trend.std().round(3), 'sd rest', U.rest.std().round(3), 'sd within', X.std(0).round(3))
for y in ('mat', 'fti', 'fti_res', 'fri'):
    Y = demean(U[y].values, F, w); Xw = X * w[:, None]; A = np.linalg.inv(Xw.T @ X); b = A @ (Xw.T @ Y); u = Y - X @ b
    s = np.column_stack([np.bincount(c, X[:, k] * w * u, nc) for k in range(2)]); se = np.sqrt(np.diag(A @ (s.T @ s) @ A))
    for nm, bb, ss in zip(('trend part', 'year-to-year part'), b, se): rows.append(dict(index=y, term=nm, est=bb, lo=bb - 1.96 * ss, hi=bb + 1.96 * ss, z=bb / ss))
R = pd.DataFrame(rows); R.to_csv('out/t1.tsv', sep='\t', index=False, float_format='%.5g'); print(R.round(4).to_string(index=False))
