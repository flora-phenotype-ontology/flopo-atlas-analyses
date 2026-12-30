"""Shared helpers for agent `community`. Units of round E (read-only), cell-year temperature, fixed-effects OLS with clustered errors."""
import numpy as np, pandas as pd, os
ROOT = '/mnt/data1/leechuck/paper-f/community/'; SENS = '/mnt/data1/leechuck/paper-e/sens/data/'
os.environ.setdefault('TMPDIR', ROOT + 'tmp')
def load():
    g = pd.read_parquet(SENS + 'units.parquet')
    g['anomT'] = g.anomT_fix; g['anomP'] = g.anomP_fix; g = g.dropna(subset=['anomT', 'anomP']); g = g[(g.eff > 0) & (g.conc >= 0.5)].copy()
    g['south'] = g.lat < 0
    g['reg'] = np.where((g.lat >= 30) & (g.lat < 65), 'N', np.where((g.lat <= -23) & (g.lat >= -60), 'S', 'other')); g = g[g.reg != 'other'].copy()
    g['scen'] = np.where(g.south, (g.cen + 182.5) % 365, g.cen)                       # season centre as season day
    g = g[(g.scen >= 30) & (g.scen <= 335)].copy()                                    # no season that wraps the turn of the season year
    for a, b in [('on', 'q10'), ('md', 'med'), ('en', 'q90'), ('on10', 's10_q10'), ('md10', 's10_med'), ('en10', 's10_q90')]: g[a] = g.scen + g[b]
    g['cell'] = (g.cy.astype(int) + 64) * 512 + (g.cx.astype(int) + 128)
    g['gid'] = pd.factorize(g.sp.astype(str) + '_' + g.cell.astype(str))[0]
    g['cyid'] = pd.factorize(g.cell.astype(str) + '_' + g.py.astype(str))[0]
    g['blk'] = (np.floor(g.lat / 6) * 1000 + np.floor(g.lon / 6)).astype(int)
    g['by'] = pd.factorize(g.blk.astype(str) + '_' + g.py.astype(str))[0]
    g['cont'] = np.where(g.reg == 'S', 'S', np.where(g.lon < -30, 'NAm', np.where(g.lon < 60, 'Eur', 'Asia')))
    # cell-year temperature: (i) mean of unit preseason anomalies; (ii) calendar half-year anomaly
    g['Tc'] = g.groupby('cyid').anomT.transform('mean')
    G = np.load(SENS + 'cru2_tmp.npy'); clim = np.nanmean(G[12:372].reshape(30, 12, 90, 180), 0); i = (g.cy.values.astype(int) + 45).clip(0, 89); j = (g.cx.values.astype(int) + 90).clip(0, 179)
    m0 = (g.py.values.astype(int) - 1990) * 12 + np.where(g.south, 6, 0); acc = np.zeros(len(g)); ok = np.ones(len(g), bool)
    for k in range(6):
        t = m0 + k; good = (t >= 0) & (t < G.shape[0]); tt = t.clip(0, G.shape[0] - 1); acc += G[tt, i, j] - clim[tt % 12, i, j]; ok &= good
    g['Tcal'] = np.where(ok, acc / 6, np.nan)
    g['effw'] = g.eff_q90 - g.eff_q10
    return g
def demean(X, groups, iters=60, tol=1e-9):
    """Alternating projections: remove the means of every grouping in `groups` (list of integer arrays) from the columns of X."""
    X = np.asarray(X, float).copy(); cnt = [np.bincount(gr).astype(float) for gr in groups]
    for it in range(iters):
        mx = 0
        for gr, c in zip(groups, cnt):
            for k in range(X.shape[1]):
                m = np.bincount(gr, X[:, k], len(c)) / np.maximum(c, 1); X[:, k] -= m[gr]; mx = max(mx, np.abs(m).max())
        if len(groups) == 1 or mx < tol: break
    return X
def ols_cl(y, X, cl):
    """OLS without intercept (variables already demeaned), cluster-robust covariance (CR1). Returns beta, se."""
    XtX = X.T @ X; XtXi = np.linalg.pinv(XtX); b = XtXi @ (X.T @ y); e = y - X @ b
    u = pd.factorize(cl)[0]; G = u.max() + 1; S = np.zeros((G, X.shape[1]))
    for k in range(X.shape[1]): S[:, k] = np.bincount(u, X[:, k] * e, G)
    V = XtXi @ (S.T @ S) @ XtXi * G / (G - 1); return b, np.sqrt(np.diag(V))
def fe(z, y, xs, groups, cl='by'):
    """Fixed-effects regression of column y on columns xs of frame z; groups: list of column names to absorb. Returns dict."""
    z = z.dropna(subset=[y] + xs + groups)
    if len(z) < 50: return None
    gr = [pd.factorize(z[c])[0] for c in groups]; M = demean(z[[y] + xs].values, gr)
    b, se = ols_cl(M[:, 0], M[:, 1:], z[cl].values); r = dict(n=len(z), species=z.sp.nunique() if 'sp' in z else np.nan, clusters=z[cl].nunique())
    for k, x in enumerate(xs): r[x] = b[k]; r[x + '_lo'] = b[k] - 1.96 * se[k]; r[x + '_hi'] = b[k] + 1.96 * se[k]; r[x + '_se'] = se[k]
    return r
def shuffle_cellyear(z, cols, rng, cellcol='cell', yearcol='py'):
    """Permute cell-year level columns among the years of each cell (all units of a cell-year move together)."""
    cy = z[[cellcol, yearcol] + cols].drop_duplicates([cellcol, yearcol]).copy(); o = np.lexsort((rng.random(len(cy)), cy[cellcol].values)); s = np.argsort(cy[cellcol].values, kind='stable')
    v = cy[cols].values.copy(); v[s] = cy[cols].values[o]; cy[cols] = v
    return z.drop(columns=cols).merge(cy, on=[cellcol, yearcol], how='left')
def row(tag, r, term, **kw):
    if r is None: return dict(test=tag, term=term, est=np.nan, **kw)
    return dict(test=tag, term=term, est=r[term], lo=r[term + '_lo'], hi=r[term + '_hi'], n=r['n'], species=r['species'], clusters=r['clusters'], **kw)
def perm_T(z, T, rng, cellcol='cell', cycol='cyid'):
    """Values of the cell-year column T permuted among the years of each cell; returns an array aligned with z (no merge)."""
    cy = z[[cycol, cellcol, T]].drop_duplicates(cycol); o = np.lexsort((rng.random(len(cy)), cy[cellcol].values)); s = np.argsort(cy[cellcol].values, kind='stable'); v = cy[T].values.copy(); v[s] = cy[T].values[o]
    return pd.Series(v, index=cy[cycol].values).reindex(z[cycol].values).values
