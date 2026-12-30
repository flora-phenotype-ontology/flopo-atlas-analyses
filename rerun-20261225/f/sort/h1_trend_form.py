"""H1: range temperature and form index as predictors of the share of a species in warm years, without and with a linear trend per species and cell.
Models: A species-cell + cell-year; B adds species-year. Errors clustered by whole 6-degree blocks (all years) and by species; two-way (block, species) for the z.
H2: the same split for the monthly index (cell-month and year effects), as a share of the slope among cells, block bootstrap for the difference.
-> out/h1.tsv, out/h2.tsv"""
import os, sys, numpy as np, pandas as pd
G = pd.read_parquet('data/spcellyear.parquet'); I = pd.read_parquet('data/index.parquet')
tx = pd.read_csv(os.path.expanduser('~/tmp/paper-d/flowering/data/obs-taxa.tsv'), sep='\t'); tx.columns = ['sp', 'taxon']
I = I.merge(tx, on='taxon').drop_duplicates('sp').set_index('sp'); G['fti'] = I.fti.reindex(G.sp).values
g1 = pd.factorize((G.cy // 3) * 1000 + (G.cx // 3))[0]; G['b6'] = g1
def within(M, fes, t=None, tol=1e-7, it=2000):
    M = M.astype(float).copy(); F = [(f, np.maximum(np.bincount(f), 1)) for f in fes]; sc, nsc = F[0]
    if t is not None: tt = np.maximum(np.bincount(sc, t * t), 1e-12)
    for k in range(it):
        mx = 0.
        for q, (f, n) in enumerate(F):
            for j in range(M.shape[1]):
                m = np.bincount(f, M[:, j], len(n)) / n; M[:, j] -= m[f]
                if q: mx = max(mx, np.abs(m).max() / sd[j])
                if q == 0 and t is not None: s = np.bincount(sc, M[:, j] * t, len(n)) / tt; M[:, j] -= t * s[sc]
        if mx < tol: break
    return M, k + 1, mx
def ols(X, Y, cl):
    A = np.linalg.inv(X.T @ X); b = A @ (X.T @ Y); u = (Y - X @ b)[:, None] * X; V = 0
    def meat(c): n = c.max() + 1; s = np.column_stack([np.bincount(c, u[:, k], n) for k in range(X.shape[1])]); return s.T @ s
    a, c = cl; inter = pd.factorize(a.astype(np.int64) * 10**7 + c)[0]; v = {k: np.sqrt(np.diag(A @ m @ A)) for k, m in dict(block=meat(a), species=meat(c), two=meat(a) + meat(c) - meat(inter)).items()}; return b, v
rows = []; D = G[G.fti.notna()].reset_index(drop=True); print('rows with form index', len(D), 'species', D.sp.nunique(), flush=True)
t0 = (D.year - D.groupby('sc').year.transform('mean')).values.astype(float); sc, cyr, sy = (pd.factorize(D[c])[0] for c in ('sc', 'cyr', 'sy')); sp = pd.factorize(D.sp)[0]; b6 = pd.factorize(D.b6)[0]
raw = np.column_stack([D.mat * D.aT, D.fti * D.aT, D.DP * D.aP, D.y, D.yo, D.yf]).astype(float); sd = raw.std(0)
for mod, fes in (('A', [sc, cyr]), ('B', [sc, cyr, sy])):
    for tr in (False, True):
        M, k, mx = within(raw, fes, t0 if tr else None, tol=1e-5 if mod == 'B' else 1e-8); print(mod, 'trend' if tr else 'plain', 'iterations', k, 'largest mean left (sd)', f'{mx:.1e}', flush=True)
        for on, yc in (('all', 3), ('other', 4), ('flowering', 5)):
            for spec, xc, names in (('range alone', [0, 2], ['range']), ('form alone', [1, 2], ['form']), ('both', [0, 1, 2], ['range', 'form'])):
                b, v = ols(M[:, xc], M[:, yc], (b6, sp))
                for q, nm in enumerate(names): rows.append(dict(model=mod, trend=tr, outcome=on, spec=spec, term=nm, pct5=500 * b[q], lo=500 * (b[q] - 1.96 * v['two'][q]), hi=500 * (b[q] + 1.96 * v['two'][q]), z_block=b[q] / v['block'][q], z_species=b[q] / v['species'][q], z_two=b[q] / v['two'][q], rows=len(D), species=D.sp.nunique()))
R = pd.DataFrame(rows); R.to_csv('out/h1.tsv', sep='\t', index=False, float_format='%.5g'); pd.set_option('display.width', 220); print(R.round(3).to_string(index=False), flush=True)
U = pd.read_parquet('data/units.parquet').reset_index(drop=True); bl = pd.factorize((U.cy // 3) * 1000 + (U.cx // 3))[0]; nb = bl.max() + 1; yd = pd.get_dummies(U.year, drop_first=True, dtype=float)
W = pd.concat([U[['aT', 'aP', 'logn', 'where']], yd, U[['mat', 'fti', 'fti_res']]], axis=1).astype(float); C = U.groupby('cell').agg(mat=('mat', 'mean'), fti=('fti', 'mean'), fti_res=('fti_res', 'mean'), T=('Tcell', 'first')); cb = pd.Series(bl).groupby(U.cell).first().reindex(C.index).values
rng = np.random.default_rng(23122026); w = np.vstack([np.ones(nb), rng.multinomial(nb, np.full(nb, 1 / nb), 4000)]); out = []
def cross(A, g): A = np.asarray(A, float); return np.stack([A[g == k].T @ A[g == k] for k in range(nb)])
S = cross(C.assign(i=1.)[['i', 'T', 'mat', 'fti', 'fti_res']], cb); p = 3
sl = lambda H, k: (np.linalg.pinv(H[:, :-p, :-p]) @ H[:, :-p, -p:])[:, k, :]
sp_ = sl(np.tensordot(w, S, 1), 1)
cm = pd.factorize(U.cm)[0]; Q = W - W.groupby(cm).transform('mean'); ty = U.year - U.groupby(cm).year.transform('mean')
QT = Q - (Q.mul(ty, axis=0).groupby(cm).transform('sum').div((ty ** 2).groupby(cm).transform('sum').clip(lower=1e-9), axis=0)).mul(ty, axis=0)
for nm, X in (('plain', Q), ('trend per cell and calendar month removed', QT)):
    b = sl(np.tensordot(w, cross(X, bl), 1), 0); r = 100 * b[:, :2] / sp_[:, :2]; f = lambda v: (v[0], *np.percentile(v[1:], [2.5, 97.5]))
    for lab, v in (('range, C per C', b[:, 0]), ('form, C per C', b[:, 1]), ('residual form, C per C', b[:, 2]), ('range, % of slope among cells', r[:, 0]), ('form, % of slope among cells', r[:, 1]), ('difference, points', r[:, 0] - r[:, 1])): out.append(dict(model=nm, quantity=lab, est=f(v)[0], lo=f(v)[1], hi=f(v)[2]))
O = pd.DataFrame(out); O.to_csv('out/h2.tsv', sep='\t', index=False, float_format='%.5g'); print(O.round(4).to_string(index=False))
