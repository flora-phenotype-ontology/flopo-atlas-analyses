"""Climate response of every trait with lineage fixed: share of the variation inside genus x flora cells (and family x flora cells) that range temperature
and log rainfall explain. Only contrasts inside one flora are used. Per-family sums are stored for the family bootstrap.
-> out/climate.tsv, data/C.npz"""
import numpy as np, pandas as pd, sys
from lib import *
R, T, pos, uni, num = load(); T = pd.read_csv(W + 'data/trait_organ.tsv', sep='\t', index_col=0); R = R[R.indep].reset_index(drop=True)
for c in ('species', 'genus', 'family', 'order', 'flora', 'grp'): R[c + '_c'] = pd.factorize(R[c])[0]
P = pd.read_parquet('/mnt/data2/leechuck/paper-g/f/climlink/data/pool.parquet').drop_duplicates('taxon').set_index('taxon'); R['mat'] = R.species.map(P.mat); R['logmap'] = R.species.map(P.logmap)
print('records with climate', R.mat.notna().mean().round(3), R.logmap.notna().mean().round(3))
posn = -np.ones(R.r.max() + 1, int); posn[R.r.values] = np.arange(len(R)); nfa = R.family_c.max() + 1; hasc = (R.mat.notna() & R.logmap.notna()).values
gcell = (R.genus_c.values.astype(np.int64) * 1000 + R.flora_c.values); fcell = (R.family_c.values.astype(np.int64) * 1000 + R.flora_c.values)
S = pd.read_csv(W + 'out/signal_main.tsv', sep='\t', index_col=0); rng = np.random.default_rng(5)
def stats(z, Xc, cell, fam, perm=False):
    """per family: n, cells, yy, Xy(2), XX(3) after removing cell means; cells with one record drop out"""
    c = pd.factorize(cell)[0]; nc = c.max() + 1; cnt = np.bincount(c, minlength=nc); k = cnt[c] >= 2; c = pd.factorize(c[k])[0]; nc = c.max() + 1; cnt = np.bincount(c, minlength=nc); z = z[k]; X = Xc[k]; fam = fam[k]
    if perm: o = np.lexsort((rng.random(len(c)), c)); Xs = X[np.argsort(c, kind='stable')]; X = np.empty_like(X); X[o] = Xs      # shuffle climate inside cells
    dm = lambda v: v - (np.bincount(c, v, nc) / cnt)[c]; y = dm(z); a = dm(X[:, 0]); b = dm(X[:, 1]); fc = np.zeros(nc, int); fc[c] = fam
    return np.column_stack([np.bincount(fam, minlength=nfa), np.bincount(fc, minlength=nfa)] + [np.bincount(fam, v, nfa) for v in (y * y, a * y, b * y, a * a, a * b, b * b)])
def r2(M, w=None):
    s = M.sum(0) if w is None else w @ M; n, c, yy, ay, by, aa, ab, bb = s; A = np.array([[aa, ab], [ab, bb]]); v = np.array([ay, by])
    try: beta = np.linalg.solve(A, v)
    except np.linalg.LinAlgError: return np.nan, np.nan, np.nan, np.nan
    R2 = (v @ beta) / yy; df = n - c; return R2, 1 - (1 - R2) * df / max(df - 2, 1), beta[0], beta[1]
rows = []; Ms = []; names = []
for t in S.index:
    r, y = trait_values(t, T, pos, uni, num); ok = r < len(posn); p = posn[r[ok]]; y = y[ok][p >= 0]; p = p[p >= 0]
    z, keep = standardise(y, R.flora_c.values[p]); p = p[keep]; m = hasc[p]; z = z[m]; p = p[m]
    if len(p) < 500: continue
    X = np.column_stack([R.mat.values[p], R.logmap.values[p]]); fam = R.family_c.values[p]
    Mg = stats(z, X, gcell[p], fam); Mf = stats(z, X, fcell[p], fam); Mp = stats(z, X, gcell[p], fam, perm=True); g = r2(Mg); f = r2(Mf); pp = r2(Mp)
    ng, cg, yyg = Mg.sum(0)[:3]
    rows.append(dict(trait=t, n_clim=len(p), n_in_genus_cells=ng, genus_cells=cg, var_in_genus=yyg / max(ng - cg, 1), R2_genus=g[0], adjR2_genus=g[1], bT_genus=g[2], bP_genus=g[3], R2_family=f[0], adjR2_family=f[1], bT_family=f[2], bP_family=f[3],
                     adjR2_genus_perm=pp[1])); Ms.append(np.stack([Mg, Mf])); names.append(t)
D = pd.DataFrame(rows).set_index('trait'); D.to_csv(W + 'out/climate.tsv', sep='\t', float_format='%.5g'); np.savez_compressed(W + 'data/C.npz', M=np.stack(Ms), traits=np.array(names))
print(D.describe().round(4).to_string())
