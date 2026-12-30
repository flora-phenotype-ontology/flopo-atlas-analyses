import numpy as np, pandas as pd, os
G = pd.read_parquet('data/spcellyear.parquet'); I = pd.read_parquet('data/index.parquet'); tx = pd.read_csv(os.path.expanduser('~/tmp/paper-d/flowering/data/obs-taxa.tsv'), sep='\t'); tx.columns = ['sp', 'taxon']; I = I.merge(tx, on='taxon').drop_duplicates('sp').set_index('sp')
G['fti'] = I.fti.reindex(G.sp).values; G = G.dropna(subset=['fti']).reset_index(drop=True); G['Df'] = G.fti - G.Tcell; print('rows', len(G), 'species', G.sp.nunique(), 'r D, Df', np.corrcoef(G.D, G.Df)[0, 1].round(3), 'sd', G.D.std().round(2), G.Df.std().round(2))
def demean(v, F, it=40):
    v = v.astype(float).copy()
    for _ in range(it):
        for f in F: n = f.max() + 1; v -= (np.bincount(f, v, n) / np.maximum(np.bincount(f, minlength=n), 1))[f]
    return v
def fit(d, xs, fes, cl):
    F = [pd.factorize(d[f])[0] for f in fes]; X = np.column_stack([demean(x, F) for x in xs]); Y = demean(d.y.values, F); A = np.linalg.pinv(X.T @ X); b = A @ (X.T @ Y); u = Y - X @ b; out = [b]
    for c in cl: g = pd.factorize(d[c])[0]; n = g.max() + 1; s = np.column_stack([np.bincount(g, X[:, k] * u, n) for k in range(X.shape[1])]); out.append(np.sqrt(np.diag(A @ (s.T @ s) @ A)))
    return out
rows = []
for tag, d in (('all', G), ('NAm', G[G.region == 'NAm']), ('Eur', G[G.region == 'Eur']), ('rest', G[G.region == 'rest'])):
    for nm, fes in (('A', ['sc', 'cyr']), ('B', ['sc', 'cyr', 'sy'])):
        for lab, xs, names in (('form alone', [d.Df.values * d.aT.values], ['form']), ('range alone', [d.D.values * d.aT.values], ['range']), ('both', [d.Df.values * d.aT.values, d.D.values * d.aT.values], ['form', 'range']), ('form, following year', [d.dropna(subset=['aT1']).Df.values * d.dropna(subset=['aT1']).aT1.values], ['form'])):
            dd = d.dropna(subset=['aT1']) if 'following' in lab else d; b, se, se2 = fit(dd, xs, fes, ['blk', 'sp'])
            for n_, bb, s1, s2 in zip(names, b, se, se2): rows.append(dict(rows_set=tag, model=nm, spec=lab, term=n_, est=bb, z_block=bb / s1, z_species=bb / s2))
R = pd.DataFrame(rows); R.to_csv('out/f1.tsv', sep='\t', index=False, float_format='%.5g'); pd.set_option('display.width', 200); print(R.round(4).to_string(index=False))
