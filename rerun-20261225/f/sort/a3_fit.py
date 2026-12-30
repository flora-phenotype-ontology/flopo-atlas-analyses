"""Y1-Y3 and controls C1, C2, C4, C5: mean form index of the photographed plants of a cell, year and month against the weather
of the 12 months before. -> out/y_main.tsv"""
import numpy as np, pandas as pd, os, sys
rng = np.random.default_rng(11)
C = pd.read_parquet('data/counts.parquet'); W = pd.read_parquet('data/where.parquet'); I = pd.read_parquet('data/index.parquet')
tx = pd.read_csv(os.path.expanduser('~/tmp/paper-d/flowering/data/obs-taxa.tsv'), sep='\t'); tx.columns = ['sp', 'taxon']
I = I.merge(tx, on='taxon'); fam = I.groupby('family')
# residual form: index minus its regression on the range value across species (Y3)
for a, b in (('fti', 'mat'), ('fri', 'logmap')):
    s = np.polyfit(I[b], I[a], 1); I[a + '_res'] = I[a] - np.polyval(s, I[b])
I = I.set_index('sp'); C = C[C.sp.isin(I.index)].copy()
for v in ('fti', 'fri', 'mat', 'logmap', 'fti_res', 'fri_res', 'wc_woody', 'wc_annual'): C[v] = I[v].reindex(C.sp).values.astype('float64')
print('observations with index', C.n.sum(), 'species', C.sp.nunique(), flush=True)
K = ['cy', 'cx', 'year', 'm']; IDX = ['fti', 'fri', 'mat', 'logmap', 'fti_res', 'fri_res']
def units(C, w='n'):
    d = C.assign(**{v + '_s': C[v] * C[w] for v in IDX}); U = d.groupby(K).agg(n=(w, 'sum'), **{v: (v + '_s', 'sum') for v in IDX}).reset_index()
    for v in IDX: U[v] = U[v] / U.n
    return U
G = {v: np.load(f'/mnt/data2/leechuck/paper-g/e/sens/data/cru2_{v}.npy') for v in ('tmp', 'pre')}; NT = G['tmp'].shape[0]
clim = {v: np.nanmean(G[v][12:372].reshape(30, 12, 90, 180), 0) for v in G}
def climate(U, lag=0):
    i = (U.cy.values + 45).clip(0, 89); j = (U.cx.values + 90).clip(0, 179); t0 = (U.year.values - 1990) * 12 + U.m.values + lag
    aT = np.zeros(len(U)); P = np.zeros(len(U)); Pc = np.zeros(len(U)); ok = np.ones(len(U), bool)
    for k in range(12):
        t = t0 - k; o = (t >= 0) & (t < NT); tt = t.clip(0, NT - 1); ok &= o; aT += G['tmp'][tt, i, j] - clim['tmp'][tt % 12, i, j]; P += G['pre'][tt, i, j]; Pc += clim['pre'][tt % 12, i, j]
    aT = aT / 12; aP = np.log((P + 5) / (Pc + 5)); aT[~ok] = np.nan; aP[~ok] = np.nan; return aT, aP
def prep(U, minn=50, miny=5):
    U = U[U.n >= minn].copy(); U['cm'] = U.cy.astype(str) + '_' + U.cx.astype(str) + '_' + U.m.astype(str); U['cell'] = U.cy.astype(str) + '_' + U.cx.astype(str)
    U = U[U.groupby('cm').year.transform('nunique') >= miny].copy()
    U['aT'], U['aP'] = climate(U); U['aT1'], U['aP1'] = climate(U, 12)
    w = W.set_index(K); U['where'] = (w.tsum / w.n).reindex(pd.MultiIndex.from_frame(U[K])).values; U['logn'] = np.log(U.n)
    i = (U.cy.values + 45).clip(0, 89); j = (U.cx.values + 90).clip(0, 179); U['annP'] = clim['pre'].sum(0)[i, j]; U['Tcell'] = np.nanmean(clim['tmp'], 0)[i, j]
    U['blk'] = (U.cy // 3).astype(str) + '_' + (U.cx // 3).astype(str) + '_' + U.year.astype(str)
    U['region'] = np.where((U.cx * 2 < -30) & (U.cy * 2 >= 14), 'NAm', np.where((U.cx * 2 >= -30) & (U.cx * 2 < 60) & (U.cy * 2 >= 34), 'Eur', 'rest'))
    return U.dropna(subset=['aT', 'aP', 'where']).reset_index(drop=True)
def fit(U, y, xs, extra=('logn', 'where'), wt=None):
    """within cell-by-month, year dummies; returns est, se (clustered by block x year) for xs."""
    g = pd.factorize(U.cm)[0]; ng = g.max() + 1; cnt = np.bincount(g, minlength=ng); dm = lambda v: v - (np.bincount(g, v, ng) / cnt)[g]
    yd = pd.get_dummies(U.year, drop_first=True).values.astype(float); cols = [U[x].values.astype(float) for x in list(xs) + list(extra)]
    X = np.column_stack([dm(c) for c in cols] + [dm(yd[:, k]) for k in range(yd.shape[1])]); Y = dm(U[y].values.astype(float))
    XtXi = np.linalg.pinv(X.T @ X); b = XtXi @ (X.T @ Y); u = Y - X @ b; c = pd.factorize(U.blk)[0]; nc_ = c.max() + 1
    s = np.column_stack([np.bincount(c, X[:, k] * u, nc_) for k in range(X.shape[1])]); V = XtXi @ (s.T @ s) @ XtXi * nc_ / (nc_ - 1); se = np.sqrt(np.diag(V))
    return b[:len(xs)], se[:len(xs)]
rows = []
def rec(tag, U, y, xs, **kw):
    b, se = fit(U, y, xs, **kw)
    for x, bb, ss in zip(xs, b, se): rows.append(dict(test=tag, outcome=y, term=x, est=bb, lo=bb - 1.96 * ss, hi=bb + 1.96 * ss, z=bb / ss, units=len(U), cells=U.cell.nunique(), sd_y_within=np.nan))
U = prep(units(C)); print('units', len(U), 'cells', U.cell.nunique(), 'cell-months', U.cm.nunique(), flush=True); U.to_parquet('data/units.parquet', index=False)
# spatial reference: mean index of a cell against its long-term climate, across cells (all years pooled)
A = U.groupby('cell').agg(fti=('fti', 'mean'), fri=('fri', 'mean'), mat=('mat', 'mean'), logmap=('logmap', 'mean'), T=('Tcell', 'first'), P=('annP', 'first')).dropna()
for v, x in (('fti', A['T']), ('mat', A['T']), ('fri', np.log(A.P + 5)), ('logmap', np.log(A.P + 5))):
    s = np.polyfit(x, A[v], 1); rows.append(dict(test='space: cell mean against cell climate', outcome=v, term='T' if v in ('fti', 'mat') else 'logP', est=s[0], units=len(A), cells=len(A)))
XS = ['aT', 'aP']
for y in IDX: rec('main', U, y, XS)
for y in IDX: rec('no where covariate', U, y, XS, extra=('logn',))
for y in IDX: rec('joint with following 12 months', U.dropna(subset=['aT1', 'aP1']), y, ['aT', 'aP', 'aT1', 'aP1'])
for reg in ('NAm', 'Eur', 'rest'):
    for y in ('fti', 'fri', 'fti_res', 'fri_res'): rec('region ' + reg, U[U.region == reg], y, XS)
for nm, sel in (('dry cells (<500 mm)', U.annP < 500), ('wet cells (>=500 mm)', U.annP >= 500), ('cold cells (<10 C)', U.Tcell < 10), ('warm cells (>=10 C)', U.Tcell >= 10), ('north of 23 N', U.cy * 2 >= 23), ('south of 23 S', U.cy * 2 < -24), ('tropics', (U.cy * 2 >= -24) & (U.cy * 2 < 23)), ('200+ observations', U.n >= 200), ('2019 and later', U.year >= 2019), ('before 2019', U.year < 2019)):
    for y in ('fti', 'fri', 'fti_res', 'fri_res'): rec(nm, U[sel.values], y, XS)
# C5 flowering and other photographs
for nm, w in (('flowering photographs', 'nf'), ('other photographs', 'no')):
    C['no'] = C.n - C.nf; U2 = prep(units(C[C[w] > 0], w))
    for y in ('fti', 'fri', 'fti_res', 'fri_res'): rec(nm, U2, y, XS)
# woody and annual species left out; share of annuals and of woody plants as outcomes
for nm, sel in (('without annuals', C.wc_annual != 1), ('without woody', C.wc_woody != 1), ('herbs only', (C.wc_woody == 0))):
    U2 = prep(units(C[sel.values]))
    for y in ('fti', 'fri', 'fti_res', 'fri_res'): rec(nm, U2, y, XS)
# C1 shuffled years within cell-month
sh = {y: [] for y in ('fti', 'fri', 'fti_res', 'fri_res')}
for d in range(20):
    V = U.copy(); p = V.groupby('cm').year.transform(lambda s: rng.permutation(len(s))).values; o = V.groupby('cm').cumcount().values
    key = V.cm.values; df = pd.DataFrame(dict(cm=key, pos=o, aT=V.aT.values, aP=V.aP.values)).set_index(['cm', 'pos']); src = pd.MultiIndex.from_arrays([key, p])
    V['aT'] = df.aT.reindex(src).values; V['aP'] = df.aP.reindex(src).values
    for y in sh: b, se = fit(V, y, XS); sh[y].append(b / se)
for y in sh:
    z = np.array(sh[y]); rows.append(dict(test='shuffled years, 20 draws: mean z, sd z, max |z|', outcome=y, term='aT', est=z[:, 0].mean(), lo=z[:, 0].std(), hi=np.abs(z[:, 0]).max())); rows.append(dict(test='shuffled years, 20 draws: mean z, sd z, max |z|', outcome=y, term='aP', est=z[:, 1].mean(), lo=z[:, 1].std(), hi=np.abs(z[:, 1]).max()))
R = pd.DataFrame(rows); R.to_csv('out/y_main.tsv', sep='\t', index=False, float_format='%.5g'); pd.set_option('display.width', 250); print(R.drop(columns=['sd_y_within']).to_string())
