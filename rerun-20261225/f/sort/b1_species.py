"""Z1-Z4: share of a species among the plant observations of a cell and year against the anomaly of the year, by the thermal position of the cell for the species. -> out/z_main.tsv"""
import numpy as np, pandas as pd, os
rng = np.random.default_rng(7)
C = pd.read_parquet('data/counts.parquet'); I = pd.read_parquet('data/index.parquet'); tx = pd.read_csv(os.path.expanduser('~/tmp/paper-d/flowering/data/obs-taxa.tsv'), sep='\t'); tx.columns = ['sp', 'taxon']
P = pd.read_parquet('/mnt/data2/leechuck/paper-g/f/climlink/data/pool.parquet').drop_duplicates('taxon').merge(tx, on='taxon').set_index('sp')
I = I.merge(tx, on='taxon').set_index('sp'); s = np.polyfit(I.mat, I.fti, 1); I['fti_res'] = I.fti - np.polyval(s, I.mat)
A = C.groupby(['sp', 'cy', 'cx', 'year']).agg(n=('n', 'sum'), nf=('nf', 'sum')).reset_index(); Ntot = A.groupby(['cy', 'cx', 'year']).n.transform('sum'); A['N'] = Ntot
A = A[A.sp.isin(P.index[P.mat.notna()])]
# full grid of years for kept species-cells (zeros count)
g = A.groupby(['sp', 'cy', 'cx']).agg(tot=('n', 'sum'), ny=('year', 'nunique')).reset_index(); cy = A.groupby(['cy', 'cx']).year.agg(['min', 'max', 'nunique']).reset_index()
N = A.drop_duplicates(['cy', 'cx', 'year'])[['cy', 'cx', 'year', 'N']]; N = N[N.N >= 500]; nyc = N.groupby(['cy', 'cx']).year.nunique().rename('nyc').reset_index(); N = N.merge(nyc); N = N[N.nyc >= 5]
g = g.merge(nyc); g = g[g.tot / g.nyc >= 10]
G = g[['sp', 'cy', 'cx']].merge(N, on=['cy', 'cx']).merge(A[['sp', 'cy', 'cx', 'year', 'n', 'nf']], on=['sp', 'cy', 'cx', 'year'], how='left').fillna({'n': 0, 'nf': 0})
G['cell'] = G.cy.astype(str) + '_' + G.cx.astype(str); G = G[G.groupby('cell').sp.transform('nunique') >= 10].reset_index(drop=True)
T = np.load('/mnt/data2/leechuck/paper-g/e/sens/data/cru2_tmp.npy'); Pr = np.load('/mnt/data2/leechuck/paper-g/e/sens/data/cru2_pre.npy'); ct = np.nanmean(T[12:372].reshape(30, 12, 90, 180), 0); cp = np.nanmean(Pr[12:372].reshape(30, 12, 90, 180), 0)
i = (G.cy.values + 45).clip(0, 89); j = (G.cx.values + 90).clip(0, 179)
def an(year):
    t0 = (year - 1990) * 12; ok = (t0 + 11 < T.shape[0]) & (t0 >= 0); tt = t0.clip(0, T.shape[0] - 12)
    aT = sum(T[tt + k, i, j] - ct[k, i, j] for k in range(12)) / 12; aP = np.log((sum(Pr[tt + k, i, j] for k in range(12)) + 5) / (cp.sum(0)[i, j] + 5)); aT[~ok] = np.nan; aP[~ok] = np.nan; return aT, aP
G['aT'], G['aP'] = an(G.year.values); G['aT1'], G['aP1'] = an(G.year.values + 1); G['Tcell'] = ct.mean(0)[i, j]; G['Pcell'] = np.log(cp.sum(0)[i, j] + 5)
G['mat'] = P.mat.reindex(G.sp).values; G['logmap'] = P.logmap.reindex(G.sp).values; G['D'] = G.mat - G.Tcell; G['DP'] = G.logmap * np.log(10) - G.Pcell if False else G.logmap - G.logmap.mean()
G['woody'] = P.wc_woody.reindex(G.sp).values; G['annual'] = P.wc_annual.reindex(G.sp).values; G['fres'] = I.fti_res.reindex(G.sp).values
G = G.dropna(subset=['aT', 'aP', 'D']).reset_index(drop=True)
G['y'] = np.log((G.n + 0.5) / G.N); G['yo'] = np.log((G.n - G.nf + 0.5) / G.N); G['yf'] = np.log((G.nf + 0.5) / G.N); G['fs'] = (G.nf + 0.5) / (G.n + 1)
G['sc'] = pd.factorize(G.sp.astype(str) + '_' + G.cell)[0]; G['cyr'] = pd.factorize(G.cell + '_' + G.year.astype(str))[0]; G['sy'] = pd.factorize(G.sp.astype(str) + '_' + G.year.astype(str))[0]
G['blk'] = pd.factorize((G.cy // 3).astype(str) + '_' + (G.cx // 3).astype(str) + '_' + G.year.astype(str))[0]
G['region'] = np.where((G.cx * 2 < -30) & (G.cy * 2 >= 14), 'NAm', np.where((G.cx * 2 >= -30) & (G.cx * 2 < 60) & (G.cy * 2 >= 34), 'Eur', 'rest'))
G['life'] = np.where(G.woody == 1, 'woody', np.where(G.annual == 1, 'annual', np.where((G.woody == 0) & (G.annual == 0), 'perennial herb', 'unknown')))
print('rows', len(G), 'species-cells', G.sc.nunique(), 'species', G.sp.nunique(), 'cells', G.cell.nunique(), 'zero share', (G.n == 0).mean().round(3), G.drop_duplicates('sc').life.value_counts().to_dict(), 'sd D', G.D.std().round(2), flush=True)
G.to_parquet('data/spcellyear.parquet', index=False)
def demean(v, fes, it=60):
    v = v.astype(float).copy()
    for _ in range(it):
        for f in fes:
            n = f.max() + 1; v -= (np.bincount(f, v, n) / np.maximum(np.bincount(f, minlength=n), 1))[f]
    return v
def fit(d, y, xs, fes):
    F = [pd.factorize(d[f])[0] for f in fes]; X = np.column_stack([demean(x, F) for x in xs]); Y = demean(d[y].values, F); XtXi = np.linalg.pinv(X.T @ X); b = XtXi @ (X.T @ Y); u = Y - X @ b
    c = pd.factorize(d.blk)[0]; nc_ = c.max() + 1; s = np.column_stack([np.bincount(c, X[:, k] * u, nc_) for k in range(X.shape[1])]); V = XtXi @ (s.T @ s) @ XtXi * nc_ / (nc_ - 1); return b, np.sqrt(np.diag(V))
rows = []
def rec(tag, d, y, names, xs, fes):
    b, se = fit(d, y, xs, fes)
    for nm, bb, ss in zip(names, b, se): rows.append(dict(test=tag, model='+'.join(fes), outcome=y, term=nm, est=bb, lo=bb - 1.96 * ss, hi=bb + 1.96 * ss, z=bb / ss, rows=len(d), species=d.sp.nunique(), cells=d.cell.nunique()))
    print(pd.DataFrame(rows[-len(names):]).round(4).to_string(header=False), flush=True)
FA, FB = ['sc', 'cyr'], ['sc', 'cyr', 'sy']
x = lambda d, a, b: d[a].values * d[b].values
for F in (FA, FB):
    rec('Z1', G, 'y', ['D x aT', 'rangeP x aP'], [x(G, 'D', 'aT'), x(G, 'DP', 'aP')], F)
    d = G.dropna(subset=['aT1']); rec('Z1 joint with following year', d, 'y', ['D x aT', 'D x aT next'], [x(d, 'D', 'aT'), x(d, 'D', 'aT1')], F)
    for reg in ('NAm', 'Eur', 'rest'): d = G[G.region == reg]; rec('Z1 ' + reg, d, 'y', ['D x aT'], [x(d, 'D', 'aT')], F)
    rec('Z4 other photographs', G, 'yo', ['D x aT'], [x(G, 'D', 'aT')], F); rec('Z4 flowering photographs', G, 'yf', ['D x aT'], [x(G, 'D', 'aT')], F)
    rec('Z4 flowering share as covariate', G, 'y', ['D x aT', 'flowering share'], [x(G, 'D', 'aT'), G.fs.values], F)
    d = G[G.fres.notna()]; rec('Z3 form residual', d, 'y', ['D x aT', 'form residual x aT'], [x(d, 'D', 'aT'), x(d, 'fres', 'aT')], F)
    d = G[G.life != 'unknown']; L = {l: (d.life == l).values.astype(float) for l in ('annual', 'perennial herb', 'woody')}
    rec('Z2 by life span', d, 'y', ['D x aT annual', 'D x aT perennial herb', 'D x aT woody', 'annual x aT', 'woody x aT'], [x(d, 'D', 'aT') * L['annual'], x(d, 'D', 'aT') * L['perennial herb'], x(d, 'D', 'aT') * L['woody'], L['annual'] * d.aT.values, L['woody'] * d.aT.values], F)
    rec('Z2 difference annual minus woody', d, 'y', ['D x aT', 'D x aT x annual', 'D x aT x perennial herb', 'annual x aT', 'woody x aT'], [x(d, 'D', 'aT'), x(d, 'D', 'aT') * L['annual'], x(d, 'D', 'aT') * L['perennial herb'], L['annual'] * d.aT.values, L['woody'] * d.aT.values], F)
    for reg in ('NAm', 'Eur', 'rest'):
        dd = d[d.region == reg]; Lr = {l: (dd.life == l).values.astype(float) for l in L}; rec('Z2 ' + reg, dd, 'y', ['D x aT annual', 'D x aT perennial herb', 'D x aT woody'], [x(dd, 'D', 'aT') * Lr[l] for l in Lr] , F)
    zs = []
    for k in range(10):
        V = G[['cell', 'year', 'aT']].drop_duplicates(['cell', 'year']).copy(); V['aTs'] = V.groupby('cell').aT.transform(lambda s: rng.permutation(s.values)); m = V.set_index(['cell', 'year']).aTs
        aTs = m.reindex(pd.MultiIndex.from_frame(G[['cell', 'year']])).values; b, se = fit(G, 'y', [G.D.values * aTs], F); zs.append(b[0] / se[0])
    rows.append(dict(test='Z1 years shuffled within cells, 10 draws: mean z, sd, max |z|', model='+'.join(F), term='D x aT', est=np.mean(zs), lo=np.std(zs), hi=np.abs(zs).max())); print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv('out/z_main.tsv', sep='\t', index=False, float_format='%.5g')
