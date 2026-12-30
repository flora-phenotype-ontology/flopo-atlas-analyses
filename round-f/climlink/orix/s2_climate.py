#!/usr/bin/env python
"""S3: phenome-wide scan of climate across floras. S4: form temperature index (FTI) and whether warming moved floras toward
warm-climate forms (photograph trends 2015-2019 to 2022-2025; herbarium collections by decade).   usage: s2_climate.py DATA OUT"""
import sys, numpy as np, pandas as pd, scipy.sparse as sps
from scipy import stats
from sklearn.linear_model import Ridge
D, OUT = sys.argv[1].rstrip('/') + '/', sys.argv[2].rstrip('/') + '/'
taxa = pd.read_parquet(D + 'taxa.parquet'); cls = pd.read_csv(D + 'classes.tsv', sep='\t'); tc = pd.read_parquet(D + 'tc.parquet')
M = pd.read_parquet(D + 'pool.parquet'); M = (M if 'taxon' in M.columns else M.reset_index()); M = M.rename(columns={M.columns[0]: 'taxon'}) if 'taxon' not in M.columns else M; M = M.drop_duplicates('taxon'); S = taxa.merge(M, on='taxon', how='inner'); S = S[(S.n_statements >= 10) & S.mat.notna() & S.logmap.notna() & S.family.notna()].reset_index(drop=True)
S['s'] = np.arange(len(S)); nS = len(S); print('described species with range climate', nS, 'families', S.family.nunique(), S.continent.value_counts().to_dict(), flush=True)
t2s = pd.Series(S.s.values, index=S.t.values); tc = tc[tc.t.isin(t2s.index)].copy(); tc['s'] = t2s.reindex(tc.t).values
X = sps.csc_matrix((np.ones(len(tc), np.float32), (tc.s.values, tc.k.values)), shape=(nS, len(cls))); nk = np.asarray(X.sum(0)).ravel()
zs = lambda v: (v - v.mean()) / v.std()
mat, lmap = zs(S.mat.values), zs(S.logmap.values); fam = pd.factorize(S.family)[0]; gen = pd.factorize(S.genus)[0]; obits = S.obits.values.astype('int64')
new = S.continent.astype(str).str.upper().str.contains('AMERICA').values
def fe_fit(d, sel):
    """d ~ mat + logmap + family effects on species sel; errors clustered by genus. Returns est, se for the two."""
    f = fam[sel]; nf = f.max() + 1; c = np.bincount(f, minlength=nf).astype(float); dm = lambda v: v - (np.bincount(f, v, nf) / np.maximum(c, 1))[f]
    Xm = np.column_stack([dm(mat[sel]), dm(lmap[sel])]); y = dm(d[sel].astype(float)); XtXi = np.linalg.pinv(Xm.T @ Xm); b = XtXi @ (Xm.T @ y); u = y - Xm @ b
    g = pd.factorize(gen[sel])[0]; n = g.max() + 1; s = np.column_stack([np.bincount(g, Xm[:, j] * u, n) for j in range(2)]); V = XtXi @ (s.T @ s) @ XtXi * n / (n - 1)
    return b, np.sqrt(np.diag(V))
rows = []
for k in np.flatnonzero(nk >= 200):
    c = cls.iloc[k]; has = np.zeros(nS, bool); has[X.indices[X.indptr[k]:X.indptr[k + 1]]] = True; sel = has | ((obits & int(c.obits)) != 0)
    if (sel & ~has).sum() < 200: continue
    r = dict(cls=c.c, label=c.label, n_has=int(has.sum()), n_ref=int((sel & ~has).sum()), share=has[sel].mean())
    for tag, ss in (('', sel), ('_new', sel & new), ('_old', sel & ~new)):
        if has[ss].sum() < 50 or (~has[ss]).sum() < 50: continue
        b, se = fe_fit(has, ss); r.update({f'bT{tag}': b[0], f'seT{tag}': se[0], f'bP{tag}': b[1], f'seP{tag}': se[1]})
    rows.append(r)
R = pd.DataFrame(rows)
for v in ('T', 'P'):
    for tag in ('', '_new', '_old'): R[f'p{v}{tag}'] = 2 * stats.norm.sf(np.abs(R[f'b{v}{tag}'] / R[f'se{v}{tag}']))
R.to_csv(OUT + 'climate_scan.tsv', sep='\t', index=False, float_format='%.5g'); print('S3 classes', len(R), flush=True)
# predicted traits on species without a flora label: same regression
P = pd.read_parquet(D + 'pred.parquet'); P = P[P.flora_value.isna() & (P.expected_accuracy >= 0.7)].merge(M, on='taxon'); P = P[P.mat.notna() & P.logmap.notna() & P.family_y.notna()]
L = pd.read_parquet(D + 'labels.parquet').merge(M, on='taxon'); L = L[L.mat.notna() & L.logmap.notna() & L.family_y.notna()]
def simple(df, has):
    f = pd.factorize(df.family_y)[0]; nf = f.max() + 1; c = np.bincount(f, minlength=nf).astype(float); dm = lambda v: v - (np.bincount(f, v, nf) / c)[f]
    Xm = np.column_stack([dm((df.mat.values - S.mat.mean()) / S.mat.std()), dm((df.logmap.values - S.logmap.mean()) / S.logmap.std())]); y = dm(has.astype(float)); XtXi = np.linalg.pinv(Xm.T @ Xm); b = XtXi @ (Xm.T @ y); u = y - Xm @ b
    g = pd.factorize(df.genus)[0]; n = g.max() + 1; s = np.column_stack([np.bincount(g, Xm[:, j] * u, n) for j in range(2)]); V = XtXi @ (s.T @ s) @ XtXi * n / (n - 1); return b, np.sqrt(np.diag(V))
rows = []
for tr in sorted(set(L.trait) & set(P.trait)):
    l = L[L.trait == tr]; p = P[(P.trait == tr) & ~P.taxon.isin(set(l.taxon))]
    for v in sorted(set(p.value)):
        hl = np.array([v in str(x).split('|') for x in l.allowed]); hp = (p.value == v).values
        if hl.sum() < 100 or hp.sum() < 100 or (~hl).sum() < 100 or (~hp).sum() < 100: continue
        bl, sl = simple(l, hl); bp, spp = simple(p, hp)
        rows.append(dict(trait=tr, value=v, n_label=len(l), n_pred=len(p), bT_label=bl[0], seT_label=sl[0], bT_pred=bp[0], seT_pred=spp[0], bP_label=bl[1], seP_label=sl[1], bP_pred=bp[1], seP_pred=spp[1]))
pd.DataFrame(rows).to_csv(OUT + 'climate_labels_pred.tsv', sep='\t', index=False, float_format='%.5g'); print('S3 label/pred values', len(rows), flush=True)
# ---- S4: FTI, families held out
keep = np.flatnonzero((nk >= 200) & (nk <= 0.9 * nS)); Xk = X[:, keep].tocsr(); fams = np.unique(fam); rng = np.random.default_rng(5); fold_of_f = rng.integers(0, 10, fams.max() + 1); fold = fold_of_f[fam]
fti = np.zeros(nS); models = []
for f in range(10):
    tr = fold != f
    # alpha chosen on one further group of families inside the training set
    ff = fam[tr]; inner_val = (fold[tr] == (f + 1) % 10); sc = {}
    for alpha in (10., 100., 1000.):
        m = Ridge(alpha=alpha).fit(Xk[tr][~inner_val], S.mat.values[tr][~inner_val]); sc[alpha] = np.corrcoef(m.predict(Xk[tr][inner_val]), S.mat.values[tr][inner_val])[0, 1]
    alpha = max(sc, key=sc.get); m = Ridge(alpha=alpha).fit(Xk[tr], S.mat.values[tr]); fti[~tr] = m.predict(Xk[~tr]); models.append((f, alpha, sc[alpha]))
S['fti'] = fti; fm = lambda v: v - pd.Series(v).groupby(fam).transform('mean').values; gm = lambda v: v - pd.Series(v).groupby(gen).transform('mean').values
gate = dict(species=nS, classes=len(keep), r_all=np.corrcoef(fti, S.mat.values)[0, 1], r_within_family=np.corrcoef(fm(fti), fm(S.mat.values))[0, 1], r_within_genus=np.corrcoef(gm(fti), gm(S.mat.values))[0, 1], slope=np.polyfit(S.mat.values, fti, 1)[0], alphas=str(models))
print('FTI gate', gate, flush=True); S[['taxon', 'family', 'genus', 'mat', 'logmap', 'fti']].to_parquet(OUT + 'fti.parquet', index=False)
res = [dict(test='gate', **{k: v for k, v in gate.items()})]
F = S.set_index('taxon')
def twoway(y, xs, a, b, cl, w=None):
    """OLS with two sets of effects (alternating projections), clustered by cl."""
    a = pd.factorize(a)[0]; b = pd.factorize(b)[0]; na, nb_ = a.max() + 1, b.max() + 1; w = np.ones(len(y)) if w is None else w
    wa = np.bincount(a, w, na); wb = np.bincount(b, w, nb_)
    def proj(v):
        v = v.astype(float).copy()
        for _ in range(60): v -= (np.bincount(a, w * v, na) / wa)[a]; v -= (np.bincount(b, w * v, nb_) / wb)[b]
        return v
    Y = proj(y); Xm = np.column_stack([proj(x) for x in xs]); sw = np.sqrt(w); XtXi = np.linalg.pinv((Xm * w[:, None]).T @ Xm); be = XtXi @ ((Xm * w[:, None]).T @ Y); u = Y - Xm @ be
    g = pd.factorize(cl)[0]; n = g.max() + 1; s = np.column_stack([np.bincount(g, Xm[:, j] * u * w, n) for j in range(Xm.shape[1])]); V = XtXi @ (s.T @ s) @ XtXi * n / (n - 1); return be, np.sqrt(np.diag(V))
# (a) photograph trends
W = pd.read_parquet(D + 'trend.parquet'); W = W[W.taxon.isin(F.index) & W.dT.notna() & (W.N_early >= 2000) & (W.N_late >= 2000)].copy()
W['fti'] = F.fti.reindex(W.taxon).values; W['mat'] = F.mat.reindex(W.taxon).values; W['y'] = np.log((W.late + .5) / W.N_late) - np.log((W.early + .5) / W.N_early)
W['cell'] = W.cy.astype(str) + '_' + W.cx.astype(str); W['blk'] = (np.floor(W.cy / 3)).astype(int).astype(str) + '_' + (np.floor(W.cx / 3)).astype(int).astype(str)
for mn in (10, 30):
    w = W[(W.early + W.late) >= mn]; w = w[w.groupby('sp').cell.transform('nunique') >= 3]
    zf, zm = (w.fti - S.fti.mean()) / S.fti.std(), (w.mat - S.mat.mean()) / S.mat.std(); dT = w.dT.values - w.drop_duplicates('cell').dT.mean()
    for tag, xs in (('FTI x warming', [zf * dT]), ('range temperature x warming', [zm * dT]), ('both', [zf * dT, zm * dT])):
        be, se = twoway(w.y.values, [np.asarray(x) for x in xs], w.cell.values, w.sp.values, w.blk.values)
        for j, nm in enumerate(tag.split(' x ')[0:1] if tag != 'both' else ['FTI', 'range temperature']):
            res.append(dict(test=f'trend, cell and species effects, {tag}, min {mn}', term=nm, est=be[j], lo=be[j] - 1.96 * se[j], hi=be[j] + 1.96 * se[j], rows=len(w), species=w.sp.nunique(), cells=w.cell.nunique(), sd_dT=w.drop_duplicates('cell').dT.std()))
    # main effects with cell effects only: do warm-form / warm-range species gain share
    f = pd.factorize(w.cell)[0]; nf = f.max() + 1; c = np.bincount(f).astype(float); dmc = lambda v: np.asarray(v, float) - (np.bincount(f, np.asarray(v, float), nf) / c)[f]
    for nm, x in (('FTI', zf), ('range temperature', zm)):
        xx = dmc(x); yy = dmc(w.y.values); b = (xx @ yy) / (xx @ xx); u = yy - b * xx; g = pd.factorize(w.sp)[0]; s = np.bincount(g, xx * u); se = np.sqrt((s @ s)) / (xx @ xx)
        res.append(dict(test=f'trend, main effect within cells (clustered by species), min {mn}', term=nm, est=b, lo=b - 1.96 * se, hi=b + 1.96 * se, rows=len(w), species=w.sp.nunique(), cells=w.cell.nunique()))
# (b) herbarium collections by cell and decade
H = pd.read_parquet(D + 'sheetdec.parquet'); H = H[H.species.isin(F.index)].copy(); H['fti'] = F.fti.reindex(H.species).values; H['mat'] = F.mat.reindex(H.species).values
for mn in (20, 50):
    A = H.groupby(['cy', 'cx', 'dec']).agg(fti=('fti', 'mean'), cti=('mat', 'mean'), n=('species', 'size'), tdec=('tdec', 'first')).reset_index(); A = A[A.n >= mn]; A['cell'] = A.cy.astype(str) + '_' + A.cx.astype(str); A = A[A.groupby('cell').dec.transform('nunique') >= 3]
    A['blk'] = (np.floor(A.cy / 3)).astype(int).astype(str) + '_' + (np.floor(A.cx / 3)).astype(int).astype(str)
    for nm in ('fti', 'cti'):
        be, se = twoway(A[nm].values, [A.tdec.values], A.cell.values, A.dec.values, A.blk.values)
        res.append(dict(test=f'sheets by cell and decade, cell and decade effects, min {mn} species', term=f'mean {nm} per C of the decade', est=be[0], lo=be[0] - 1.96 * se[0], hi=be[0] + 1.96 * se[0], rows=len(A), cells=A.cell.nunique()))
pd.DataFrame(res).to_csv(OUT + 'fti_tests.tsv', sep='\t', index=False, float_format='%.5g'); print(pd.DataFrame(res).drop(columns=['alphas'], errors='ignore').to_string())
