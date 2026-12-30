"""R1-R10: post hoc checks of the warm-edge contrasts of E2 (hypotheses.md, fourth part). -> out/r_checks.tsv"""
import numpy as np, pandas as pd, scipy.sparse as sps, os
rng = np.random.default_rng(33)
G0 = pd.read_parquet('data/spcellyear.parquet')
D0 = '/mnt/data2/leechuck/paper-g/f/climlink/data/'; taxa = pd.read_parquet(D0 + 'taxa.parquet'); cls = pd.read_csv(D0 + 'classes.tsv', sep='\t'); tc = pd.read_parquet(D0 + 'tc.parquet')
tx = pd.read_csv(os.path.expanduser('~/tmp/paper-d/flowering/data/obs-taxa.tsv'), sep='\t'); tx.columns = ['sp', 'taxon']
P = pd.read_parquet(D0 + 'pool.parquet').drop_duplicates('taxon').merge(tx, on='taxon').set_index('sp')
G0['fam'] = P.family.reindex(G0.sp).values; G0['fcy'] = pd.factorize(G0.fam.astype(str) + '_' + G0.cyr.astype(str))[0]
def demean(v, F, it=40):
    v = v.astype(float).copy()
    for _ in range(it):
        for f, n, c in F: v -= (np.bincount(f, v, n) / c)[f]
    return v
def FE(d, fes):
    out = []
    for f in fes: x = pd.factorize(d[f])[0]; n = x.max() + 1; out.append((x, n, np.maximum(np.bincount(x, minlength=n), 1)))
    return out
def ols(X, Y, blk):
    XtXi = np.linalg.pinv(X.T @ X); b = XtXi @ (X.T @ Y); u = Y - X @ b; c = pd.factorize(blk)[0]; nc_ = c.max() + 1
    s = np.column_stack([np.bincount(c, X[:, k] * u, nc_) for k in range(X.shape[1])]); V = XtXi @ (s.T @ s) @ XtXi * nc_ / (nc_ - 1); return b, np.sqrt(np.diag(V))
# labels: Series sp -> 1 / 0 (NaN = not in the comparison)
T = taxa[taxa.n_statements >= 10].merge(tx, on='taxon').drop_duplicates('sp').set_index('sp'); k_of = pd.Series(cls.k.values, index=cls.c.values)
t2sp = pd.Series(T.index.values, index=T.t.values); tcd = tc[tc.t.isin(t2sp.index)]
def flopo(cs):
    ks = [int(k_of[c]) for c in cs]; ob = 0
    for k in ks: ob |= int(cls.obits.iloc[k])
    has = set(t2sp.reindex(tcd.t[tcd.k.isin(ks)].unique()).values); lab = pd.Series(np.nan, index=T.index)
    lab[(T.obits.values.astype('int64') & ob) != 0] = 0.0; lab[lab.index.isin(has)] = 1.0; return lab
L = {'woody axes': flopo(['FLOPO:0900039']), 'hairy leaves': flopo(['FLOPO:0002367', 'FLOPO:0989175', 'FLOPO:0003160']), 'thorns': flopo(['FLOPO:0001761']), 'coriaceous leaves': flopo(['FLOPO:0989004', 'FLOPO:0980848', 'FLOPO:0992702'])}
ph = pd.read_csv('/mnt/data2/leechuck/paper-g/f/syndromes/data/photo_d3.tsv.gz', sep='\t', usecols=['taxon', 'trait', 'head', 'use', 'value']); ph = ph[(ph['head'] == 'held') & (ph.use == 1)].merge(tx, on='taxon')
hb = ph[ph.trait == 'habit'].drop_duplicates('sp').set_index('sp').value; sp_ = ph[ph.trait == 'spines'].drop_duplicates('sp').set_index('sp').value
IND = {'woody axes': {'WCVP life form': P.wc_woody.dropna().astype(float), 'photograph habit': hb.map({'tree': 1.0, 'shrub': 1.0, 'herb': 0.0}).dropna()}, 'thorns': {'photograph spines': sp_.map({'present': 1.0, 'absent': 0.0}).dropna()}}
rows = []
def run(check, name, d, lab, fes=('sc', 'cyr'), a='aT', y='y', extra=None, keep=True):
    h = lab.reindex(d.sp).values; m = ~np.isnan(h); d = d[m]; h = h[m]; av = d[a].values if isinstance(a, str) else a[m]; ok = ~np.isnan(av); d = d[ok]; h = h[ok]; av = av[ok]
    F = FE(d, list(fes)); xs = [d.D.values * av, h * av] + ([] if extra is None else [e.reindex(d.sp).fillna(0).values * av for e in extra])
    b, se = ols(np.column_stack([demean(x, F) for x in xs]), demean(d[y].values, F), d.blk.values)
    r = dict(check=check, contrast=name, est=b[1], lo=b[1] - 1.96 * se[1], hi=b[1] + 1.96 * se[1], z=b[1] / se[1], rows=len(d), species_with=int(d.sp[h > 0].nunique()), species_without=int(d.sp[h == 0].nunique()))
    if keep: rows.append(r); print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()}, flush=True)
    return r, b, se
W = G0[G0.D < -2]
for nm, lab in L.items():
    run('E2 as run', nm, W, lab); run('R1 model B', nm, W, lab, fes=('sc', 'cyr', 'sy')); run('R2 following year', nm, W, lab, a='aT1')
    for th in (-1, -2, -3, -4): run(f'R4 D < {th}', nm, G0[G0.D < th], lab)
    run('R5 flowering photographs', nm, W, lab, y='yf'); run('R5 other photographs', nm, W, lab, y='yo')
    for src, il in IND.get(nm, {}).items():
        run(f'R6 {src}', nm, W, il); run(f'R6 {src}, model B', nm, W, il, fes=('sc', 'cyr', 'sy')); run(f'R6 {src}, cold edge', nm, G0[G0.D > 2], il)
    run('R7 same family, cell and year', nm, W, lab, fes=('sc', 'fcy')); run('R7 same family, model B', nm, W, lab, fes=('sc', 'fcy', 'sy'))
    run('R9 dry years (rain below normal)', nm, W[W.aP < 0], lab); run('R9 wet years', nm, W[W.aP >= 0], lab)
    lo = [run('', nm, W[W.year != yr], lab, keep=False)[0] for yr in sorted(W.year.unique())]; e = [x['est'] for x in lo]; z = [x['z'] for x in lo]
    rows.append(dict(check='R10 one year left out: range', contrast=nm, est=float(np.mean(e)), lo=min(e), hi=max(e), z=min(z, key=abs))); print(rows[-1], flush=True)
# R8 joint model: species with all four labels known
J = pd.DataFrame(L).dropna(); d = W[W.sp.isin(J.index)]; F = FE(d, ['sc', 'cyr']); av = d.aT.values; xs = [d.D.values * av] + [J[c].reindex(d.sp).values * av for c in J.columns]
b, se = ols(np.column_stack([demean(x, F) for x in xs]), demean(d.y.values, F), d.blk.values)
for c, bb, ss in zip(J.columns, b[1:], se[1:]): rows.append(dict(check='R8 four classes in one model', contrast=c, est=bb, lo=bb - 1.96 * ss, hi=bb + 1.96 * ss, z=bb / ss, rows=len(d))); print(rows[-1], flush=True)
# R3 permuted years
V = W[['cell', 'year', 'aT']].drop_duplicates(['cell', 'year']); key = pd.MultiIndex.from_frame(W[['cell', 'year']])
perm = []
for q in range(200):
    Vq = V.copy(); Vq['a'] = Vq.groupby('cell').aT.transform(lambda s: rng.permutation(s.values)); aq = Vq.set_index(['cell', 'year']).a.reindex(key).values
    perm.append({nm: run('', nm, W, lab, a=aq, keep=False)[0]['z'] for nm, lab in L.items()})
    if q % 50 == 0: print('perm', q, flush=True)
Pm = pd.DataFrame(perm); obs = {r['contrast']: r['z'] for r in rows if r['check'] == 'E2 as run'}
for nm in L: rows.append(dict(check='R3 permuted years (200): sd of z, share |z| >= observed', contrast=nm, est=float(Pm[nm].mean()), lo=float(Pm[nm].std()), hi=float((Pm[nm].abs() >= abs(obs[nm])).mean()), z=obs[nm])); print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv('out/r_checks.tsv', sep='\t', index=False, float_format='%.5g')
