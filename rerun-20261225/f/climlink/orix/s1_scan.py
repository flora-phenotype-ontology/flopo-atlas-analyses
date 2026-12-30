#!/usr/bin/env python
"""Phenome-wide scans of the response of flowering to temperature (plan: hypotheses.md S1, S2).
usage: s1_scan.py DATA OUT VARIANT [--min 40]
One row per class and variant: difference of the response (days per degree C; days per unit of the scanned variable) between
species with the class and described species without it. Model within species x cell; errors two-way clustered (block x
year, species). Classes: FLOPO classes with inferred superclasses (tc.parquet), flora labels trait=value, predicted
trait=value on species without a flora label of the trait."""
import argparse, os, numpy as np, pandas as pd
from scipy import stats
ap = argparse.ArgumentParser(); ap.add_argument('data'); ap.add_argument('out'); ap.add_argument('variant'); ap.add_argument('--min', type=int, default=40); a = ap.parse_args()
D = a.data.rstrip('/') + '/'
VAR = {  # name: (table, y, scanned variable, other base columns, regions, absorb family, shuffle)
 'photo_onset':        ('photo', 'q10', 'anomT', ['anomP', 'yr', 'logn', 'logeff'], ['NAm', 'Eur', 'EAs'], False, False),
 'photo_onset_family': ('photo', 'q10', 'anomT', ['anomP', 'yr', 'logn', 'logeff'], ['NAm', 'Eur', 'EAs'], True, False),
 'photo_onset_NAm':    ('photo', 'q10', 'anomT', ['anomP', 'yr', 'logn', 'logeff'], ['NAm'], False, False),
 'photo_onset_Eur':    ('photo', 'q10', 'anomT', ['anomP', 'yr', 'logn', 'logeff'], ['Eur'], False, False),
 'photo_end':          ('photo', 'q90', 'anomT', ['anomP', 'yr', 'logn', 'logeff'], ['NAm', 'Eur', 'EAs'], False, False),
 'photo_median':       ('photo', 'med', 'anomT', ['anomP', 'yr', 'logn', 'logeff'], ['NAm', 'Eur', 'EAs'], False, False),
 'photo_placebo':      ('photo', 'q10', 'anomT', ['anomP', 'yr', 'logn', 'logeff'], ['NAm', 'Eur', 'EAs'], False, True),
 'photo_winter':       ('photo', 'q10', 'aTwin', ['anomT', 'anomP', 'yr', 'logn', 'logeff'], ['NAm', 'Eur', 'EAs'], False, False),
 'photo_rain_dry':     ('photo', 'q10', 'anomP', ['anomT', 'yr', 'logn', 'logeff'], 'dry', False, False),
 'sheet_day':          ('sheet', 'rel', 'anomT', ['anomP', 'yr'], ['NAm', 'Eur', 'EAs'], False, False),
 'sheet_day_family':   ('sheet', 'rel', 'anomT', ['anomP', 'yr'], ['NAm', 'Eur', 'EAs'], True, False),
}
tab, Y, V, BASE, REG, FAM, SHUF = VAR[a.variant]
z = pd.read_parquet(D + f'units_{tab}.parquet')
if REG == 'dry': z = z[z.annP < 750]
else: z = z[z.region.isin(REG)]
z = z.dropna(subset=[Y, V] + BASE + ['taxon']).copy()
z['gid'] = pd.factorize(z.gid)[0]; z = z[z.groupby('gid')[V].transform('size') >= 2].copy(); z['gid'] = pd.factorize(z.gid)[0]
if SHUF:   # temperature shuffled among the years of a unit
    rng = np.random.default_rng(int(os.environ.get('PSEED', 7))); o = np.lexsort((rng.random(len(z)), z.gid.values)); s = np.argsort(z.gid.values, kind='stable'); v = z[V].values.copy(); v[s] = z[V].values[o]; z[V] = v
gid = z.gid.values; ng = gid.max() + 1; cnt = np.bincount(gid, minlength=ng).astype(float)
def dm(v): v = np.asarray(v, float); return v - (np.bincount(gid, v, ng) / cnt)[gid]
sp_names, spc = np.unique(z.taxon.values, return_inverse=True); nS = len(sp_names)
by = pd.factorize(z.by)[0]; both = pd.factorize(pd.Series(by).astype(str) + '_' + pd.Series(spc).astype(str))[0]
nb, ns, ni = by.max() + 1, nS, both.max() + 1
vd = dm(z[V].values); y = dm(z[Y].values)
# controls: base columns, and the scanned variable by flowering date, growth form and cell climate
C = [dm(z[c].values) for c in BASE]
bins = pd.cut(z.cday, [0, 120, 150, 180, 210, 366], right=False, labels=False).values
for k in (0, 1, 3, 4): C.append(vd * (bins == k))
for c in ('woody', 'annual'): C.append(vd * (z[c].values == 1)); C.append(vd * np.isnan(z[c].values.astype(float)))
for c in ('Tpre', 'sdT'):
    w = z[c].values.astype(float); C.append(vd * np.nan_to_num((w - np.nanmean(w)) / np.nanstd(w)))
fam = pd.factorize(z.family.fillna('?'))[0]; nf = fam.max() + 1; sxx = np.bincount(fam, vd * vd, nf); sxx = np.where(sxx > 0, sxx, 1.)
def absorb(c): return c - (np.bincount(fam, vd * c, nf) / sxx)[fam] * vd if FAM else c
if FAM: y = absorb(y); C = [absorb(c) for c in C]
else: C.append(vd)
C = np.column_stack(C); C = C[:, C.std(0) > 1e-9]; Q, _ = np.linalg.qr(C); yr_ = y - Q @ (Q.T @ y)
def meat(X, u, g, n):
    s = np.column_stack([np.bincount(g, X[:, j] * u, n) for j in range(X.shape[1])]); return s.T @ s * n / (n - 1)
def contrast(has, ref):
    """has, ref: boolean over species. Others get their own slope."""
    cols = [vd * has[spc]]; oth = ~(has | ref)
    if oth[spc].any(): cols.append(vd * oth[spc])
    X = np.column_stack([absorb(c) for c in cols]); X = X - Q @ (Q.T @ X)
    if X[:, 0].std() < 1e-9: return None
    XtXi = np.linalg.pinv(X.T @ X); b = XtXi @ (X.T @ yr_); u = yr_ - X @ b
    Vb = XtXi @ meat(X, u, by, nb) @ XtXi; Vs = XtXi @ meat(X, u, spc, ns) @ XtXi; Vi = XtXi @ meat(X, u, both, ni) @ XtXi
    v = Vb[0, 0] + Vs[0, 0] - Vi[0, 0]; v = v if v > 0 else max(Vb[0, 0], Vs[0, 0]); return b[0], v ** .5
# class memberships over the species of this table
taxa = pd.read_parquet(D + 'taxa.parquet').set_index('taxon'); cls = pd.read_csv(D + 'classes.tsv', sep='\t'); tc = pd.read_parquet(D + 'tc.parquet')
sidx = pd.Series(np.arange(nS), index=sp_names); tt = taxa.reindex(sp_names); t2s = pd.Series(np.arange(nS), index=tt.t.values)[lambda s: s.index.notna()]
tc = tc[tc.t.isin(t2s.index)]; tc['s'] = t2s.reindex(tc.t).values.astype(int)
described = (tt.n_statements.fillna(0).values >= 10); obits = tt.obits.fillna(0).astype('int64').values
rows = []
def run(kind, cid, label, has, ref):
    nh, nr = int(has.sum()), int(ref.sum())
    if nh < a.min or nr < a.min: return
    r = contrast(has, ref)
    if r is None: return
    rows.append(dict(variant=a.variant, kind=kind, cls=cid, label=label, est=r[0], se=r[1], n_has=nh, n_ref=nr))
for k, g in tc.groupby('k'):
    has = np.zeros(nS, bool); has[g.s.values] = True
    if has.sum() < a.min: continue
    c = cls.iloc[k]; ref = described & ((obits & int(c.obits)) != 0) & ~has; run('flopo', c.c, c.label, has, ref)
print('flopo classes', len(rows), flush=True)
L = pd.read_parquet(D + 'labels.parquet'); L = L[L.taxon.isin(sidx.index)]; L['s'] = sidx.reindex(L.taxon).values
lab_species = {}
for tr, g in L.groupby('trait'):
    lab = np.zeros(nS, bool); lab[g.s.values] = True; lab_species[tr] = lab
    vals = sorted({v for al in g.allowed.astype(str) for v in al.split('|')})
    for v in vals:
        has = np.zeros(nS, bool); has[g.s.values[[v in al.split('|') for al in g.allowed.astype(str)]]] = True; run('label', f'{tr}={v}', f'{tr}={v}', has, lab & ~has)
P = pd.read_parquet(D + 'pred.parquet'); P = P[P.taxon.isin(sidx.index) & P.flora_value.isna() & (P.expected_accuracy >= 0.7)]; P['s'] = sidx.reindex(P.taxon).values
for tr, g in P.groupby('trait'):
    g = g[~lab_species.get(tr, np.zeros(nS, bool))[g.s.values]]; pr = np.zeros(nS, bool); pr[g.s.values] = True
    for v, h in g.groupby('value'):
        has = np.zeros(nS, bool); has[h.s.values] = True; run('pred', f'{tr}={v}', f'{tr}={v}', has, pr & ~has)
R = pd.DataFrame(rows); R['p'] = 2 * stats.norm.sf(np.abs(R.est / R.se)); R['units'] = len(z); R['species'] = nS
R.to_csv(f'{a.out.rstrip("/")}/scan_{a.variant}' + (('_' + os.environ['PSEED']) if SHUF and 'PSEED' in os.environ else '') + '.tsv', sep='\t', index=False, float_format='%.5g')
print(a.variant, 'units', len(z), 'species', nS, 'classes', R.kind.value_counts().to_dict(), 'p<0.001:', int((R.p < 1e-3).sum()), flush=True)
