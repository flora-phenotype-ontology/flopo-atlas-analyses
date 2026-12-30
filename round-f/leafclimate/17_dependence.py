#!/usr/bin/env python
"""Uncertainty of the share of the margin slope reproduced by family membership (trees, flora values, family means from all
other species) under resampling designs that keep the species shared among countries and the lineages together:
  country      countries resampled (the design of 11_composition2.py)
  species      species resampled; a species enters every country it occurs in with its multiplicity; family means recomputed
  family       families resampled; all species of a family move together; family means recomputed
  family x country   both resampled in the same replicate
  group        the seven continental groups of countries resampled (block bootstrap), species resampled by family
and the point estimates with each continental group left out. The same for the southern offset among extratropical units.
-> out/composition_dependence.tsv"""
import numpy as np, pandas as pd
from lib import *
B = 1000; rng = np.random.default_rng(11)
M = load(); C = countries()
W = M[M.dicot & (M.woody == 1) & (M.tree == 1) & M.fl_untoothed.notna()]
S = pd.read_parquet('data/species_country.parquet'); S = S[S.country.isin(C.index) & S.taxon.isin(W.index)]
C = C[C.group != 'Antarctic'].copy(); C['group'] = C.group.fillna('unassigned'); S = S[S.country.isin(C.index)]
tax = W.index.values; y = W.fl_untoothed.values.astype(float); fam, fam_ix = np.unique(W.family.values, return_inverse=True)
tpos = pd.Series(np.arange(len(tax)), index=tax); cn = C.index.values; cpos = pd.Series(np.arange(len(cn)), index=cn)
st = tpos.reindex(S.taxon).values; sc = cpos.reindex(S.country).values
mat = C.mat.values; lat = C.lat.values; south = C.south_extra.values; grp = C.group.values; groups = sorted(set(grp))
nF, nC = len(fam), len(cn)

def estimate(ms, mc):
    """ms: multiplicity of each species; mc: multiplicity of each country."""
    fs = np.bincount(fam_ix, ms * y, nF); fn = np.bincount(fam_ix, ms, nF)
    ok = (fn[fam_ix] >= 2) & (ms > 0); e = np.where(ok, (fs[fam_ix] - y) / np.maximum(fn[fam_ix] - 1, 1), np.nan)
    m = np.where(ok, ms, 0.)[st]
    n = np.bincount(sc, m, nC); obs = np.bincount(sc, m * y[st], nC) / np.maximum(n, 1e-9); ex = np.bincount(sc, m * np.nan_to_num(e)[st], nC) / np.maximum(n, 1e-9)
    use = (n >= 30) & (mc > 0) & np.isfinite(mat); w = np.minimum(n, 300.) * mc
    bo = wls(mat[use], obs[use], w[use])[1]; be = wls(mat[use], ex[use], w[use])[1]
    x = use & (np.abs(lat) > 23.5); out = [bo, be, be / bo, use.sum()]
    if south[x].sum() >= 5:
        D = np.column_stack([mat[x], south[x]]); so = wls(D, obs[x], w[x])[2]; se = wls(D, ex[x], w[x])[2]; out += [so, se, se / so]
    else: out += [np.nan] * 3
    return np.array(out)

one_s, one_c = np.ones(len(tax)), np.ones(nC)
E = estimate(one_s, one_c)
def draw(n): return np.bincount(rng.integers(0, n, n), minlength=n).astype(float)
def by_family(): return draw(nF)[fam_ix]
def by_group():
    k = draw(len(groups)); return np.array([k[groups.index(g)] for g in grp])
designs = {'country': lambda: (one_s, draw(nC)), 'species': lambda: (draw(len(tax)), one_c), 'family': lambda: (by_family(), one_c),
           'family x country': lambda: (by_family(), draw(nC)), 'family x continental group': lambda: (by_family(), by_group())}
names = ['slope_observed', 'slope_expected', 'share', 'units', 'south_offset_observed', 'south_offset_expected', 'south_share']
rows = [dict(design='estimate', **{k: f'{v:.4f}' for k, v in zip(names, E)})]
for d, f in designs.items():
    bs = []
    for _ in range(B):
        try: bs.append(estimate(*f()))
        except Exception: pass
    bs = np.array(bs); lo, hi = np.nanpercentile(bs, 2.5, 0), np.nanpercentile(bs, 97.5, 0)
    rows.append(dict(design=d, replicates=len(bs), south_replicates=int(np.isfinite(bs[:, 6]).sum()), **{k: f'{a:.4f} to {b:.4f}' for k, a, b in zip(names, lo, hi)}))
for g in groups:
    e = estimate(one_s, (grp != g).astype(float)); rows.append(dict(design='without ' + g, **{k: f'{v:.4f}' for k, v in zip(names, e)}))
R = pd.DataFrame(rows); R.to_csv('out/composition_dependence.tsv', sep='\t', index=False)
pd.set_option('display.width', 250); print(R.to_string())
