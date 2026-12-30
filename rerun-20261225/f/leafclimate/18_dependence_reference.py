#!/usr/bin/env python
"""Paired comparison under resampling of lineages: the share of the margin slope reproduced by family membership minus the
share reproduced when the species' own range temperature takes the place of the margin (lambda of 12_benchmark.py, the share
expected when the margin follows only the temperature of the species). Trees and all woody dicots, flora values, species with a range temperature.
Both shares are computed in the same replicate. -> out/composition_dependence_reference.tsv"""
import numpy as np, pandas as pd
from lib import *
B = 1000; rng = np.random.default_rng(12)
M = load(); C = countries(); C = C[C.group != 'Antarctic'].copy(); C['group'] = C.group.fillna('unassigned')
S0 = pd.read_parquet('data/species_country.parquet'); rows_all = []
for growth, sel in (('tree', M.tree == 1), ('woody', M.woody == 1)):
    W = M[M.dicot & (M.woody == 1) & sel & M.fl_untoothed.notna() & M.mat.notna()]
    S = S0[S0.country.isin(C.index) & S0.taxon.isin(W.index)]
    tax = W.index.values; Y = {'margin': W.fl_untoothed.values.astype(float), 'temperature': W.mat.values.astype(float)}
    fam, fam_ix = np.unique(W.family.values, return_inverse=True); nF = len(fam); cn = C.index.values; nC = len(cn)
    st = pd.Series(np.arange(len(tax)), index=tax).reindex(S.taxon).values; sc = pd.Series(np.arange(nC), index=cn).reindex(S.country).values
    mat = C.mat.values; lat = C.lat.values; south = C.south_extra.values; grp = C.group.values; groups = sorted(set(grp))
    def shares(ms, mc):
        out = []
        for y in Y.values():
            fs = np.bincount(fam_ix, ms * y, nF); fn = np.bincount(fam_ix, ms, nF)
            ok = (fn[fam_ix] >= 2) & (ms > 0); e = np.where(ok, (fs[fam_ix] - y) / np.maximum(fn[fam_ix] - 1, 1), 0.)
            m = np.where(ok, ms, 0.)[st]; n = np.bincount(sc, m, nC)
            obs = np.bincount(sc, m * y[st], nC) / np.maximum(n, 1e-9); ex = np.bincount(sc, m * e[st], nC) / np.maximum(n, 1e-9)
            use = (n >= 30) & (mc > 0) & np.isfinite(mat); w = np.minimum(n, 300.) * mc
            out.append(wls(mat[use], ex[use], w[use])[1] / wls(mat[use], obs[use], w[use])[1])
            x = use & (np.abs(lat) > 23.5)
            if south[x].sum() >= 5:
                D = np.column_stack([mat[x], south[x]]); out.append(wls(D, ex[x], w[x])[2] / wls(D, obs[x], w[x])[2])
            else: out.append(np.nan)
        return np.array([out[0], out[2], out[0] - out[2], out[1], out[3], out[1] - out[3]])
    names = ['share_margin', 'share_temperature', 'difference', 'south_share_margin', 'south_share_temperature', 'south_difference']
    one_s, one_c = np.ones(len(tax)), np.ones(nC)
    def draw(n): return np.bincount(rng.integers(0, n, n), minlength=n).astype(float)
    def by_family(): return draw(nF)[fam_ix]
    def by_group():
        k = draw(len(groups)); return np.array([k[groups.index(g)] for g in grp])
    designs = {'country': lambda: (one_s, draw(nC)), 'species': lambda: (draw(len(tax)), one_c), 'family': lambda: (by_family(), one_c),
               'family x country': lambda: (by_family(), draw(nC)), 'family x continental group': lambda: (by_family(), by_group())}
    E = shares(one_s, one_c); rows = rows_all; rows.append(dict(growth=growth, design='estimate', species=len(tax), families=nF, **{k: f'{v:.3f}' for k, v in zip(names, E)}))
    for d, f in designs.items():
        bs = []
        for _ in range(B):
            try: bs.append(shares(*f()))
            except Exception: pass
        bs = np.array(bs); lo, hi = np.nanpercentile(bs, 2.5, 0), np.nanpercentile(bs, 97.5, 0)
        rows.append(dict(growth=growth, design=d, replicates=len(bs), share_of_replicates_difference_positive=f'{np.nanmean(bs[:, 2] > 0):.3f}', **{k: f'{a:.3f} to {b:.3f}' for k, a, b in zip(names, lo, hi)}))
R = pd.DataFrame(rows_all); R.to_csv('out/composition_dependence_reference.tsv', sep='\t', index=False)
pd.set_option('display.width', 280); print(R.to_string())
