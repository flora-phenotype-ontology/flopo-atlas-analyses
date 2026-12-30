#!/usr/bin/env python
"""H5: spinescence against large-herbivore richness (PHYLACINE; current and present-natural) of the native range.
Species-level logistic models with family and flora-source fixed effects; errors clustered by WCVP region (level 2) and by
genus; legacy test (current richness and lost richness together); subsets; placebo trait; permutation of the herbivore
values among botanical countries within continents. Output out/herb_models.tsv, out/herb_perm.tsv, out/herb_country.tsv"""
import warnings, numpy as np, pandas as pd, statsmodels.api as sm
warnings.filterwarnings('ignore')
rng = np.random.default_rng(2)
M = pd.read_parquet('data/species2.parquet')
A = pd.read_parquet('data/areas.parquet')
Hc = pd.read_csv('out/herbivores_by_country.tsv', sep='\t')
HV = [c for c in Hc.columns if c not in ('area', 'cells')]
def species_means(Hc_):
    return A.merge(Hc_, on='area', how='left').groupby('taxon')[HV].mean()
M = M.join(species_means(Hc))
for t in ('10', '100', '1000'):
    for k in ('union', 'mean'): M[f'lost{t}_{k}'] = M[f'pn{t}_{k}'] - M[f'cur{t}_{k}']
M['woody'] = M.fl_woody.fillna(M.cu_woody).fillna(M.wc_woody)
M['lognveg'] = np.log10(M.cw_nveg.clip(lower=1))
OLD = ['AFRICA', 'ASIA-TEMPERATE', 'ASIA-TROPICAL', 'EUROPE']

def design(d, xs, fes):
    X = d[xs].astype(float).copy()
    for fe in fes:
        v = d[fe].astype(str); keep = v.map(v.value_counts()) >= 20
        dm = pd.get_dummies(v.where(keep, '_other'), prefix=fe, drop_first=True, dtype=float); X = pd.concat([X, dm], axis=1)
    return sm.add_constant(X)
def fit(d, y, xs, fes, tag, rows, sub):
    if (tag, sub, y) in DONE: return
    try: fit0(d, y, xs, fes, tag, rows, sub)
    except MemoryError as e: print('MEMORY', tag, sub, y, flush=True)
def fit0(d, y, xs, fes, tag, rows, sub):
    d = d.dropna(subset=[y] + xs + ['region']).copy()
    # families without variation in y carry no information in a fixed-effect logit
    fam = d.groupby('family')[y].agg(['mean', 'size']); d = d[d.family.isin(fam.index[(fam['mean'] > 0) & (fam['mean'] < 1)])]
    if len(d) < 300: return
    X = design(d, xs, fes)
    X = X.loc[:, X.std() > 0].assign(const=1.0)
    try:
        m = sm.Logit(d[y].values, X).fit(disp=0, maxiter=300, method='lbfgs')
    except Exception as e:
        print('fail', tag, sub, e); return
    Xv = X.values; ph = np.asarray(m.predict(X)); sc = Xv * (d[y].values - ph)[:, None]; bread = np.linalg.pinv(Xv.T @ (Xv * (ph * (1 - ph))[:, None]))
    def cl(groups):
        g = pd.factorize(groups)[0]; S = np.zeros((g.max() + 1, Xv.shape[1])); np.add.at(S, g, sc)
        return pd.Series(np.sqrt(np.diag(bread @ (S.T @ S) @ bread)), index=X.columns)
    class V: pass
    V1 = V(); V1.params = m.params; V1.bse = cl(d.region); V2 = V(); V2.bse = cl(d.genus)
    for x in xs:
        b = V1.params[x]; rows.append(dict(model=tag, subset=sub, outcome=y, term=x, n=len(d), n_pos=int(d[y].sum()), families=d.family.nunique(), regions=d.region.nunique(),
                                          coef=b, se_region=V1.bse[x], se_genus=V2.bse[x], OR=np.exp(b), OR_lo=np.exp(b - 1.96 * V1.bse[x]), OR_hi=np.exp(b + 1.96 * V1.bse[x])))
    r = [r for r in rows if r['model'] == tag and r['subset'] == sub and r['outcome'] == y]
    print(tag, sub, y, len(d), ' '.join(f"{q['term']}={q['OR']:.2f}({q['OR_lo']:.2f},{q['OR_hi']:.2f})" for q in r), flush=True)

def z(d, cols, ref):                      # all herbivore terms in units of the SD of present-natural richness
    for c in cols: d['z_' + c] = d[c] / ref
import os
rows = pd.read_csv('out/herb_models.tsv', sep='\t').to_dict('records') if os.path.exists('out/herb_models.tsv') else []
DONE = {(r['model'], r['subset'], r['outcome']) for r in rows}
LAYERS = [('cw_spiny', ['family', 'cw_source'], ['lognveg']), ('cw_spiny_stem', ['family', 'cw_source'], ['lognveg']), ('cu_spiny', ['family'], []), ('ph_spiny', ['family'], []), ('ph_spiny_hi', ['family'], []),
          ('fl_opposite', ['family'], [])]
for t, k in (('10', 'union'), ('10', 'mean'), ('100', 'union'), ('1000', 'union'), ('1000', 'mean')):
    pn, cur, lost = f'pn{t}_{k}', f'cur{t}_{k}', f'lost{t}_{k}'
    D = M.copy(); ref = D[pn].std(); z(D, [pn, cur, lost], ref)
    for y, fes, extra in LAYERS:
        subsets = {'all': D, 'old world': D[D.continent.isin(OLD)], 'new world and australasia': D[~D.continent.isin(OLD)], 'woody': D[D.woody == 1], 'herbaceous': D[D.woody == 0],
                   'mainland only': D[D.island == 'mainland']}
        if (t, k) != ('10', 'union'):
            subsets = {'all': D}
            if y in ('ph_spiny_hi', 'fl_opposite', 'cw_spiny_stem'): continue
        for sub, d in subsets.items():
            clim = ['logmap', 'mat'] + extra
            fit(d, y, ['z_' + pn], fes, f'A noclimate pn{t}_{k}', rows, sub)
            fit(d, y, ['z_' + pn] + clim, fes, f'B pn{t}_{k}', rows, sub)
            fit(d, y, ['z_' + cur] + clim, fes, f'C cur{t}_{k}', rows, sub)
            fit(d, y, ['z_' + cur, 'z_' + lost] + clim, fes, f'D legacy {t}_{k}', rows, sub)
            if sub == 'all' and y in ('cw_spiny', 'ph_spiny'):
                fit(d, y, ['z_' + pn] + clim + ['woody'], fes, f'E with woody pn{t}_{k}', rows, sub)
        pd.DataFrame(rows).to_csv('out/herb_models.tsv', sep='\t', index=False, float_format='%.4f')

