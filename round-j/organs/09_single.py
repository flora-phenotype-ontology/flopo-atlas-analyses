"""Robustness: one flora at a time (pairs inside the flora, no noise ceiling), and the subsets. Trait set: the traits of the main analysis (wide filter).
-> out/robust_single.tsv, out/robust_subsets.tsv"""
import numpy as np, pandas as pd
from lib import W
rng = np.random.default_rng(3); M = pd.read_csv(W + 'out/traits_wide.tsv', sep='\t', index_col=0); M = M[M.ok]
def fit(d, y):
    qd = pd.get_dummies(d.qt, drop_first=True).astype(float).values; X = np.column_stack([np.ones(len(d)), d.repro.values, qd, d.rarity.values]); yv = d[y].values; m = np.isfinite(yv); X = X[m]; yv = yv[m]
    X = X[:, X.std(0) + (np.arange(X.shape[1]) == 0) > 0]
    b = np.linalg.lstsq(X, yv, rcond=None)[0][1]; bs = []
    for _ in range(1000): k = rng.integers(0, len(yv), len(yv)); bs.append(np.linalg.lstsq(X[k], yv[k], rcond=None)[0][1])
    return b, np.percentile(bs, 2.5), np.percentile(bs, 97.5), len(yv)
rows = []
for tag, name in (('foc', 'Flora of China'), ('fna', 'Flora of North America'), ('ftea', 'Flora of Tropical East Africa'), ('naf', 'North American Flora (NYBG)'), ('fdac', "Flore d'Afrique centrale"), ('wfo', 'World Flora Online (aggregator)')):
    S = pd.read_csv(W + f'out/signal_{tag}.tsv', sep='\t', index_col=0); d = M[['qt', 'repro', 'rarity', 'organ']].join(S[['r_G', 'r_F', 'n_rec', 'pairs_G', 'pairs_F']], how='inner'); d = d[(d.n_rec >= 1000) & (d.pairs_G >= 2000)]
    for y, lab in (('r_G', 'same genus, uncorrected'), ('r_F', 'same family, uncorrected')):
        b, lo, hi, n = fit(d, y); rows.append(dict(flora=name, measure=lab, vegetative=d[d.repro == 0][y].mean(), reproductive=d[d.repro == 1][y].mean(), diff_equal_type=b, lo=lo, hi=hi, traits=n))
# the same uncorrected measure in the main run for comparison
for y, lab in (('r_G', 'same genus, uncorrected'), ('r_F', 'same family, uncorrected'), ('sG', 'same genus, corrected'), ('sF', 'same family, corrected')):
    b, lo, hi, n = fit(M, y); rows.append(dict(flora='all floras, pairs across floras', measure=lab, vegetative=M[M.repro == 0][y].mean(), reproductive=M[M.repro == 1][y].mean(), diff_equal_type=b, lo=lo, hi=hi, traits=n))
R = pd.DataFrame(rows); R.to_csv(W + 'out/robust_single.tsv', sep='\t', index=False, float_format='%.3f'); pd.set_option('display.width', 200); print(R.round(3).to_string())
rows = []
for tag, name in (('main', 'main'), ('overall', 'standardised over all records'), ('coarse', 'scoring universe organ group x quality kind'), ('twoflora', 'species described by two floras only'), ('monocot', 'monocots'), ('nonmonocot', 'all but monocots'), ('woody', 'woody'), ('herb', 'herbaceous')):
    try: S = pd.read_csv(W + (f'out/traits_wide.tsv' if tag == 'main' else f'out/subsets/traits_{tag}_wide.tsv'), sep='\t', index_col=0)
    except FileNotFoundError: print('missing', tag); continue
    d = S[S.ok]
    for y, lab in (('sG', 'between genera r_G/r_S'), ('sF', 'between families r_F/r_S'), ('r_S', 'noise ceiling r_S')):
        b, lo, hi, n = fit(d, y); rows.append(dict(run=name, measure=lab, vegetative=d[d.repro == 0][y].mean(), reproductive=d[d.repro == 1][y].mean(), diff_equal_type=b, lo=lo, hi=hi, traits=n))
R = pd.DataFrame(rows); R.to_csv(W + 'out/robust_subsets.tsv', sep='\t', index=False, float_format='%.3f'); print(R.round(3).to_string()); print('intervals: traits resampled (1000)')
