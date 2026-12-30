import numpy as np, pandas as pd
exec(open('c5_leaf.py').read().split("S0 = slopes(G)")[0])
def detr(d, col):
    g = pd.factorize(d.sc)[0]; n = g.max() + 1; c = np.bincount(g, minlength=n); t = d.year.values - (np.bincount(g, d.year.values, n) / c)[g]; v = d[col].values - (np.bincount(g, d[col].values, n) / c)[g]
    return v - t * (np.bincount(g, t * v, n) / np.maximum(np.bincount(g, t * t, n), 1e-9))[g]
G2 = G.copy(); G2['y'] = detr(G, 'y'); G2['aT'] = detr(G, 'aT'); G2['yr'] = G.year.astype(float)
for nm in LAB:
    test('V9 trends per species and cell removed', nm, slopes(G2)); test('V9 calendar year in place of the anomaly (per year)', nm, slopes(G2.assign(y=G.y, aT=G.aT), ('yr',)))
pd.DataFrame(rows).to_csv('out/v_leaf_trend.tsv', sep='\t', index=False, float_format='%.5g')
