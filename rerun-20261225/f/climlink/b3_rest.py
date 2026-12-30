import sys, numpy as np, pandas as pd
Pd = pd.read_csv('tsv/predicted-traits.tsv.gz', sep='\t', usecols=['taxon', 'family', 'trait', 'value', 'evidence', 'expected_accuracy', 'confidence', 'flora_value']); Pd.to_parquet('data/pred.parquet', index=False); print('pred', len(Pd), Pd.flora_value.isna().sum(), flush=True)
W = pd.read_parquet('/mnt/data2/leechuck/paper-g/f/winners/spcell.parquet'); sp = pd.read_csv('/mnt/data2/leechuck/paper-g/f/winners/species.tsv', sep='\t', usecols=['sp', 'taxon', 'family', 'genus']); W = W.merge(sp, on='sp')
C = pd.read_parquet('/mnt/data2/leechuck/paper-g/f/winners/cells.parquet'); W = W.merge(C, on=['cy', 'cx'])
A = np.load('/mnt/data2/leechuck/paper-g/e/sens/data/cru2_tmp.npy'); ny = A.shape[0] // 12; y0 = 2026 - ny; ann = A.reshape(ny, 12, 90, 180).mean(1); print('cru2 years', y0, 'to', y0 + ny - 1)
e = ann[2015 - y0:2020 - y0].mean(0); l = ann[2022 - y0:2026 - y0].mean(0); b = ann[1991 - y0:2021 - y0].mean(0)
iy = (W.cy.values + 45).clip(0, 89); ix = (W.cx.values + 90).clip(0, 179); W['dT'] = (l - e)[iy, ix]; W['Tcell'] = b[iy, ix]
W.to_parquet('data/trend.parquet', index=False); print('trend rows', len(W), 'dT quantiles', W.drop_duplicates(['cy', 'cx']).dT.quantile([.05, .5, .95]).round(2).to_dict(), flush=True)
