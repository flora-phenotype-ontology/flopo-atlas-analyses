#!/usr/bin/env python
"""Unit tables for the scans, as used by paper-f/traitsens: photographs (species x cell x season year) and flowering sheets.
Also: species pool with range climate, flora labels, predictions, trend table, sheets by cell and decade.
-> data/units_photo.parquet, units_sheet.parquet, pool.parquet, labels.parquet, pred.parquet, trend.parquet, sheetdec.parquet"""
import sys, numpy as np, pandas as pd
sys.dont_write_bytecode = True; sys.path.insert(0, '/mnt/data2/leechuck/paper-g/f/traitsens'); sys.path.insert(0, '/mnt/data1/leechuck/paper-e/herb')
import tlib, phenlib
g = tlib.load(); keep = ['sp', 'taxon', 'family', 'genus', 'gid', 'by', 'lat', 'lon', 'region', 'py', 'q10', 'med', 'q90', 'anomT', 'anomP', 'yr', 'logn', 'logeff', 'cday', 'Tpre', 'sdT', 'woody', 'annual', 'aTwin', 'Twin', 'annP', 'n_statements']
g[keep].to_parquet('data/units_photo.parquet', index=False); print('photo units', len(g), g.sp.nunique(), g.region.value_counts().to_dict(), flush=True)
K = ['spk', 'cy', 'cx']
D = pd.read_parquet(phenlib.H + 'sheets.parquet', columns=['spk', 'species', 'family', 'lat', 'lon', 'year', 'doy', 'fl'])
S = D[D.lat.notna() & (D.year >= 1902) & (D.year <= 2024)].copy(); S['cy'] = np.floor(S.lat / 2).astype('int16'); S['cx'] = np.floor(S.lon / 2).astype('int16'); S['dec'] = (S.year // 10) * 10
# sheets by cell and decade: distinct species, mean annual temperature of the decade from CRU (0.5-degree cell of the 2-degree cell centre)
sd = S.groupby(['cy', 'cx', 'dec', 'species']).size().rename('n').reset_index()
T, P, cT, cP = phenlib.climate(); cells = sd[['cy', 'cx']].drop_duplicates(); rows = []
for cy, cx in cells.values:
    i0 = int((cy * 2 + 90) * 2); j0 = int((cx * 2 + 180) * 2); blk = np.asarray(T[:, max(i0, 0):i0 + 4, max(j0, 0):j0 + 4], dtype=float)
    if not np.isfinite(blk).any(): continue
    m = np.nanmean(blk.reshape(blk.shape[0], -1), axis=1); yr = m[:1500 // 12 * 12].reshape(-1, 12).mean(1)
    for d in range(1900, 2030, 10):
        a, b = max(d, 1901) - 1901, min(d + 10, 2026) - 1901
        if b > a: rows.append((cy, cx, d, float(np.nanmean(yr[a:b]))))
ct = pd.DataFrame(rows, columns=['cy', 'cx', 'dec', 'tdec']); sd = sd.merge(ct, on=['cy', 'cx', 'dec']); sd.to_parquet('data/sheetdec.parquet', index=False); print('sheet cell-decade-species', len(sd), flush=True)
D = S[S.fl == 1].copy(); D['yr'] = (D.year - 1970) / 10.0
g = phenlib.anomalies(D.merge(phenlib.centre(D, K, 5), on=K), 3, 0); g = g[g.conc >= .5].copy(); g['lat2'] = g.cy * 2 + 1
g['gid'] = g.groupby(K).ngroup().values; g = g[g.groupby('gid').rel.transform('size') >= 2].copy(); g['by'] = phenlib.block_year(g); g['sp'] = g.spk
g['cday'] = np.where(g.lat2 < 0, (g.cen + 182.5) % 365, g.cen); g['Tpre'] = g.normT; g['sdT'] = g.groupby('gid').anomT.transform('std')
t = pd.read_csv('/mnt/data2/leechuck/paper-g/f/traitsens/data/traits_herb.tsv', sep='\t', low_memory=False, usecols=['sp', 'taxon', 'genus', 'woody', 'annual', 'n_statements']); g = g.merge(t, on='sp', how='left')
g['region'] = np.where((g.lat2 >= 30) & (g.lat2 < 65), np.where(g.lon < -30, 'NAm', np.where(g.lon < 60, 'Eur', 'EAs')), 'other')
g[['sp', 'taxon', 'species', 'family', 'genus', 'gid', 'by', 'lat2', 'lon', 'region', 'year', 'rel', 'anomT', 'anomP', 'yr', 'cday', 'Tpre', 'sdT', 'woody', 'annual', 'n_statements']].to_parquet('data/units_sheet.parquet', index=False)
print('sheet rows', len(g), g.sp.nunique(), g.region.value_counts().to_dict(), flush=True)
M = pd.read_parquet('/mnt/data2/leechuck/paper-g/e/macro/data/master.parquet', columns=['taxon', 'family', 'genus', 'mat', 'logmap', 'abslat', 'continent', 'region', 'tropshare', 'wc_woody', 'wc_annual', 'n_areas']); M = M if 'taxon' in M.columns else M.reset_index(); assert 'taxon' in M.columns; M.to_parquet('data/pool.parquet', index=False); print('pool', len(M), M.continent.value_counts().to_dict(), flush=True)
TV = '/mnt/data1/leechuck/paper-g/repo/local-corpora/trait-vision/'
L = pd.read_csv(TV + 'labels-v6.tsv', sep='\t', usecols=['taxon', 'family', 'trait', 'allowed']); L.to_parquet('data/labels.parquet', index=False)
Pd = pd.read_csv('/mnt/data2/leechuck/paper-g/predicted/predicted-traits.tsv.gz', sep='\t', usecols=['taxon', 'family', 'trait', 'value', 'evidence', 'expected_accuracy', 'confidence', 'flora_value']); Pd.to_parquet('data/pred.parquet', index=False); print('labels', len(L), 'pred', len(Pd), flush=True)
W = pd.read_parquet('/mnt/data2/leechuck/paper-g/f/winners/spcell.parquet'); sp = pd.read_csv('/mnt/data2/leechuck/paper-g/f/winners/species.tsv', sep='\t', usecols=['sp', 'taxon', 'family', 'genus']); W = W.merge(sp, on='sp')
C = pd.read_parquet('/mnt/data2/leechuck/paper-g/f/winners/cells.parquet'); W = W.merge(C, on=['cy', 'cx'])
A = np.load('/mnt/data2/leechuck/paper-g/e/sens/data/cru2_tmp.npy'); ny = A.shape[0] // 12; y0 = 2026 - ny; ann = A.reshape(ny, 12, 90, 180).mean(1); print('cru2 years', y0, 'to', y0 + ny - 1)
e = ann[2015 - y0:2020 - y0].mean(0); l = ann[2022 - y0:2026 - y0].mean(0); b = ann[1991 - y0:2021 - y0].mean(0)
iy = (W.cy.values + 45).clip(0, 89); ix = (W.cx.values + 90).clip(0, 179); W['dT'] = (l - e)[iy, ix]; W['Tcell'] = b[iy, ix]
W.to_parquet('data/trend.parquet', index=False); print('trend rows', len(W), 'dT quantiles', W.drop_duplicates(['cy', 'cx']).dT.quantile([.05, .5, .95]).round(2).to_dict(), flush=True)
