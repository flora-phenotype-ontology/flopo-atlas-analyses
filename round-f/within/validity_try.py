import numpy as np, pandas as pd
D = pd.read_csv('data/try_within.tsv.gz', sep='\t', header=None, names=['k', 'obs', 'id', 'val', 'x', 'ds', 'risk'], low_memory=False)
A = D[D.k == 'A']; A = A[A.id.isin([59, 60])].copy(); A['val'] = pd.to_numeric(A.val, errors='coerce')
ll = A.dropna(subset=['val']).pivot_table(index='obs', columns='id', values='val', aggfunc='first').rename(columns={59: 'lat', 60: 'lon'}).dropna()
T = D[D.k == 'T'].copy(); T['val'] = pd.to_numeric(T.val, errors='coerce'); T['risk'] = pd.to_numeric(T.risk, errors='coerce')
T = T[(T.val > 0) & ((T.risk <= 4) | T.risk.isna())].merge(ll, left_on='obs', right_index=True)
T = T[(T.lat.abs() <= 90) & (T.lon.abs() <= 180)]
T['m'] = T.id.map({3106: 'height', 3107: 'height', 144: 'leaf_length', 940: 'leaf_length', 145: 'leaf_width'}); T['lv'] = np.log(T.val)
T['cell'] = (np.floor(T.lat / 2).astype(int) + 45).clip(0, 89) * 180 + (np.floor(T.lon / 2).astype(int) + 90).clip(0, 179)
T['sp'] = T.x.str.split().str[:2].str.join(' ')
print('TRY measurements with coordinates', len(T), T.m.value_counts().to_dict())
z = np.load('data/sizes_spcell.npz'); cols = [c.split(':')[1] for c in z['cols']]
P = pd.DataFrame(z['mean'], columns=cols); P['spid'] = z['key'] // 16200; P['cell'] = z['key'] % 16200; P['n'] = z['n']
mp = pd.read_csv('data/map.tsv', sep='\t'); names = pd.concat([mp[['species_taxon_id', 'taxon']].rename(columns={'taxon': 'sp'}), mp[['species_taxon_id', 'inat_name']].rename(columns={'inat_name': 'sp'})]).drop_duplicates()
P = P.merge(names, left_on='spid', right_on='species_taxon_id'); P = P[P.n >= 5]
rng = np.random.default_rng(0); rows = []
for m in ('height', 'leaf_length', 'leaf_width'):
    for src in ('all', 'vegetative only') if m == 'height' else ('all',):
        t = T[T.m == m]; t = t[t.id == 3106] if src != 'all' else t
        g = t.groupby(['sp', 'cell']).agg(lv=('lv', 'mean'), k=('lv', 'size'), nds=('ds', 'nunique')).reset_index()
        d = g.merge(P[['sp', 'cell', m, 'n']].drop_duplicates(['sp', 'cell']), on=['sp', 'cell'])
        d = d[d.groupby('sp').cell.transform('size') >= 2].copy()
        d['x'] = d.lv - d.groupby('sp').lv.transform('mean'); d['y'] = d[m] - d.groupby('sp')[m].transform('mean')
        b = (d.x * d.y).sum() / (d.x ** 2).sum(); e = d.y - b * d.x
        s = (d.x * e).groupby(d.sp).sum(); G = d.sp.nunique(); se = np.sqrt((s ** 2).sum() * G / (G - 1)) / (d.x ** 2).sum()
        r = np.corrcoef(d.x, d.y)[0, 1]
        # among-species slope for comparison (species means)
        a = d.groupby('sp').agg(x=('lv', 'mean'), y=(m, 'mean')); ba = np.polyfit(a.x, a.y, 1)[0]; ra = np.corrcoef(a.x, a.y)[0, 1]
        # placebo: measured values permuted among the cells of a species
        pb = []
        for _ in range(200):
            xp = d.groupby('sp').x.transform(lambda v: rng.permutation(v.values)); pb.append((xp * d.y).sum() / (xp ** 2).sum())
        rows.append((m, src, len(d), G, round(b, 4), round(se, 4), round(b / se, 2), round(r, 3), round(d.x.std(), 3), round(ba, 3), round(ra, 3), round(float(np.std(pb)), 4), round(float(np.mean(np.abs(pb) >= abs(b))), 3)))
R = pd.DataFrame(rows, columns=['measure', 'records', 'species_cells', 'species', 'slope_within', 'se', 'z', 'r_within', 'sd_measured_within', 'slope_among', 'r_among', 'sd_permuted', 'p_permuted'])
print(R.to_string()); R.to_csv('out/validity_try.tsv', sep='\t', index=False)
