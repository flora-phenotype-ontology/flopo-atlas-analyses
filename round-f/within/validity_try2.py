# Within-species check of the size scores against TRY measurements, version 2 (22 Dec 2026).
# Changes from validity_try.py: log10 of the measurements (the scores are log10), datasets derived
# from floras (marked in the TRY dataset table of the supplement) excluded, exact duplicates dropped,
# cross-trait slopes and partial slopes reported, leaf length also without TraitID 940.
import re, numpy as np, pandas as pd
tex = open('/mnt/data2/leechuck/flopoontology/paper/flopovision/suppl-try-datasets.tex').read()
excl = set(int(x) for x in re.findall(r'(?m)^(\d+)\$\^\\ast\$', tex)); print('flora-derived datasets', len(excl))
D = pd.read_csv('data/try_within.tsv.gz', sep='\t', header=None, names=['k', 'obs', 'id', 'val', 'x', 'ds', 'risk'], low_memory=False)
A = D[D.k == 'A']; A = A[A.id.isin([59, 60])].copy(); A['val'] = pd.to_numeric(A.val, errors='coerce')
ll = A.dropna(subset=['val']).pivot_table(index='obs', columns='id', values='val', aggfunc='first').rename(columns={59: 'lat', 60: 'lon'}).dropna()
T = D[D.k == 'T'].copy(); T['val'] = pd.to_numeric(T.val, errors='coerce'); T['risk'] = pd.to_numeric(T.risk, errors='coerce')
T = T[(T.val > 0) & ((T.risk <= 4) | T.risk.isna())].merge(ll, left_on='obs', right_index=True)
T = T[(T.lat.abs() <= 90) & (T.lon.abs() <= 180)]
n0 = len(T); T = T[~pd.to_numeric(T.ds, errors='coerce').isin(excl)]; n1 = len(T)
T = T.drop_duplicates(['id', 'x', 'val', 'lat', 'lon', 'ds']); n2 = len(T); print('rows', n0, 'after dataset exclusion', n1, 'after duplicates', n2)
T['m'] = T.id.map({3106: 'height', 3107: 'height', 144: 'leaf_length', 940: 'leaf_length', 145: 'leaf_width'}); T['lv'] = np.log10(T.val)
T['cell'] = (np.floor(T.lat / 2).astype(int) + 45).clip(0, 89) * 180 + (np.floor(T.lon / 2).astype(int) + 90).clip(0, 179)
T['sp'] = T.x.str.split().str[:2].str.join(' ')
print(T.m.value_counts().to_dict())
z = np.load('data/sizes_spcell.npz'); cols = [c.split(':')[1] for c in z['cols']]
P = pd.DataFrame(z['mean'], columns=cols); P['spid'] = z['key'] // 16200; P['cell'] = z['key'] % 16200; P['n'] = z['n']
print('score medians', P[['height', 'leaf_length', 'leaf_width']].median().round(2).to_dict(), 'TRY log10 medians', T.groupby('m').lv.median().round(2).to_dict())
mp = pd.read_csv('data/map.tsv', sep='\t'); names = pd.concat([mp[['species_taxon_id', 'taxon']].rename(columns={'taxon': 'sp'}), mp[['species_taxon_id', 'inat_name']].rename(columns={'inat_name': 'sp'})]).drop_duplicates()
P = P.merge(names, left_on='spid', right_on='species_taxon_id'); P = P[P.n >= 5].drop_duplicates(['sp', 'cell'])
S = ['height', 'leaf_length', 'leaf_width', 'seed_length', 'petal_length', 'fruit_length']
rng = np.random.default_rng(0); rows = []; cross = []; part = []
def fit(x, y, sp):
    b = (x * y).sum() / (x ** 2).sum(); e = y - b * x; s = (x * e).groupby(sp).sum(); G = sp.nunique()
    return b, np.sqrt((s ** 2).sum() * G / (G - 1)) / (x ** 2).sum()
for m, t in (('height', T[T.m == 'height']), ('leaf_length', T[T.m == 'leaf_length']), ('leaf_length, TraitID 144', T[T.id == 144]), ('leaf_width', T[T.m == 'leaf_width'])):
    mm = m.split(',')[0]
    g = t.groupby(['sp', 'cell']).agg(lv=('lv', 'mean')).reset_index()
    d = g.merge(P[['sp', 'cell', 'n'] + S], on=['sp', 'cell']); d = d[d.groupby('sp').cell.transform('size') >= 2].copy()
    d['x'] = d.lv - d.groupby('sp').lv.transform('mean'); W = {s: d[s] - d.groupby('sp')[s].transform('mean') for s in S}
    b, se = fit(d.x, W[mm], d.sp); a = d.groupby('sp').agg(x=('lv', 'mean'), y=(mm, 'mean')); ba = np.polyfit(a.x, a.y, 1)[0]
    pb = [fit(d.groupby('sp').x.transform(lambda v: rng.permutation(v.values)), W[mm], d.sp)[0] for _ in range(200)]
    rows.append((m, len(d), d.sp.nunique(), round(b, 4), round(se, 4), round(b / se, 1), round(ba, 3), round(100 * b / ba, 1), round(float(np.mean(np.abs(pb) >= abs(b))), 3), round(float(np.std(pb)), 4), round(float(np.corrcoef(d.x, W[mm])[0, 1]), 2), round(float(np.corrcoef(a.x, a.y)[0, 1]), 2)))
    for s in S:
        bb, ss = fit(d.x, W[s], d.sp); cross.append((m, s, round(bb, 4), round(bb / ss, 1), round(bb / W[s].std(), 3)))
    # partial: measurement on the three size scores together, within species, clustered by species
    X = np.column_stack([W[s].values for s in S[:3]]); y = d.x.values; XtXi = np.linalg.inv(X.T @ X); be = XtXi @ X.T @ y; e = y - X @ be
    sc = pd.DataFrame(X * e[:, None]).groupby(d.sp.values).sum().values; V = XtXi @ (sc.T @ sc) @ XtXi
    part.append((m,) + tuple(f'{be[i]:.2f} (z {be[i] / np.sqrt(V[i, i]):.1f})' for i in range(3)))
R = pd.DataFrame(rows, columns=['measure', 'species_cells', 'species', 'slope_within', 'se', 'z', 'slope_among', 'within_pct_of_among', 'p_permuted', 'sd_permuted', 'r_within', 'r_among']); print(R.to_string()); R.to_csv('out/validity_try2.tsv', sep='\t', index=False)
Cx = pd.DataFrame(cross, columns=['measured', 'score', 'slope', 'z', 'slope_in_sd']); print(Cx.pivot(index='measured', columns='score', values='z').to_string()); Cx.to_csv('out/validity_try2_cross.tsv', sep='\t', index=False)
Pt = pd.DataFrame(part, columns=['measured', 'score_height', 'score_leaf_length', 'score_leaf_width']); print(Pt.to_string()); Pt.to_csv('out/validity_try2_partial.tsv', sep='\t', index=False)
