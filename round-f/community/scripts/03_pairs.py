"""Pairs of species in the same cell and season year -> data/pairs.parquet (pairs with >= 5 shared years; at most 200 species per cell, drawn at random once)."""
import numpy as np, pandas as pd, sys; sys.path.insert(0, '/mnt/data1/leechuck/paper-f/community/scripts'); import clib
rng = np.random.default_rng(7); g = clib.load(); out = []
cols = ['on', 'md', 'en', 'on10', 'md10', 'en10', 'logn']
for cell, c in g.groupby('cell'):
    ny = c.groupby('gid').py.count(); gids = ny[ny >= 5].index.values
    if len(gids) < 2: continue
    if len(gids) > 200: gids = rng.choice(gids, 200, replace=False)
    c = c[c.gid.isin(gids)]; P = []
    for py, u in c.groupby('py'):
        if len(u) < 2: continue
        u = u.sort_values('gid'); a, b = np.triu_indices(len(u), 1); v = {k: u[k].values for k in cols}; gi = u.gid.values
        d = dict(ga=gi[a], gb=gi[b], py=py)
        d['ov'] = np.maximum(0, np.minimum(v['en'][a], v['en'][b]) - np.maximum(v['on'][a], v['on'][b])); d['ov10'] = np.maximum(0, np.minimum(v['en10'][a], v['en10'][b]) - np.maximum(v['on10'][a], v['on10'][b]))
        d['ovs'] = np.minimum(v['en'][a], v['en'][b]) - np.maximum(v['on'][a], v['on'][b])       # signed: negative = gap between the two seasons
        d['dmd'] = v['md'][b] - v['md'][a]; d['don'] = v['on'][b] - v['on'][a]; d['don10'] = v['on10'][b] - v['on10'][a]; d['dmd10'] = v['md10'][b] - v['md10'][a]
        d['den'] = v['en'][b] - v['en'][a]; d['lna'] = v['logn'][a]; d['lnb'] = v['logn'][b]; d['dura'] = (v['en'] - v['on'])[a]; d['durb'] = (v['en'] - v['on'])[b]
        d['dur10a'] = (v['en10'] - v['on10'])[a]; d['dur10b'] = (v['en10'] - v['on10'])[b]
        P.append(pd.DataFrame(d))
    if not P: continue
    P = pd.concat(P); k = P.groupby(['ga', 'gb']).py.transform('count'); P = P[k >= 5]
    if len(P) == 0: continue
    cy = c.drop_duplicates('py').set_index('py')[['Tc', 'Tcal', 'effw', 'eff_q10', 'eff_q90', 'by', 'cyid', 'reg', 'cont']]; P = P.join(cy, on='py'); P['cell'] = cell; out.append(P)
P = pd.concat(out, ignore_index=True)
for c in P.columns:
    if P[c].dtype == 'float64': P[c] = P[c].astype('float32')
gs = g.drop_duplicates('gid').set_index('gid').sp; P['spa'] = gs.reindex(P.ga).values; P['spb'] = gs.reindex(P.gb).values
P['pid'] = pd.factorize(P.ga.astype('int64') * 10_000_000 + P.gb)[0]
P.to_parquet(clib.ROOT + 'data/pairs.parquet', index=False); print(P.shape, P.pid.nunique(), P.groupby('reg').pid.nunique(), P.memory_usage().sum() / 1e9)
