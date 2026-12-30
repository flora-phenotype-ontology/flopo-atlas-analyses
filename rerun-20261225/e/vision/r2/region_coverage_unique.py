#!/usr/bin/env python
"""Regional coverage of plant height with every accepted species counted once per continent or region (07_shift.py of
paper-d/gaps counted a species once per botanical country). -> region_coverage_unique.tsv"""
import os, pandas as pd
G = os.path.expanduser('~/tmp/paper-d/gaps/'); M = pd.read_pickle(G + 'M.pkl')
na = pd.read_csv(G + 'native_areas.tsv.gz', sep='\t', keep_default_na=False); na = na[na.taxon.isin(M.taxon)]; flags = M.set_index('taxon')
for t in ['height', 'leaf_length', 'seed_length', 'form']:
    cur = flags[f'cur_{t}']
    for v in 'ABC': flags[f'tmp_{t}_{v}'] = cur | (flags[f'{v}_{t}'].notna() if t != 'form' else flags[f'any{v}_form'])
    flags[f'tmp_{t}_cur'] = cur
cols = [c for c in flags if c.startswith('tmp_')]; res = []
for level in ['continent', 'region']:
    d0 = na[[level, 'taxon']].drop_duplicates().join(flags[cols], on='taxon'); g = d0.groupby(level); d = g[cols].mean() * 100; d['species'] = g.taxon.nunique(); d['level'] = level; res.append(d.reset_index().rename(columns={level: 'name'}))
R = pd.concat(res); R.to_csv(os.path.dirname(os.path.abspath(__file__)) + '/region_coverage_unique.tsv', sep='\t', index=False)
print(R[R.name.isin(['SOUTHERN AMERICA', 'China'])][['name', 'level', 'species', 'tmp_height_cur', 'tmp_height_A', 'tmp_height_B']].round(1).to_string())
