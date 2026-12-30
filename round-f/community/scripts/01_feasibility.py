"""Counts only (no outcomes): units, cells, species per cell-year, candidate pairs."""
import numpy as np, pandas as pd, sys; sys.path.insert(0, '/mnt/data1/leechuck/paper-f/community/scripts'); import clib
g = clib.load(); print(g.groupby('reg').agg(units=('sp', 'size'), species=('sp', 'nunique'), cells=('cell', 'nunique'), cellyears=('cyid', 'nunique'), blocks=('blk', 'nunique')))
print(g.groupby('cont').agg(units=('sp', 'size'), species=('sp', 'nunique'), cells=('cell', 'nunique')))
k = g.groupby(['reg', 'cyid']).size(); print(k.groupby('reg').describe(percentiles=[.5, .9, .99]))
print('pairs within cell-years', (k * (k - 1) / 2).groupby('reg').sum())
print(g.groupby('py').size().to_string()); print(g[['Tc', 'Tcal', 'anomT']].describe().T); print(g[['Tc', 'Tcal']].corr())
print('sd of Tc within cell', g.drop_duplicates('cyid').groupby('cell').Tc.std().describe())
