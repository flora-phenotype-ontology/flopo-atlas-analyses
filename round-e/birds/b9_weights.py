"""Bird-plant interval of the main set (arrival day a50, arrival step >= 0.8) with every bird species given equal total weight,
and without Archilochus colubris. Pair fixed effects, covariates as in b5_pairs.py, errors clustered by 6-degree block x year.
-> r_weights.tsv"""
import numpy as np, pandas as pd
from lib import *
P = pd.read_parquet('pairs_units.parquet'); XS = ['p_anom', 'yr', 'logn', 'logpn', 'logeff', 'p_logeff']; m = 'a50'
z = P[(P.step >= 0.8) & P[m].notna()].copy(); z = z[z.groupby('pair').py.transform('count') >= 5]; z['int'] = z[m] - z.p_q10; z['by'] = byid(z)
def wfe(z, w):
    gid = pd.factorize(z.pair)[0]; D = z[['int'] + XS].astype(float); W = pd.Series(w, index=z.index)
    mu = D.mul(W, axis=0).groupby(gid).transform('sum').div(W.groupby(gid).transform('sum'), axis=0); X = (D - mu).values; sw = np.sqrt(W.values)[:, None]; Y = X[:, :1] * sw; X = X[:, 1:] * sw
    XtXi = np.linalg.inv(X.T @ X); b = XtXi @ (X.T @ Y)[:, 0]; e = Y[:, 0] - X @ b; c = pd.factorize(z.by)[0]; G = c.max() + 1; S = np.zeros((G, X.shape[1])); np.add.at(S, c, X * e[:, None])
    V = XtXi @ (S.T @ S) @ XtXi * G / (G - 1); se = np.sqrt(V[0, 0]); return b[0], b[0] - 1.96 * se, b[0] + 1.96 * se
rows = []
def add(lab, z, w): e = wfe(z, w); rows.append(dict(weighting=lab, birds=z.species.nunique(), units=len(z), top_share=z.species.value_counts(normalize=True).iloc[0], interval=e[0], lo=e[1], hi=e[2])); print(rows[-1], flush=True)
add('units equal (main model)', z, np.ones(len(z)))
add('bird species equal', z, (1 / z.groupby('species').py.transform('count')).values)
z2 = z[z.species != 'Archilochus colubris']; add('units equal, without Archilochus colubris', z2, np.ones(len(z2)))
pd.DataFrame(rows).to_csv('r_weights.tsv', sep='\t', index=False, float_format='%.3f')
# ---- migration class of the main set (AVONET); three Selasphorus hummingbirds that AVONET codes as sedentary are migrants
mg = z.mig.isin(['long', 'short']); sel = z.species.isin(['Selasphorus rufus', 'Selasphorus platycercus', 'Selasphorus sasin'])
rows2 = []
def add2(lab, q): e = wfe(q, np.ones(len(q))); rows2.append(dict(subset=lab, birds=q.species.nunique(), units=len(q), interval=e[0], lo=e[1], hi=e[2])); print(rows2[-1], flush=True)
add2('all 64 birds with an arrival step', z); add2('AVONET migrants', z[mg]); add2('AVONET migrants and three Selasphorus', z[mg | sel]); add2('AVONET sedentary', z[z.mig == 'resident']); add2('AVONET sedentary without Selasphorus', z[(z.mig == 'resident') & ~sel]); add2('AVONET partial migrants', z[z.mig == 'partial'])
add2('winters south of 22 N (AVONET migrants)', z[z.mig == 'long']); add2('winters south of 22 N, with three Selasphorus', z[(z.mig == 'long') | sel])
pd.DataFrame(rows2).to_csv('r_migration_class.tsv', sep='\t', index=False, float_format='%.3f')
print(z.groupby('mig').agg(birds=('species', 'nunique'), units=('py', 'size')))
