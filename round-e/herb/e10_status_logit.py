"""Check of the status estimate (22 Dec 2026): the same sheets with a logistic model in place of the linear probability model,
and a simulation in which flowering status follows a logistic curve in time, collectors come earlier in warm years and
prefer flowering plants.  Shift in days per C = -b_T / b_day in both models."""
import numpy as np, pandas as pd, statsmodels.api as sm
from phenlib import *
K = ['spk', 'cy', 'cx']; out = []
D = pd.read_parquet('sheets.parquet'); D = D[D.lat.notna() & (D.year >= 1902) & (D.year <= 2024)].copy()
D['cy'] = np.floor(D.lat / 2).astype('int16'); D['cx'] = np.floor(D.lon / 2).astype('int16'); D['yr'] = (D.year - 1970) / 10.0
F = D[D.fl == 1]; cen = centre(F, K, 5); cen = cen[cen.conc >= 0.5]
neg = D['class'].isin(['sterile', 'bud only', 'no flower'])
z = anomalies(D[(D.fl == 1) | neg].merge(cen, on=K)); z['isfl'] = (z.fl == 1) * 1.0; z['lat2'] = z.cy * 2 + 1
def ratio(m, V, a='anomT', d='rel'):
    b = m.params; s = -b[a] / b[d]; g = np.array([b[a] / b[d] ** 2, -1 / b[d]]); se = float(np.sqrt(g @ V.loc[[d, a], [d, a]].values @ g)); return s, s - 1.96 * se, s + 1.96 * se
for band, fb in BANDS:
    if not band.startswith(('N 30', 'S 23')): continue
    for lo in (-120, -60):
        q = z[fb(z.lat2) & (z.rel >= lo) & (z.rel < 0)]; q = q[q.groupby(K).isfl.transform(lambda s: s.min() != s.max())].copy()
        gid = q.groupby(K).ngroup().values; cols = ['isfl', 'rel', 'anomT', 'yr']; x = q[cols] - q[cols].groupby(gid).transform('mean')
        m = sm.OLS(x.isfl, x[cols[1:]]).fit(cov_type='cluster', cov_kwds={'groups': block_year(q)}); r1 = ratio(m, m.cov_params())
        # logistic model with the unit means of the regressors (correlated random effects) and a quadratic term in the day
        X = q[['rel', 'anomT', 'yr']].copy()
        for c in ('rel', 'anomT', 'yr'): X['m_' + c] = q.groupby(gid)[c].transform('mean').values
        X = sm.add_constant(X)                                                          # unit means of the regressors only
        l = sm.Logit(q.isfl, X).fit(disp=0, cov_type='cluster', cov_kwds={'groups': block_year(q)}); r2 = ratio(l, l.cov_params())
        out.append((band, lo, len(q), 'linear probability', *r1)); out.append((band, lo, len(q), 'logistic', *r2))
# simulation
rng = np.random.default_rng(0)
def sim(true=-3.5, coll=-2.0, keep_nonfl=1.0, nu=3000, per=30, scale=25.0):
    u = np.repeat(np.arange(nu), per); T = rng.normal(0, 1.2, len(u)); off = rng.normal(-45, 15, nu)[u]       # the status transition lies before the mean flowering day
    rel = rng.uniform(-150, 30, len(u)) + coll * T; p = 1 / (1 + np.exp(-(rel - off - true * T) / scale)); y = (rng.random(len(u)) < p) * 1.0
    k = (rel >= -120) & (rel < 0) & ((y == 1) | (rng.random(len(u)) < keep_nonfl)); d = pd.DataFrame(dict(u=u[k], rel=rel[k], T=T[k], y=y[k]))
    d = d[d.groupby('u').y.transform(lambda s: s.min() != s.max())]; x = d[['y', 'rel', 'T']] - d[['y', 'rel', 'T']].groupby(d.u).transform('mean')
    b = sm.OLS(x.y, x[['rel', 'T']]).fit().params; X = d[['rel', 'T']].copy(); X['mr'] = d.groupby('u').rel.transform('mean'); X['mT'] = d.groupby('u')['T'].transform('mean')
    l = sm.Logit(d.y, sm.add_constant(X)).fit(disp=0).params; return -b['T'] / b['rel'], -l['T'] / l['rel'], d.y.mean()
for true in (-3.5, 0.0):
    for coll in (0.0, -2.0):
        for keep in (1.0, 0.2):
            r = np.array([sim(true, coll, keep) for _ in range(20)]); out.append((f'simulation true {true}, collectors {coll}, non-flowering kept {keep}', -120, 0, f'share flowering {r[:, 2].mean():.2f}', r[:, 0].mean(), r[:, 1].mean(), np.nan))
o = pd.DataFrame(out, columns=['set', 'window', 'sheets', 'model', 'days_per_C (simulation: linear)', 'lo (simulation: logistic)', 'hi']); o.to_csv('pheno_status_logit.tsv', sep='\t', index=False); pd.set_option('display.width', 250); print(o.round(2).to_string(index=False))
