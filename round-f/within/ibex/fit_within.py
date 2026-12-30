"""Within-species slopes of per-photograph scores: across space (S) and across years (T). numpy only.
python fit_within.py SCORES CLIM OUT --block I --nblocks K [--sample F]"""
import argparse, json, sys, time
from pathlib import Path
import numpy as np
p = argparse.ArgumentParser(); p.add_argument('scores', type=Path); p.add_argument('clim', type=Path); p.add_argument('out', type=Path)
p.add_argument('--block', type=int, default=0); p.add_argument('--nblocks', type=int, default=1); p.add_argument('--sample', type=int, default=0)
p.add_argument('--variants', default='')
a = p.parse_args(); t0 = time.time()
def log(*x): print(f'[{time.time() - t0:7.0f}s]', *x, flush=True)
cols = json.loads((a.scores / 'columns.json').read_text()); nc = len(cols)
org = [cols.index(f'organ:{o}') for o in ('bark', 'flower', 'fruit', 'habit', 'leaf')]
ycols = [i for i in range(nc) if not cols[i].startswith('organ:')]
mine = [c for k, c in enumerate(ycols) if k % a.nblocks == a.block]
files = sorted(a.scores.glob('batch-*.scores.npy'))
if a.sample: files = files[:a.sample]
M = np.concatenate([np.load(str(f).replace('.scores.npy', '.meta.npy')) for f in files]); log('photographs', len(M), 'files', len(files))
G = np.load(a.clim / 'cru2_tmp.npy').astype(np.float64); Pm = np.load(a.clim / 'cru2_pre.npy').astype(np.float64); nt = G.shape[0]
def roll(Z):
    c = np.cumsum(np.concatenate([np.zeros((1,) + Z.shape[1:]), Z]), 0); R = np.full_like(Z, np.nan); R[11:] = (c[12:] - c[:-12]) / 12; return R
RT, RP = roll(G), roll(Pm)
cT = np.stack([np.nanmean(RT[12 + m:372:12], 0) for m in range(12)]); cP = np.stack([np.nanmean(RP[12 + m:372:12], 0) for m in range(12)])
mat = np.nanmean(G[12:372], 0); map_ = np.nanmean(Pm[12:372], 0) * 12
iy = (np.floor(M['lat'] / 2).astype(int) + 45).clip(0, 89); ix = (np.floor(M['lon'] / 2).astype(int) + 90).clip(0, 179)
yr = M['year'].astype(int); mo = M['month'].astype(int) - 1; t = (yr - 1990) * 12 + mo
ok = (yr >= 2008) & (yr <= 2025) & np.isfinite(mat[iy, ix]) & (map_[iy, ix] > 0)
tt = t.clip(11, nt - 1)
aT = RT[tt, iy, ix] - cT[mo, iy, ix]; aP = np.log(np.maximum(RP[tt, iy, ix], 1e-3) / np.maximum(cP[mo, iy, ix], 1e-3))
tl = (t + 12); okl = ok & (tl <= nt - 1); tl = tl.clip(11, nt - 1)
aTl = RT[tl, iy, ix] - cT[mo, iy, ix]; aPl = np.log(np.maximum(RP[tl, iy, ix], 1e-3) / np.maximum(cP[mo, iy, ix], 1e-3))
rng = np.random.default_rng(1); cell = iy * 180 + ix
perm = np.stack([rng.permutation(18) for _ in range(90 * 180)])                 # per cell: a permutation of the years 2008..2025
ts = ((perm[cell, (yr - 2008).clip(0, 17)] + 2008 - 1990) * 12 + mo).clip(11, nt - 1)
aTs = RT[ts, iy, ix] - cT[mo, iy, ix]; aPs = np.log(np.maximum(RP[ts, iy, ix], 1e-3) / np.maximum(cP[mo, iy, ix], 1e-3))
ok &= np.isfinite(aT) & np.isfinite(aP); okl &= ok & np.isfinite(aTl) & np.isfinite(aPl); oks = ok & np.isfinite(aTs) & np.isfinite(aPs)
MAT = mat[iy, ix]; LMAP = np.log(map_[iy, ix].clip(1)); MAPc = map_[iy, ix]
lat, lon = M['lat'], M['lon']
region = np.where((lon > -170) & (lon < -50) & (lat > 15), 0, np.where((lon > -25) & (lon < 45) & (lat > 35), 1, 2))
doy = M['doy'].astype(np.float64) + np.where(lat < 0, 182.0, 0.0); sn, cs = np.sin(2 * np.pi * doy / 365.25), np.cos(2 * np.pi * doy / 365.25)
sp = M['species'].astype(np.int64); obs = M['observer'].astype(np.int64); pos0 = M['position'] == 0; fl = M['fl'].astype(np.float64); fr = M['fr'].astype(np.float64)
log('usable', int(ok.sum()), 'lead', int(okl.sum()))
# scores of this block and the organ columns
need = sorted(set(mine) | set(org)); Y = np.empty((len(M), len(need)), np.float32); r0 = 0
for f in files:
    z = np.load(f, mmap_mode='r'); Y[r0:r0 + len(z)] = z[:, need]; r0 += len(z)
log('scores loaded', Y.shape)
ORG = Y[:, [need.index(c) for c in org]].astype(np.float64); yi = [need.index(c) for c in mine]

def ids(*keys):
    k = keys[0].astype(np.int64)
    for q in keys[1:]: k = k * (int(q.max()) + 1) + q
    u, inv = np.unique(k, return_inverse=True); return inv, len(u)

def fit(name, rows, gkeys, XI, XO, min_n, min_years=0, min_cells=0):
    """rows: boolean; gkeys: arrays defining the fixed-effect group; XI n x 2 regressors of interest; XO other regressors."""
    idx = np.flatnonzero(rows)
    for _ in range(2):                                                             # group filter, then again after dropping
        g, ng = ids(*[k[idx] for k in gkeys]); cnt = np.bincount(g, minlength=ng); keep = cnt >= min_n
        if min_years: ny = np.bincount(np.unique(g * 32 + (yr[idx] - 2000))// 32, minlength=ng); keep &= ny >= min_years
        if min_cells: ncl = np.bincount(np.unique(g * 16200 + cell[idx]) // 16200, minlength=ng); keep &= ncl >= min_cells
        idx = idx[keep[g]]
    g, ng = ids(*[k[idx] for k in gkeys]); cnt = np.bincount(g, minlength=ng).astype(float); n = len(idx)
    cl, ncl = ids(cell[idx])
    dm = lambda v: v - (np.bincount(g, v, ng) / cnt)[g]
    yd = (yr[idx] - 2008)
    O = [dm(x[idx]) for x in XO] + [dm((yd == k).astype(float)) for k in range(1, 18) if (yd == k).any()]
    O = np.stack(O, 1); I = np.stack([dm(x[idx]) for x in XI], 1)
    A = O.T @ O; A += np.eye(len(A)) * 1e-9 * np.trace(A) / len(A); Xs = I - O @ np.linalg.solve(A, O.T @ I); XX = Xs.T @ Xs; XXi = np.linalg.inv(XX)
    out = []
    for c, j in zip(mine, yi):
        y = Y[idx, j].astype(np.float64); fin = np.isfinite(y)
        if not fin.all(): y = np.where(fin, y, np.nanmean(y))
        m = y.mean(); y = dm(y); e0 = y - O @ np.linalg.solve(A, O.T @ y); b = XXi @ (Xs.T @ e0); e = e0 - Xs @ b
        s = np.stack([np.bincount(cl, Xs[:, r] * e, ncl) for r in range(2)], 1); V = XXi @ (s.T @ s) @ XXi * ncl / max(ncl - 1, 1)
        out.append((name, cols[c], n, ng, ncl, m, y.std(), b[0], np.sqrt(V[0, 0]), b[1], np.sqrt(V[1, 1]), Xs[:, 0].std(), Xs[:, 1].std()))
    log(name, 'n', n, 'groups', ng, 'cells', ncl, 'sd of regressors', round(Xs[:, 0].std(), 3), round(Xs[:, 1].std(), 3))
    return out

cov = [fl, fr] + [ORG[:, k] for k in range(5)]
season = [sn, cs]
V = {}
V['T'] = lambda: fit('T', ok, (sp, cell), (aT, aP), cov + season, 20, min_years=3)
V['T_nocov'] = lambda: fit('T_nocov', ok, (sp, cell), (aT, aP), season, 20, min_years=3)
V['T_lead'] = lambda: fit('T_lead', okl, (sp, cell), (aTl, aPl), cov + season, 20, min_years=3)
V['T_shuffle'] = lambda: fit('T_shuffle', oks, (sp, cell), (aTs, aPs), cov + season, 20, min_years=3)
V['T_pos0'] = lambda: fit('T_pos0', ok & pos0, (sp, cell), (aT, aP), cov + season, 20, min_years=3)
V['T_observer'] = lambda: fit('T_observer', ok, (sp, cell, obs), (aT, aP), cov + season, 6, min_years=2)
V['T_flower'] = lambda: fit('T_flower', ok & (fl >= 0.4), (sp, cell), (aT, aP), cov + season, 20, min_years=3)
V['T_cold'] = lambda: fit('T_cold', ok & (MAT < 5), (sp, cell), (aT, aP), cov + season, 20, min_years=3)
for r, nm in enumerate(('NAm', 'Eur', 'rest')):
    V[f'T_{nm}'] = (lambda r=r, nm=nm: fit(f'T_{nm}', ok & (region == r), (sp, cell), (aT, aP), cov + season, 20, min_years=3))
    V[f'S_{nm}'] = (lambda r=r, nm=nm: fit(f'S_{nm}', ok & (region == r), (sp,), (MAT, LMAP), cov + season, 50, min_cells=5))
V['S'] = lambda: fit('S', ok, (sp,), (MAT, LMAP), cov + season, 50, min_cells=5)
V['S_nocov'] = lambda: fit('S_nocov', ok, (sp,), (MAT, LMAP), season, 50, min_cells=5)
V['S_pos0'] = lambda: fit('S_pos0', ok & pos0, (sp,), (MAT, LMAP), cov + season, 50, min_cells=5)
V['S_observer'] = lambda: fit('S_observer', ok, (sp, obs), (MAT, LMAP), cov + season, 10, min_cells=3)
V['S_flower'] = lambda: fit('S_flower', ok & (fl >= 0.4), (sp,), (MAT, LMAP), cov + season, 50, min_cells=5)
V['S_dry'] = lambda: fit('S_dry', ok & (MAPc < 750), (sp,), (MAT, LMAP), cov + season, 50, min_cells=5)
close = (ORG[:, 3] < 0.15) & (ORG.sum(1) > 0.7); leafv = ORG[:, 4] >= 0.5      # post hoc: close-ups (little habit or other), leaf close-ups
V['T_close'] = lambda: fit('T_close', ok & close, (sp, cell), (aT, aP), cov + season, 20, min_years=3)
V['S_close'] = lambda: fit('S_close', ok & close, (sp,), (MAT, LMAP), cov + season, 50, min_cells=5)
V['T_leaf'] = lambda: fit('T_leaf', ok & leafv, (sp, cell), (aT, aP), cov + season, 20, min_years=3)
# joint control (21 Dec): past and following year in one model
V['J_rain'] = lambda: fit('J_rain', okl, (sp, cell), (aP, aPl), cov + season + [aT, aTl], 20, min_years=3)
V['J_temp'] = lambda: fit('J_temp', okl, (sp, cell), (aT, aTl), cov + season + [aP, aPl], 20, min_years=3)
# specificity control (22 Dec, hypotheses.md X1): components of the flower and fruit scores as covariates
_fx = []
def fx():
    if not _fx:
        Z = np.load(a.scores.parent / 'fixed_pcs.npy', mmap_mode='r'); assert len(Z) == len(M) or a.sample; _fx.extend(np.asarray(Z[:len(M), k], np.float64) for k in range(5))
    return _fx
V['T_fx'] = lambda: fit('T_fx', ok, (sp, cell), (aT, aP), cov + season + fx(), 20, min_years=3)
V['T_leaf_fx'] = lambda: fit('T_leaf_fx', ok & leafv, (sp, cell), (aT, aP), cov + season + fx(), 20, min_years=3)
V['S_leaf'] = lambda: fit('S_leaf', ok & leafv, (sp,), (MAT, LMAP), cov + season, 50, min_cells=5)
a.out.mkdir(parents=True, exist_ok=True)
todo = a.variants.split(',') if a.variants else list(V)
with open(a.out / f'slopes-{a.block:02d}.tsv', 'w') as fh:
    fh.write('variant\tcolumn\tn\tgroups\tcells\tmean\tsd_within\tb1\tse1\tb2\tse2\tsdx1\tsdx2\n')
    for v in todo:
        for r in V[v](): fh.write('\t'.join(str(x) if isinstance(x, (str, int)) else f'{x:.6g}' for x in r) + '\n')
        fh.flush()
log('done')
