"""First principal components of the scores of flower and fruit characters (negative-control set R) for every photograph.
python fixed_pcs.py SCORES OUT.npy"""
import json, sys, time
from pathlib import Path
import numpy as np
S = Path(sys.argv[1]); t0 = time.time()
cols = json.loads((S / 'columns.json').read_text())
PRE = ('corolla_shape', 'flower_colour', 'flower_position', 'fruit_colour', 'fruit_shape', 'fruit_type', 'inflorescence')
SZ = ('fruit_length', 'fruit_width', 'seed_length', 'n_stamens', 'n_petals', 'n_sepals', 'n_seeds', 'n_styles', 'n_carpels', 'n_ray_flowers')
R = [i for i, c in enumerate(cols) if c.split('=')[0] in PRE or c in tuple('size:' + s for s in SZ)]
print('columns in R', len(R), [cols[i] for i in R], flush=True)
files = sorted(S.glob('batch-*.scores.npy')); n = sum(len(np.load(f, mmap_mode='r')) for f in files)
rng = np.random.default_rng(0); take = np.sort(rng.choice(n, 3_000_000, replace=False)); smp = []; r0 = 0
for f in files:
    z = np.load(f, mmap_mode='r'); k = take[(take >= r0) & (take < r0 + len(z))] - r0; smp.append(np.asarray(z[k][:, R], np.float64)); r0 += len(z)
X = np.concatenate(smp); X = np.where(np.isfinite(X), X, np.nanmean(X, 0)); mu = X.mean(0); sd = X.std(0); sd[sd == 0] = 1
Z = (X - mu) / sd; ev, evec = np.linalg.eigh(Z.T @ Z / len(Z)); o = np.argsort(ev)[::-1][:5]; W = evec[:, o]
print('explained variance of 5 components', (ev[o] / ev.sum()).round(3), flush=True)
out = np.empty((n, 5), np.float32); r0 = 0
for f in files:
    z = np.asarray(np.load(f, mmap_mode='r')[:, R], np.float64); z = np.where(np.isfinite(z), z, mu); out[r0:r0 + len(z)] = ((z - mu) / sd) @ W; r0 += len(z)
np.save(sys.argv[2], out); print('done', n, round(time.time() - t0), 's', flush=True)
