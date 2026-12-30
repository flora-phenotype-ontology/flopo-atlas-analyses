"""Species x 2-degree cell means of the size scores (all photographs 2008-2025). numpy only."""
import json, sys
from pathlib import Path
import numpy as np
S = Path(sys.argv[1]); out = sys.argv[2]
cols = json.loads((S / 'columns.json').read_text()); want = [i for i, c in enumerate(cols) if c.startswith('size:')]
keys, sums, cnts = [], [], []
for f in sorted(S.glob('batch-*.scores.npy')):
    m = np.load(str(f).replace('.scores.npy', '.meta.npy')); y = np.load(f, mmap_mode='r')[:, want].astype(np.float64)
    cell = (np.floor(m['lat'] / 2).astype(np.int64) + 45).clip(0, 89) * 180 + (np.floor(m['lon'] / 2).astype(np.int64) + 90).clip(0, 179)
    k = m['species'].astype(np.int64) * 16200 + cell; u, inv = np.unique(k, return_inverse=True)
    s = np.zeros((len(u), len(want))); np.add.at(s, inv, np.nan_to_num(y)); keys.append(u); sums.append(s); cnts.append(np.bincount(inv, minlength=len(u)))
    print(f.name, len(u), flush=True)
k = np.concatenate(keys); u, inv = np.unique(k, return_inverse=True); s = np.zeros((len(u), len(want))); np.add.at(s, inv, np.concatenate(sums)); n = np.bincount(inv, np.concatenate(cnts), len(u))
np.savez_compressed(out, key=u, n=n.astype(np.int32), mean=(s / n[:, None]).astype(np.float32), cols=np.array([cols[i] for i in want]))
print('species-cells', len(u))
