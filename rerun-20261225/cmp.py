"""Old against new result tables. cmp.py OLD_DIR NEW_DIR [min_rel_change]   prints, per table rewritten in NEW: rows, numeric cells, how many moved, the
largest moves, and every estimate whose interval (columns X_lo, X_hi or lo, hi) changed its side of zero."""
import sys, numpy as np, pandas as pd
from pathlib import Path
old, new = map(Path, sys.argv[1:3]); thr = float(sys.argv[3]) if len(sys.argv) > 3 else .05
for f in sorted(new.rglob('*.tsv')):
    o = old / f.relative_to(new)
    if not o.exists() or f.stat().st_size > 3e7 or f.stat().st_mtime < 1798200000 - 86400 * 2: continue
    if o.stat().st_mtime == f.stat().st_mtime: continue                       # copied, not rewritten
    a, b = pd.read_csv(o, sep='\t', low_memory=False), pd.read_csv(f, sep='\t', low_memory=False); n = str(f.relative_to(new))
    if list(a.columns) != list(b.columns) or len(a) != len(b): print(f'{n}: shape {a.shape} -> {b.shape}')
    cols = [c for c in a.columns if c in b.columns]; tx = [c for c in cols if a[c].dtype == object or a[c].dtype.name == 'str']; num = [c for c in cols if c not in tx and pd.api.types.is_numeric_dtype(b[c])]
    if len(a) != len(b) or (tx and not a[tx].fillna('').astype(str).equals(b[tx].fillna('').astype(str))):
        if not tx or a.duplicated(tx).any() or b.duplicated(tx).any(): print(f'{n}: rows cannot be paired'); continue
        m = a.merge(b, on=tx, suffixes=('__o', '__n')); A = pd.DataFrame({c: m[c + '__o'] for c in num}); B = pd.DataFrame({c: m[c + '__n'] for c in num}); key = m[tx]
        print(f'{n}: paired {len(m)} of {len(a)}/{len(b)} rows by text columns')
    else: A, B, key = a[num], b[num], a[tx]
    x, y = A.to_numpy(float), B.to_numpy(float); ok = np.isfinite(x) & np.isfinite(y); rel = np.where(ok, np.abs(x - y) / np.maximum(np.maximum(np.abs(x), np.abs(y)), 1e-9), 0)
    print(f'{n}: {len(A)} rows, {ok.sum()} numbers, {(rel > 1e-9).sum()} moved, {(rel > thr).sum()} by more than {thr:.0%}')
    for lo in [c for c in num if c == 'lo' or c.endswith('_lo')]:
        hi = lo[:-2] + 'hi'
        if hi not in num: continue
        s = lambda D: np.where(D[lo] > 0, 1, np.where(D[hi] < 0, -1, 0)); d = np.flatnonzero((s(A) != s(B)) & A[lo].notna().values & B[lo].notna().values)
        for i in d[:12]: print('   zero:', ' | '.join(map(str, key.iloc[i].tolist()))[:150], lo[:-3], f'[{A[lo].iloc[i]:.3g}, {A[hi].iloc[i]:.3g}] -> [{B[lo].iloc[i]:.3g}, {B[hi].iloc[i]:.3g}]')
