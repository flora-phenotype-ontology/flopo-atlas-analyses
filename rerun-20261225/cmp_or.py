"""Ratios (OR, IRR, ratio): intervals that changed their side of 1 between OLD and NEW, for every table with *_lo and *_hi around a ratio."""
import sys, os, glob, pandas as pd
old, new = sys.argv[1:3]
for p in sorted(glob.glob(new + '/**/*.tsv', recursive=True)):
    r = os.path.relpath(p, new); q = f'{old}/{r}'
    if not os.path.exists(q) or os.path.getsize(p) > 2e7: continue
    try: a, b = pd.read_csv(q, sep='\t'), pd.read_csv(p, sep='\t')
    except Exception: continue
    for lo in [c for c in a if c in b and c.lower().endswith('lo') and any(k in c.lower() for k in ('or_', 'rr_', 'ratio', 'irr', 'hr_'))]:
        hi = lo[:-2] + ('hi' if lo.endswith('lo') else 'HI')
        if hi not in a or hi not in b: continue
        k = [c for c in a if c in b and a[c].dtype.kind not in 'fiub']
        m = a.drop_duplicates(k).merge(b.drop_duplicates(k), on=k, suffixes=('_o', '_n')); side = lambda l, h: (l > 1).astype(int) - (h < 1).astype(int)
        c = m[side(m[lo + '_o'], m[hi + '_o']) != side(m[lo + '_n'], m[hi + '_n'])]
        print(f'{r}: {lo}: {len(c)} of {len(m)} changed side of 1')
        for _, x in c.iterrows(): print('   ', ' | '.join(str(x[j]) for j in k)[:110], f"[{x[lo+'_o']:.3f}, {x[hi+'_o']:.3f}] -> [{x[lo+'_n']:.3f}, {x[hi+'_n']:.3f}]")
