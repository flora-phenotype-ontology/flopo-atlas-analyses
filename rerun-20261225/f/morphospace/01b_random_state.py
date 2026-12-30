"""Second coding of each label: one of its allowed states at random (seed 99). Adds column state_r to data/labels.parquet.
Usage: 01b_random_state.py [labels.parquet]; with a path it only checks that the column stored there is reproduced."""
import sys, os, numpy as np, pandas as pd
p = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data/labels.parquet')
lab = pd.read_parquet(p); u = np.random.default_rng(99).random(len(lab)); s = [a.split('|')[int(x * n)] for a, x, n in zip(lab.allowed, u, lab.nstates)]
if len(sys.argv) > 1: print('reproduced', (lab.state_r.values == np.array(s, dtype=object)).all(), len(lab)); sys.exit()
lab['state_r'] = s; lab.to_parquet(p + '.tmp'); os.replace(p + '.tmp', p); print('share different from state', (lab.state_r != lab.state).mean())
