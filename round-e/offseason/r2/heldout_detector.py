#!/usr/bin/env python
"""The bulk phenology head (flowering.safetensors) on observers' annotations that it was not trained on.
Annotated observations: data/annot.parquet (step 5; catalognumber = iNaturalist observation). Training annotations of the head:
local-corpora/trait-vision/phenology-v3.tsv (column observation). Writes r2/heldout_detector.tsv."""
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
a = pd.read_parquet('data/annot.parquet')
t = pd.read_csv('/mnt/data2/leechuck/flopoontology/local-corpora/trait-vision/phenology-v3.tsv', sep='\t', dtype=str, keep_default_na=False)
tr = set(t.observation[(t.observation != '') & (t['values'] != '') & (t['values'] != 'gone')].astype(np.int64)); print('training annotations', len(tr), flush=True)
a['train'] = a.catalognumber.astype(np.int64).isin(tr); a['tgen'] = a.species.str.split().str[0]
# genera of all training annotations: names of the training photographs (inat-photos-v3-all.tsv) by observation uuid, and of the joined observations
ph = pd.read_csv('/mnt/data2/leechuck/flopoontology/local-corpora/trait-vision/inat-photos-v3-all.tsv', sep='\t', dtype=str, keep_default_na=False, usecols=['observation_uuid', 'taxon']).drop_duplicates('observation_uuid')
tu = set(t.observation_uuid[(t.observation != '') & (t['values'] != '') & (t['values'] != 'gone')])
gen_tr = set(ph.taxon[ph.observation_uuid.isin(tu)].str.split().str[0]) | set(a.tgen[a.train]) | set(a.species[a.train].str.split().str[0]); print('training genera', len(gen_tr), flush=True)
a['genus_seen'] = a.tgen.isin(gen_tr) | a.species.str.split().str[0].isin(gen_tr)
rows = []
def ev(lab, x):
    for name, sc, y, thr in [('flowering', 'flower', x.h_flower, 0.5), ('fruiting', 'fruit', x.h_fruit, 0.55)]:
        y = y.values.astype(bool); s = x[sc].values; ok = ~np.isnan(s); y, s = y[ok], s[ok]
        rows.append(dict(subset=lab, phase=name, threshold=thr, observations=len(y), species=x.sp.nunique(), annotated_share=y.mean(), auc=roc_auc_score(y, s), recall=(s[y] >= thr).mean(), false_positive_rate=(s[~y] >= thr).mean(), precision=y[s >= thr].mean()))
        print(rows[-1], flush=True)
ev('all annotated observations', a); ev('observations in the training annotations', a[a.train]); ev('observations outside the training annotations', a[~a.train])
ev('outside training, genus without a training annotation', a[~a.train & ~a.genus_seen]); ev('outside training, observed 2025 or later', a[~a.train & (a.year >= 2025)])
pd.DataFrame(rows).to_csv('r2/heldout_detector.tsv', sep='\t', index=False, float_format='%.4f')
