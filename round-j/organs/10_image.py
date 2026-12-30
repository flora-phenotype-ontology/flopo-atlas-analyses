"""Robustness layer: the 26 coarse traits of the pilot, read from flora text and read from photographs (species without flora text for the trait).
All pairs of species, no noise ceiling (one value per species). -> out/robust_image.tsv, out/robust_image_traits.tsv"""
import numpy as np, pandas as pd
from lib import *
ORG = {'leaf': 0, 'flower': 1, 'corolla': 1, 'inflorescence': 1, 'fruit': 1, 'habit': 0, 'life': 0, 'posture': 0, 'branching': 0, 'stem': 0, 'spines': 0, 'substrate': 0}
L = pd.read_parquet('/mnt/data2/leechuck/paper-g/f/morphospace/data/labels.parquet'); P = pd.read_parquet('/mnt/data2/leechuck/paper-g/f/climlink/data/pred.parquet'); P = P[P.evidence == 'photos']
print('image rows', len(P), 'with flora value', P.flora_value.notna().sum(), 'traits', P.trait.nunique()); fam_of = pd.concat([L[['taxon', 'family']], P[['taxon', 'family']]]).drop_duplicates('taxon').set_index('taxon').family
def sim(taxa, y):
    """uncorrected similarity of congeners and of confamilial species in different genera; y 0/1 per species"""
    d = pd.DataFrame({'taxon': taxa, 'y': y}).drop_duplicates('taxon'); d['genus'] = d.taxon.str.split().str[0]; d['family'] = d.taxon.map(fam_of); d = d.dropna()
    gf = d.drop_duplicates('genus').set_index('genus').family; d['family'] = d.genus.map(gf)   # first family seen for the genus (nested ranks)
    if d.y.std() == 0: return np.nan, np.nan, len(d)
    z = ((d.y - d.y.mean()) / d.y.std()).values; i = np.arange(len(d)); F, O, rest = rank_products(z, i, pd.factorize(d.genus)[0], pd.factorize(d.family)[0], np.zeros(len(d), int), i); r = rhos(F); return r[1], r[2], len(d)
rows = []
import time; t0 = time.time()
for t, lt in L.groupby('trait'):
    print(t, round(time.time() - t0), flush=True)
    pt = P[P.trait == t]
    if t.split('_')[0] not in ORG or len(pt) < 2000: continue
    a = lt.drop_duplicates('taxon').set_index('taxon').allowed.str.get_dummies('|')
    for s in a.columns:
        if not 0.03 < a[s].mean() < 0.97 or a[s].sum() < 300: continue
        new = pt[pt.flora_value.isna()]; both = pt[pt.flora_value.notna() & pt.taxon.isin(a.index)]
        g1, f1, n1 = sim(a.index.values, a[s].values); g2, f2, n2 = sim(new.taxon.values, (new.value == s).astype(float).values); g3, f3, n3 = sim(both.taxon.values, (both.value == s).astype(float).values); g4, f4, n4 = sim(both.taxon.values, a[s].reindex(both.taxon).values.astype(float))
        rows.append(dict(trait=t, state=s, repro=ORG[t.split('_')[0]], text_G=g1, text_F=f1, n_text=n1, image_new_G=g2, image_new_F=f2, n_image_new=n2, image_same_species_G=g3, image_same_species_F=f3, text_same_species_G=g4, text_same_species_F=f4, n_same=n3))
D = pd.DataFrame(rows); D.to_csv(W + 'out/robust_image_traits.tsv', sep='\t', index=False, float_format='%.4g'); rng = np.random.default_rng(2); out = []
for c in ('text_G', 'text_F', 'image_new_G', 'image_new_F', 'text_same_species_G', 'image_same_species_G', 'text_same_species_F', 'image_same_species_F'):
    d = D.dropna(subset=[c]); v = d[d.repro == 0][c]; r = d[d.repro == 1][c]; bs = [r.sample(len(r), replace=True, random_state=int(rng.integers(1e9))).mean() - v.sample(len(v), replace=True, random_state=int(rng.integers(1e9))).mean() for _ in range(1000)]
    out.append(dict(measure=c, vegetative=v.mean(), reproductive=r.mean(), diff=r.mean() - v.mean(), lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5), states=len(d)))
O = pd.DataFrame(out); O.to_csv(W + 'out/robust_image.tsv', sep='\t', index=False, float_format='%.3f'); print(O.round(3).to_string()); print('uncorrected; intervals: trait states resampled; raw organ contrast, quality type not held equal (too few states)')
