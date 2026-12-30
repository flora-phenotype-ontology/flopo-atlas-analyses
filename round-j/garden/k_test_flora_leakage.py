import sys
import numpy as np
import pandas as pd
import scipy.sparse as sps
from numpy.linalg import lstsq

sys.path.insert(0, '/mnt/data1/leechuck/paper-j/garden')
import lib as glib

S = pd.read_parquet('/mnt/data1/leechuck/paper-j/garden/data/sp.parquet')
D = pd.read_parquet('/mnt/data2/leechuck/paper-h/intro/data/dist.parquet')
src = pd.read_parquet('/mnt/data2/leechuck/paper-h/intro/data/src.parquet')
P = glib.pairs()

# 1. Check recipient-flora inclusion leakage directly!
# Map regional floras to recipient continents
flora_cont = {
    'eflora-fna': 'NORTHERN AMERICA',
    'nybg-naf': 'NORTHERN AMERICA',
    'illinois-wildflowers': 'NORTHERN AMERICA',
    'feis-plants': 'NORTHERN AMERICA',
    'usda-plants': 'NORTHERN AMERICA',
    'eflora-foc': 'ASIA-TEMPERATE',
    'kew-african': 'AFRICA',
    'fdac': 'AFRICA',
    'flora-zimbabwe': 'AFRICA',
    'flora-gabon': 'AFRICA',
    'powo-fz': 'AFRICA',
    'powo-ftea': 'AFRICA',
    'powo-fwta': 'AFRICA',
    'africa-tree-db': 'AFRICA',
    'flora-malesiana': 'ASIA-TROPICAL',
    'powo-neotropical': 'SOUTHERN AMERICA',
    'flora-guianas': 'SOUTHERN AMERICA',
}
sp_floras = src.groupby('taxon')['sources'].apply(set).to_dict()

# For each pair (taxon, area) in P (garden pairs), check if taxon is described in a flora of the RECIPIENT continent
# while NOT native to that continent!
nat_conts = D[D.introduced == 0].groupby('taxon')['continent'].apply(set).to_dict()

def has_recipient_flora(row):
    t = row['taxon']
    c = row['continent']
    fls = sp_floras.get(t, set())
    return any(flora_cont.get(f) == c for f in fls)

P['native_on_cont'] = [c in nat_conts.get(t, set()) for t, c in zip(P['taxon'], P['continent'])]
P_oc = P[~P['native_on_cont']].copy()
P_oc['in_recip_flora'] = [any(flora_cont.get(f) == c for f in sp_floras.get(t, set())) for t, c in zip(P_oc['taxon'], P_oc['continent'])]

print("=== 1. RECIPIENT-FLORA INCLUSION LEAKAGE (foreign species on other continents) ===")
for c in ['NORTHERN AMERICA', 'ASIA-TEMPERATE', 'AFRICA', 'ASIA-TROPICAL', 'SOUTHERN AMERICA']:
    sub = P_oc[P_oc['continent'] == c]
    g0 = sub[sub['est'] == 0]['in_recip_flora'].mean()
    g1 = sub[sub['est'] == 1]['in_recip_flora'].mean()
    print(f"  {c:18s}: grown_only in recipient flora = {g0:.3f} (n={sum(sub.est==0):6d}), recorded = {g1:.3f} (n={sum(sub.est==1):5d})")

print(f"  ALL 5 continents  : grown_only = {P_oc[P_oc.continent.isin(set(flora_cont.values())) & (P_oc.est==0)]['in_recip_flora'].mean():.3f}, recorded = {P_oc[P_oc.continent.isin(set(flora_cont.values())) & (P_oc.est==1)]['in_recip_flora'].mean():.3f}")

# 2. Check Europe (no major regional European flora in our 40 floras!) vs continents WITH major regional floras!
print("\n=== 2. GARDEN SLOPES BY RECIPIENT CONTINENT (raw FTI) ===")
g0_m = glib.region_means(P[P.est == 0], 'fti')
g1_m = glib.region_means(P[P.est == 1], 'fti')
gn_m = glib.native_means('fti')
dd = pd.DataFrame({'g0': g0_m, 'g1': g1_m, 'gn': gn_m}).dropna()
am = glib.AM.reindex(dd.index)
dd['mat'] = am['mat']
dd['continent'] = am['continent']
for c, grp in dd.groupby('continent'):
    if len(grp) >= 8:
        s0 = np.polyfit(grp.mat, grp.g0, 1)[0]
        s1 = np.polyfit(grp.mat, grp.g1, 1)[0]
        sn = np.polyfit(grp.mat, grp.gn, 1)[0]
        print(f"  {c:18s} (n={len(grp):2d}, MAT {grp.mat.min():5.1f}..{grp.mat.max():5.1f}): grown_only={s0:+.3f}, recorded={s1:+.3f}, native={sn:+.3f}, gap={s1-s0:+.3f}")

# 3. Build a PHOTO-ONLY (image-predicted, ZERO flora-source leakage!) form index from FLOPOVision-Photo predictions!
# Use master.parquet or pred.parquet (or photo-only predictions!)
pred = pd.read_parquet('/mnt/data2/leechuck/paper-g/f/climlink/data/pred.parquet')
# Keep ONLY rows with photo predictions (evidence in photos, agree, differ? Wait: pred.parquet only has value, not photo_value separately. Let's check!)
print("\n=== 3. BUILD FORM INDEX FROM STRUCTURED PREDICTED TRAITS (photos-only evidence vs all pred) ===")
# Wait: let's also check master.parquet which has ph_* columns for 144,435 species directly from FLOPOVision-Photo!
M = pd.read_parquet('/mnt/data2/leechuck/paper-g/e/macro/data/master.parquet')
ph_cols = [c for c in M.columns if c.startswith('ph_')]
fl_cols = [c for c in M.columns if c.startswith('fl_')]
print("master.parquet ph_cols:", ph_cols)
print("master.parquet fl_cols:", fl_cols)

# Build a ridge form index from ONLY photo-predicted traits (ph_*) OR from pred.parquet (photos-only rows) with family held out!
# Use pred.parquet where evidence in ('photos', 'agree') — actually let's read predicted-traits.tsv.gz to get pure photo_value!
pt = pd.read_csv('/mnt/data2/leechuck/paper-g/predicted/predicted-traits.tsv.gz', sep='\t', usecols=['taxon', 'trait', 'photo_value', 'photo_p'])
pt = pt.dropna(subset=['photo_value'])
print("predicted-traits photo_value rows:", len(pt), "species:", pt.taxon.nunique())
# Pivot/sparse matrix of (trait=photo_value) weighted by 1 (or photo_p) for species in S (and all species with WCVP Th)
pt['feat'] = pt['trait'] + '=' + pt['photo_value']
sp_map = pd.Series(np.arange(len(S)), index=S.index)
pt_s = pt[pt['taxon'].isin(sp_map.index)].copy()
pt_s['s'] = sp_map.reindex(pt_s['taxon']).values
feats = pd.factorize(pt_s['feat'])
X_ph = sps.csr_matrix((np.ones(len(pt_s), dtype=np.float64), (pt_s['s'].values, feats[0])), shape=(len(S), len(feats[1])))
# Also add continuous ph_ sizes from M!
M_s = M.reindex(S.index)
has_ph = np.asarray(X_ph.sum(1)).ravel() >= 5
print(f"Species in garden S with >=5 photo-predicted traits: {has_ph.sum()} of {len(S)}")

# Fit family-held-out ridge regression of Th on photo-predicted traits ONLY (zero flora text!)
idx_ph = np.flatnonzero(has_ph & S['Th'].notna().values & S['family'].notna().values)
Xsub = X_ph[idx_ph].toarray()
# standardize or center
y_th = S['Th'].values[idx_ph]
fam_ph = pd.factorize(S['family'].values[idx_ph])[0]
rng = np.random.default_rng(42)
fold_f = rng.integers(0, 10, fam_ph.max() + 1)
fold_ph = fold_f[fam_ph]
fti_photo = np.full(len(S), np.nan)
pred_out = np.zeros(len(idx_ph))
for f in range(10):
    tr = fold_ph != f
    Xm = Xsub[tr].mean(0); ym = y_th[tr].mean()
    Xc = Xsub[tr] - Xm
    b = np.linalg.solve(Xc.T @ Xc + 100.0 * np.eye(Xc.shape[1]), Xc.T @ (y_th[tr] - ym))
    pred_out[~tr] = (Xsub[~tr] - Xm) @ b + ym
fti_photo[idx_ph] = pred_out
S['fti_photo'] = fti_photo
valid = S[['fti_photo', 'Th', 'fti']].dropna()
print(f"Photo-only trait form index: n={len(valid)}, r(fti_photo, Th)={np.corrcoef(valid.fti_photo, valid.Th)[0,1]:.4f}, r(fti_photo, fti)={np.corrcoef(valid.fti_photo, valid.fti)[0,1]:.4f}")

# Check flora-source bias in fti_photo vs fti!
top_src = src['sources'].value_counts().head(25).index.tolist()
sp_src = src[src['sources'].isin(top_src)].assign(v=1).pivot_table(index='taxon', columns='sources', values='v', fill_value=0)
Jv = S[['fti_photo', 'fti', 'Th', 'family']].join(sp_src, how='inner').dropna()
for nm in ['fti', 'fti_photo']:
    wf_y = Jv[nm] - Jv.groupby('family')[nm].transform('mean')
    wf_t = Jv['Th'] - Jv.groupby('family')['Th'].transform('mean')
    wf_s = Jv[top_src] - Jv.groupby('family')[top_src].transform('mean')
    b_s = lstsq(np.column_stack([wf_t.values, wf_s.values]), wf_y.values, rcond=None)[0]
    r2_s = 1 - np.var(wf_y - wf_s.values @ lstsq(wf_s.values, wf_y.values, rcond=None)[0]) / np.var(wf_y)
    r2_t = np.corrcoef(wf_y, wf_t)[0,1]**2
    print(f"  {nm:10s}: within-fam R2(Th)={r2_t:.4f}, R2(sources)={r2_s:.4f}, max|src shift|={np.abs(b_s[1:]).max():.3f} C")

# Now test Fig 3a and Fig 4a-b with fti_photo (ZERO flora-source leakage!)
P_ph = P.copy()
P_ph['fti_photo'] = P_ph['taxon'].map(S['fti_photo'])
g0p = P_ph[P_ph.est == 0].groupby('area')['fti_photo'].agg(['mean', 'count'])
g1p = P_ph[P_ph.est == 1].groupby('area')['fti_photo'].agg(['mean', 'count'])
D_ph = D[D.introduced == 0].copy()
D_ph['fti_photo'] = D_ph['taxon'].map(S['fti_photo'])
gnp = D_ph.groupby('area')['fti_photo'].agg(['mean', 'count'])
m = g0p[g0p['count'] >= 20][['mean']].rename(columns={'mean': 'g0'}).join(
    g1p[g1p['count'] >= 20][['mean']].rename(columns={'mean': 'g1'}), how='inner'
).join(gnp[['mean']].rename(columns={'mean': 'gn'}), how='inner')
m['mat'] = glib.AM.reindex(m.index)['mat']
m['continent'] = glib.AM.reindex(m.index)['continent']
m = m.dropna()
s0 = np.polyfit(m.mat, m.g0, 1)[0]
s1 = np.polyfit(m.mat, m.g1, 1)[0]
sn = np.polyfit(m.mat, m.gn, 1)[0]
print(f"\nGarden slopes with PHOTO-ONLY form index (n={len(m)} countries):")
print(f"  grown_only={s0:.4f}, recorded={s1:.4f}, native={sn:.4f}, gap={s1-s0:+.4f}, ratio g0/g1={s0/s1:.3f}")
# With continent FE
for lbl, sub in [("MAT < 15", m[m.mat < 15]), ("MAT >= 15", m[m.mat >= 15])]:
    print(f"  {lbl:10s} (n={len(sub):3d}): grown_only={np.polyfit(sub.mat, sub.g0, 1)[0]:.4f}, recorded={np.polyfit(sub.mat, sub.g1, 1)[0]:.4f}, native={np.polyfit(sub.mat, sub.gn, 1)[0]:.4f}")
# Continent FE
mc = m.copy()
for col in ['mat', 'g0', 'g1', 'gn']:
    mc[col] = mc[col] - mc.groupby('continent')[col].transform('mean')
print(f"  Continent FE (n={len(mc)}): grown_only={np.polyfit(mc.mat, mc.g0, 1)[0]:.4f}, recorded={np.polyfit(mc.mat, mc.g1, 1)[0]:.4f}, native={np.polyfit(mc.mat, mc.gn, 1)[0]:.4f}")

# Also test Fig 3a with fti_photo!
nat_pairs = set(zip(D[D.introduced == 0]['taxon'], D[D.introduced == 0]['continent']))
D2 = D.copy()
D2['fti_photo'] = D2['taxon'].map(S['fti_photo'])
D2['other_cont'] = [(t, c) not in nat_pairs for t, c in zip(D2['taxon'], D2['continent'])]
in_ph = D2[(D2.introduced == 1) & D2.other_cont].groupby('area')['fti_photo'].agg(['mean', 'count'])
na_ph = D2[D2.introduced == 0].groupby('area')['fti_photo'].agg(['mean', 'count'])
m3 = in_ph[in_ph['count'] >= 50][['mean']].rename(columns={'mean': 'int'}).join(
    na_ph[na_ph['count'] >= 200][['mean']].rename(columns={'mean': 'nat'}), how='inner'
)
m3['mat'] = glib.AM.reindex(m3.index)['mat']
m3 = m3.dropna()
sn3 = np.polyfit(m3.mat, m3.nat, 1)[0]
si3 = np.polyfit(m3.mat, m3['int'], 1)[0]
print(f"\nFig 3a with PHOTO-ONLY form index (n={len(m3)} countries): native={sn3:.4f}, introduced={si3:.4f}, ratio={si3/sn3:.3f}")

# Also test Fig 3a and 4a-b when we EXCLUDE species described in a flora of the recipient continent!
P_clean = P_oc[~P_oc['in_recip_flora']].copy()
g0c = P_clean[P_clean.est == 0].groupby('area')['fti'].agg(['mean', 'count'])
g1c = P_clean[P_clean.est == 1].groupby('area')['fti'].agg(['mean', 'count'])
mc2 = g0c[g0c['count'] >= 20][['mean']].rename(columns={'mean': 'g0'}).join(
    g1c[g1c['count'] >= 20][['mean']].rename(columns={'mean': 'g1'}), how='inner'
)
mc2['mat'] = glib.AM.reindex(mc2.index)['mat']
mc2 = mc2.dropna()
s0c = np.polyfit(mc2.mat, mc2.g0, 1)[0]
s1c = np.polyfit(mc2.mat, mc2.g1, 1)[0]
print(f"\nGarden slopes (other-continent pairs, EXCLUDING species in recipient-continent flora, n={len(mc2)}):")
print(f"  grown_only={s0c:.4f}, recorded={s1c:.4f}, gap={s1c-s0c:+.4f}, ratio={s0c/s1c:.3f}")
