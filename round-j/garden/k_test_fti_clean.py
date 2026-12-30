import sys
import numpy as np
import pandas as pd
from numpy.linalg import lstsq

sys.path.insert(0, '/mnt/data1/leechuck/paper-j/garden')
import lib as glib

S = pd.read_parquet('/mnt/data1/leechuck/paper-j/garden/data/sp.parquet')
D = pd.read_parquet('/mnt/data2/leechuck/paper-h/intro/data/dist.parquet')
src = pd.read_parquet('/mnt/data2/leechuck/paper-h/intro/data/src.parquet')
M = pd.read_parquet('/mnt/data2/leechuck/paper-g/e/macro/data/master.parquet')
P = glib.pairs()

# 1. Build a COMPLETE (no missingness!) photo-predicted form index from master.parquet ph_* columns
ph_cols = ['ph_height', 'ph_leaf_length', 'ph_leaf_width', 'ph_seed_length',
           'ph_fruit_length', 'ph_flower_diameter', 'ph_woody', 'ph_annual', 'ph_spiny', 'ph_fleshy', 'ph_compound']
M_ph = M[ph_cols].dropna()
print(f"master.parquet complete ph_cols: {len(M_ph)} species")

# Align with S (which has Th, family, fti)
J = S[['fti', 'Th', 'family']].join(M_ph, how='inner').dropna()
print(f"Overlap S & complete ph_cols: {len(J)} species")

# Standardize ph_cols and fit family-held-out ridge regression predicting Th
X = J[ph_cols].values.astype(float)
y = J['Th'].values.astype(float)
fam = pd.factorize(J['family'])[0]
rng = np.random.default_rng(42)
fold_f = rng.integers(0, 10, fam.max() + 1)
fold = fold_f[fam]
pred = np.zeros(len(J))
for f in range(10):
    tr = fold != f
    mu = X[tr].mean(0); sd = X[tr].std(0)
    Ztr = (X[tr] - mu) / sd
    Zte = (X[~tr] - mu) / sd
    ym = y[tr].mean()
    b = np.linalg.solve(Ztr.T @ Ztr + 10.0 * np.eye(Ztr.shape[1]), Ztr.T @ (y[tr] - ym))
    pred[~tr] = Zte @ b + ym
J['fti_ph12'] = pred
print(f"r(fti_ph12, Th) = {np.corrcoef(J.fti_ph12, J.Th)[0,1]:.4f}, r(fti, Th) = {np.corrcoef(J.fti, J.Th)[0,1]:.4f}, r(fti_ph12, fti) = {np.corrcoef(J.fti_ph12, J.fti)[0,1]:.4f}")

# Also build a COMPLETE photo-predicted form index using ALL 144k species (even those without flora descriptions!)
# Wait: M has 'mat' (native range MAT) and 'family' for all 365k species!
M_all = M[ph_cols + ['mat', 'family']].dropna()
Xa = M_all[ph_cols].values.astype(float); ya = M_all['mat'].values.astype(float)
fama = pd.factorize(M_all['family'])[0]
fold_fa = np.random.default_rng(42).integers(0, 10, fama.max() + 1)
folda = fold_fa[fama]
preda = np.zeros(len(M_all))
for f in range(10):
    tr = folda != f
    mu = Xa[tr].mean(0); sd = Xa[tr].std(0)
    Ztr = (Xa[tr] - mu) / sd; Zte = (Xa[~tr] - mu) / sd; ym = ya[tr].mean()
    b = np.linalg.solve(Ztr.T @ Ztr + 10.0 * np.eye(Ztr.shape[1]), Ztr.T @ (ya[tr] - ym))
    preda[~tr] = Zte @ b + ym
M_all['fti_ph12_all'] = preda
print(f"ALL photographed species (n={len(M_all)}): r(fti_ph12_all, mat) = {np.corrcoef(M_all.fti_ph12_all, M_all.mat)[0,1]:.4f}")

# Check flora-source R2 on J
top_src = src['sources'].value_counts().head(25).index.tolist()
sp_src = src[src['sources'].isin(top_src)].assign(v=1).pivot_table(index='taxon', columns='sources', values='v', fill_value=0)
Js = J.join(sp_src, how='inner')
for nm in ['fti', 'fti_ph12']:
    wf_y = Js[nm] - Js.groupby('family')[nm].transform('mean')
    wf_t = Js['Th'] - Js.groupby('family')['Th'].transform('mean')
    wf_s = Js[top_src] - Js.groupby('family')[top_src].transform('mean')
    b_s = lstsq(np.column_stack([wf_t.values, wf_s.values]), wf_y.values, rcond=None)[0]
    r2_s = 1 - np.var(wf_y - wf_s.values @ lstsq(wf_s.values, wf_y.values, rcond=None)[0]) / np.var(wf_y)
    r2_t = np.corrcoef(wf_y, wf_t)[0,1]**2
    print(f"  {nm:10s}: within-fam R2(Th)={r2_t:.4f}, R2(sources)={r2_s:.4f}, max|src shift|={np.abs(b_s[1:]).max():.3f} C")

# Compare raw fti vs fti_ph12 on THE EXACT SAME SPECIES in Fig 4a-b (and MAT < 15 vs >= 15, and continent FE)
P_same = P[P['taxon'].isin(J.index)].copy()
P_same['fti_ph12'] = P_same['taxon'].map(J['fti_ph12'])
D_same = D[(D.introduced == 0) & D['taxon'].isin(J.index)].copy()
D_same['fti'] = D_same['taxon'].map(J['fti'])
D_same['fti_ph12'] = D_same['taxon'].map(J['fti_ph12'])

print("\n=== SAME SPECIES (photographed flora species, n_sp_in_J={}) ===".format(len(J)))
for col in ['fti', 'fti_ph12']:
    g0 = P_same[P_same.est == 0].groupby('area')[col].agg(['mean', 'count'])
    g1 = P_same[P_same.est == 1].groupby('area')[col].agg(['mean', 'count'])
    gn = D_same.groupby('area')[col].agg(['mean', 'count'])
    m = g0[g0['count'] >= 20][['mean']].rename(columns={'mean': 'g0'}).join(
        g1[g1['count'] >= 20][['mean']].rename(columns={'mean': 'g1'}), how='inner'
    ).join(gn[['mean']].rename(columns={'mean': 'gn'}), how='inner')
    m['mat'] = glib.AM.reindex(m.index)['mat']
    m['continent'] = glib.AM.reindex(m.index)['continent']
    m = m.dropna()
    s0 = np.polyfit(m.mat, m.g0, 1)[0]; s1 = np.polyfit(m.mat, m.g1, 1)[0]; sn = np.polyfit(m.mat, m.gn, 1)[0]
    print(f"  {col:10s} ALL (n={len(m):3d}): grown_only={s0:.4f}, recorded={s1:.4f}, native={sn:.4f}, gap={s1-s0:+.4f}, ratio={s0/s1:.3f}")
    for lbl, sub in [("MAT<15", m[m.mat < 15]), ("MAT>=15", m[m.mat >= 15])]:
        a0 = np.polyfit(sub.mat, sub.g0, 1)[0]; a1 = np.polyfit(sub.mat, sub.g1, 1)[0]; an = np.polyfit(sub.mat, sub.gn, 1)[0]
        print(f"    {lbl:8s} (n={len(sub):3d}): grown_only={a0:.4f}, recorded={a1:.4f}, native={an:.4f}, gap={a1-a0:+.4f}")
    mc = m.copy()
    for c in ['mat', 'g0', 'g1', 'gn']:
        mc[c] -= mc.groupby('continent')[c].transform('mean')
    a0 = np.polyfit(mc.mat, mc.g0, 1)[0]; a1 = np.polyfit(mc.mat, mc.g1, 1)[0]; an = np.polyfit(mc.mat, mc.gn, 1)[0]
    print(f"    ContFE   (n={len(mc):3d}): grown_only={a0:.4f}, recorded={a1:.4f}, native={an:.4f}, gap={a1-a0:+.4f}")

# Compare Fig 3a on SAME species
nat_pairs = set(zip(D[D.introduced == 0]['taxon'], D[D.introduced == 0]['continent']))
D3 = D[D['taxon'].isin(J.index)].copy()
D3['fti'] = D3['taxon'].map(J['fti'])
D3['fti_ph12'] = D3['taxon'].map(J['fti_ph12'])
D3['other_cont'] = [(t, c) not in nat_pairs for t, c in zip(D3['taxon'], D3['continent'])]
print("\n=== FIG 3a ON SAME SPECIES ===")
for col in ['fti', 'fti_ph12']:
    in_m = D3[(D3.introduced == 1) & D3.other_cont].groupby('area')[col].agg(['mean', 'count'])
    na_m = D3[D3.introduced == 0].groupby('area')[col].agg(['mean', 'count'])
    m3 = in_m[in_m['count'] >= 50][['mean']].rename(columns={'mean': 'int'}).join(
        na_m[na_m['count'] >= 200][['mean']].rename(columns={'mean': 'nat'}), how='inner'
    )
    m3['mat'] = glib.AM.reindex(m3.index)['mat']
    m3 = m3.dropna()
    sn3 = np.polyfit(m3.mat, m3.nat, 1)[0]; si3 = np.polyfit(m3.mat, m3['int'], 1)[0]
    print(f"  {col:10s} (n={len(m3):3d}): native={sn3:.4f}, introduced={si3:.4f}, ratio={si3/sn3:.3f}")

# Also check GloNAF status continuum (Fig 4c) on SAME species for fti vs fti_ph12!
gn_df = pd.read_parquet('/mnt/data1/leechuck/paper-j/garden/data/glonaf.parquet')
ga = set(open('/mnt/data1/leechuck/paper-j/garden/data/glonaf_areas.txt').read().split())
gs = gn_df.set_index(['taxon', 'area']).status
Q = P_same[P_same.area.isin(ga)].copy()
Q['gl'] = gs.reindex(pd.MultiIndex.from_frame(Q[['taxon', 'area']])).values
print("\n=== FIG 4c STATUS CONTINUUM ON SAME SPECIES ===")
for col in ['fti', 'fti_ph12']:
    d_st = {}
    for nm, sub, mn in [
        ('grown_neither', Q[(Q.est==0) & Q.gl.isna()], 20),
        ('wcvp_only', Q[(Q.est==1) & Q.gl.isna()], 20),
        ('naturalised', Q[Q.gl=='Naturalized'], 20),
        ('invasive', Q[Q.gl=='Invasive'], 10),
        ('native', D_same, 20),
    ]:
        g = sub.groupby('area')[col].agg(['mean', 'count'])
        d_st[nm] = g[g['count'] >= mn]['mean']
    df_st = pd.DataFrame(d_st).dropna()
    mat_st = glib.AM.reindex(df_st.index)['mat']
    sls = {k: round(np.polyfit(mat_st, df_st[k], 1)[0], 4) for k in df_st.columns}
    print(f"  {col:10s} (n={len(df_st):2d}): {sls}")
