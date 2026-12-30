import os, json, gzip, csv
import numpy as np
import pandas as pd

print("=== CHECK 1: EXACT SPECIES UNION COUNTS (FIG 1c & '200,000 SPECIES') ===")
p_any = "/home/leechuck/tmp/paper-d/gaps/any_species.tsv.gz"
p_master = "/home/leechuck/tmp/paper-d/gaps/master.tsv.gz"
p_lookup = "/home/leechuck/tmp/paper-d/earth/out/name_lookup.tsv.gz"
TV = "/mnt/data2/leechuck/flopoontology/local-corpora/trait-vision/"

if os.path.exists(p_any):
    a = pd.read_csv(p_any, sep="\t")
    print("any_species rows:", len(a), "cols:", list(a.columns))
    for c in a.columns:
        if c != "taxon":
            print(f"  {c}: {int(a[c].sum())}")
    cur = a["gift"] | a["aus"] | a["trym"]
    print(f"  curated (gift|aus|trym): {int(cur.sum())}")
    for colset in [["flora", "photo"], ["flora", "photo", "sheet"], ["flora", "photo", "sheet", "gift", "aus", "trym"]]:
        if all(c in a.columns for c in colset):
            u = a[colset].any(axis=1)
            print(f"  union({colset}): {int(u.sum())}")
    if all(c in a.columns for c in ["flora", "photo", "sheet"]):
        print(f"  photo without flora: {int((a['photo'] & ~a['flora']).sum())}")
        print(f"  sheet without photo: {int((a['sheet'] & ~a['photo']).sum())}")
        print(f"  sheet without flora: {int((a['sheet'] & ~a['flora']).sum())}")
        print(f"  sheet without flora OR photo: {int((a['sheet'] & ~a['flora'] & ~a['photo']).sum())}")
        flopo_all = a["flora"] | a["photo"] | a["sheet"]
        print(f"  FLOPO+images total (flora|photo|sheet): {int(flopo_all.sum())}")
        print(f"  FLOPO+images NOT in curated: {int((flopo_all & ~cur).sum())}")
        print(f"  curated NOT in FLOPO+images: {int((cur & ~flopo_all).sum())}")

# Also check predicted-layer species count directly
for fn in ["predicted-layer/predicted-traits.tsv.gz", "predicted-layer/predicted-sizes.tsv.gz"]:
    fp = TV + fn
    if os.path.exists(fp):
        df = pd.read_csv(fp, sep="\t", usecols=["taxon", "evidence"], quoting=csv.QUOTE_NONE)
        print(f"  {fn}: rows={len(df)}, unique_taxa={df['taxon'].nunique()}, evidence={df['evidence'].value_counts().to_dict()}")

print("\n=== CHECK 2: COMPARE INDEX.PARQUET VERSIONS ===")
idx_paths = {
    "paper-g/f/sort": "/mnt/data2/leechuck/paper-g/f/sort/data/index.parquet",
    "paper-h/intro/new": "/mnt/data2/leechuck/paper-h/intro/new/data/index.parquet",
    "paper-f/sort": "/mnt/data1/leechuck/paper-f/sort/data/index.parquet",
    "garden/sp": "/mnt/data1/leechuck/paper-j/garden/data/sp.parquet",
}
idxs = {}
for k, p in idx_paths.items():
    if os.path.exists(p):
        d = pd.read_parquet(p)
        print(f"  {k}: shape={d.shape}, cols={list(d.columns)[:12]}")
        idxs[k] = d
if "paper-g/f/sort" in idxs and "paper-h/intro/new" in idxs:
    a1 = idxs["paper-g/f/sort"].drop_duplicates("taxon").set_index("taxon")
    a2 = idxs["paper-h/intro/new"].drop_duplicates("taxon").set_index("taxon")
    sh = a1.index.intersection(a2.index)
    print(f"  paper-g vs paper-h/new: shared={len(sh)}, max|fti diff|={(a1.loc[sh,'fti']-a2.loc[sh,'fti']).abs().max():.6f}, corr={np.corrcoef(a1.loc[sh,'fti'], a2.loc[sh,'fti'])[0,1]:.6f}")

print("\n=== CHECK 3: FLORA-SOURCE CONFOUNDING IN FORM INDEX (FTI) ===")
S = pd.read_parquet("/mnt/data1/leechuck/paper-j/garden/data/sp.parquet")
D = pd.read_parquet("/mnt/data2/leechuck/paper-h/intro/data/dist.parquet")
L = pd.read_parquet("/mnt/data1/leechuck/paper-j/garden/data/lists.parquet")
O = pd.read_parquet("/mnt/data1/leechuck/paper-j/garden/data/occ.parquet")

# Load flora sources per species
src_p = "/mnt/data2/leechuck/paper-h/intro/data/src.parquet"
if not os.path.exists(src_p):
    # build from labels-v6
    l = pd.read_csv(TV + "labels-v6.tsv", sep="\t", usecols=["taxon", "sources"])
    src = l.dropna().drop_duplicates().assign(sources=lambda x: x.sources.str.split("[|,;]")).explode("sources").drop_duplicates()
else:
    src = pd.read_parquet(src_p)
print("src rows:", len(src), "unique taxa:", src["taxon"].nunique(), "top sources:")
print(src["sources"].value_counts().head(15).to_string())

# Also check if we can get sources directly from climlink taxa.parquet or atlas!
clim_taxa = "/mnt/data2/leechuck/paper-g/f/climlink/data/taxa.parquet"
if os.path.exists(clim_taxa):
    ct = pd.read_parquet(clim_taxa)
    print("climlink taxa.parquet:", ct.shape, list(ct.columns))

# Check how strongly flora source predicts fti CONDITIONAL on Th (home temperature) and family!
# Build indicator matrix for top 25 sources
top_src = src["sources"].value_counts().head(25).index.tolist()
sp_src = src[src["sources"].isin(top_src)].assign(v=1).pivot_table(index="taxon", columns="sources", values="v", fill_value=0)
# Also track single-source species (WFO only)
n_src = src.groupby("taxon")["sources"].nunique()
wfo_only = src.groupby("taxon")["sources"].apply(lambda x: set(x) == {"wfo"})

J = S.join(sp_src, how="inner")
J["n_src"] = n_src.reindex(J.index)
J["wfo_only"] = wfo_only.reindex(J.index).fillna(False)
print(f"\nJoined S with flora sources: {len(J)} of {len(S)} species; wfo_only={int(J['wfo_only'].sum())}")

# R^2 of fti on Th alone vs Th + source indicators vs source indicators alone!
from numpy.linalg import lstsq
y = J["fti"].values
X_th = np.column_stack([np.ones(len(J)), J["Th"].values, J["Th"].values**2, J["Th"].values**3])
X_sr = np.column_stack([np.ones(len(J)), J[top_src].values])
X_both = np.column_stack([X_th, J[top_src].values])
def r2(X, y):
    b, *_ = lstsq(X, y, rcond=None)
    yhat = X @ b
    return 1 - np.var(y - yhat) / np.var(y), b

r2_th, _ = r2(X_th, y)
r2_sr, _ = r2(X_sr, y)
r2_both, b_both = r2(X_both, y)
print(f"FTI R^2 from cubic(Th): {r2_th:.4f}")
print(f"FTI R^2 from top-25 flora sources alone: {r2_sr:.4f}")
print(f"FTI R^2 from cubic(Th) + top-25 flora sources: {r2_both:.4f} (incremental R^2 = {r2_both - r2_th:.4f})")

# Within-family R^2!
J["fti_wf"] = J["fti"] - J.groupby("family")["fti"].transform("mean")
J["Th_wf"] = J["Th"] - J.groupby("family")["Th"].transform("mean")
# Demean sources within family too
sr_wf = J[top_src] - J.groupby("family")[top_src].transform("mean")
r2_wf_th, _ = r2(np.column_stack([J["Th_wf"].values]), J["fti_wf"].values)
r2_wf_sr, _ = r2(sr_wf.values, J["fti_wf"].values)
r2_wf_both, b_wf = r2(np.column_stack([J["Th_wf"].values, sr_wf.values]), J["fti_wf"].values)
print(f"Within-family FTI R^2 from Th_wf: {r2_wf_th:.4f}")
print(f"Within-family FTI R^2 from flora sources alone: {r2_wf_sr:.4f}")
print(f"Within-family FTI R^2 from Th_wf + flora sources: {r2_wf_both:.4f} (incremental R^2 = {r2_wf_both - r2_wf_th:.4f})")

print("\nWithin-family FTI shift (deg C) per flora source, holding Th constant:")
for name, coef in sorted(zip(top_src, b_wf[1:]), key=lambda x: x[1]):
    print(f"  {name:25s}: {coef:+.3f} C  (n={int(J[name].sum())})")

# CRITICAL CHECK: In the GARDEN dataset, compare flora sources of grown-only vs grown-and-recorded!
L1 = L[L["n_area"] == 1][["list_id", "area"]].drop_duplicates()
P = O.merge(L1, on="list_id")[["taxon", "area"]].drop_duplicates()
P = P[P["taxon"].isin(S.index)]
nat = set(zip(D[D.introduced == 0].taxon, D[D.introduced == 0].area))
intr = set(zip(D[D.introduced == 1].taxon, D[D.introduced == 1].area))
P["is_nat"] = [x in nat for x in zip(P.taxon, P.area)]
P = P[~P["is_nat"]].copy()
P["rec"] = [x in intr for x in zip(P.taxon, P.area)]
area_mat = D[["area", "mat", "continent"]].drop_duplicates("area").set_index("area")
P["mat"] = P["area"].map(area_mat["mat"])
P["cont"] = P["area"].map(area_mat["continent"])
P["fti"] = P["taxon"].map(S["fti"])
P["Th"] = P["taxon"].map(S["Th"])
P["family"] = P["taxon"].map(S["family"])
P["has_fna"] = P["taxon"].map(sp_src["eflora-fna"]).fillna(0) if "eflora-fna" in sp_src else 0
P["has_foc"] = P["taxon"].map(sp_src["eflora-foc"]).fillna(0) if "eflora-foc" in sp_src else 0
P["wfo_only"] = P["taxon"].map(wfo_only).fillna(False)

# Residualize FTI on flora sources within-species!
# Predict fti from top_src (and also from cubic(Th) + top_src)
b_sr = lstsq(X_sr, y, rcond=None)[0]
J["fti_sr_hat"] = X_sr @ b_sr
J["fti_no_src"] = J["fti"] - (J["fti_sr_hat"] - J["fti_sr_hat"].mean())
# Also residualize fti on source indicators ONLY (controlling for Th): remove b_both[4:] @ sources
J["fti_src_bias"] = J[top_src].values @ b_both[4:]
J["fti_debias"] = J["fti"] - J["fti_src_bias"]

P["fti_debias"] = P["taxon"].map(J["fti_debias"])
P["fti_src_bias"] = P["taxon"].map(J["fti_src_bias"])

def slope_table(df, col="fti", min_n=20, label=""):
    g0 = df[~df.rec].groupby("area").agg(m=(col, "mean"), n=(col, "count"), mat=("mat", "first"))
    g1 = df[df.rec].groupby("area").agg(m=(col, "mean"), n=(col, "count"), mat=("mat", "first"))
    m = g0.join(g1, lsuffix="_0", rsuffix="_1", how="inner")
    m = m[(m.n_0 >= min_n) & (m.n_1 >= min_n)]
    if len(m) < 5:
        print(f"  {label}: too few countries ({len(m)})")
        return
    s0 = np.polyfit(m.mat_0, m.m_0, 1)[0]
    s1 = np.polyfit(m.mat_0, m.m_1, 1)[0]
    print(f"  {label:48s}: n_ctry={len(m):3d} grown_only={s0:+.4f} recorded={s1:+.4f} gap={s1-s0:+.4f} ratio={s0/s1 if s1 else np.nan:.3f}")

print("\n=== CHECK 4: GARDEN SLOPES — BASELINE, FLORA-SOURCE DEBIASED, WFO-ONLY, COLD vs WARM ===")
slope_table(P, "fti", 20, "Baseline (all, raw fti)")
slope_table(P.dropna(subset=["fti_debias"]), "fti_debias", 20, "FTI minus source-bias (holding Th fixed)")
slope_table(P.dropna(subset=["fti_src_bias"]), "fti_src_bias", 20, "PURE FLORA-SOURCE BIAS component of FTI!")
slope_table(P[P["wfo_only"]], "fti", 20, "WFO-only species (single global source, min20)")
slope_table(P[P["wfo_only"]], "fti", 10, "WFO-only species (single global source, min10)")
slope_table(P[P["has_fna"] == 0], "fti", 20, "Excluding species in Flora of North America")
slope_table(P[(P["has_fna"] == 0) & (P["has_foc"] == 0)], "fti", 20, "Excluding FNA and Flora of China")
# Cold vs warm countries!
slope_table(P[P["mat"] < 15], "fti", 20, "Cold/temperate countries (MAT < 15 C)")
slope_table(P[P["mat"] >= 15], "fti", 20, "Warm/tropical countries (MAT >= 15 C)")
slope_table(P[P["mat"] < 12], "fti", 20, "Cold countries (MAT < 12 C)")
slope_table(P[P["mat"] >= 12], "fti", 20, "Warm countries (MAT >= 12 C)")
slope_table(P[(P["mat"] >= 0) & (P["mat"] < 15)], "fti", 20, "Temperate (0 <= MAT < 15 C)")

# Also check mean fti difference (recorded - grown_only) in cold vs warm countries!
g0 = P[~P.rec].groupby("area").agg(m0=("fti", "mean"), n0=("fti", "count"), mat=("mat", "first"))
g1 = P[P.rec].groupby("area").agg(m1=("fti", "mean"), n1=("fti", "count"))
M = g0.join(g1, how="inner")
M = M[(M.n0 >= 20) & (M.n1 >= 20)]
M["diff"] = M["m1"] - M["m0"]
print("\nMean (recorded - grown_only) FTI by country MAT bin:")
for lo, hi in [(-30, 5), (5, 10), (10, 15), (15, 20), (20, 25), (25, 35)]:
    sub = M[(M.mat >= lo) & (M.mat < hi)]
    if len(sub):
        print(f"  MAT [{lo:3d}, {hi:2d}): n={len(sub):2d}, mean_grown={sub.m0.mean():.2f}, mean_rec={sub.m1.mean():.2f}, diff={sub['diff'].mean():+.2f} C")

# Check flora-source share in cold countries: are recorded species much more likely to be in FNA/FOC than grown_only?
print("\nShare of pairs in FNA / FOC / WFO-only by MAT bin and status:")
for lo, hi in [(-30, 10), (10, 20), (20, 35)]:
    sub = P[(P.mat >= lo) & (P.mat < hi)]
    for st, nm in [(False, "grown_only"), (True, "recorded  ")]:
        x = sub[sub.rec == st]
        print(f"  MAT [{lo:3d},{hi:2d}) {nm}: n={len(x):6d}, FNA={x.has_fna.mean():.3f}, FOC={x.has_foc.mean():.3f}, wfo_only={x.wfo_only.mean():.3f}, mean_src_bias={x.fti_src_bias.mean():+.3f} C")
