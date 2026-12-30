"""Independent verification of key quantitative claims in round 5 material."""
import os, sys
import numpy as np
import pandas as pd
import scipy.sparse as sps
from numpy.linalg import lstsq
from scipy.linalg import solve as sp_solve

sys.path.insert(0, "/mnt/data1/leechuck/paper-j/garden")
import lib as glib
import d_within_lib as W

print("=" * 72)
print("1. CHECK FIGURE 4c: INVASIVE THRESHOLD minsp=10 vs minsp=20")
print("=" * 72)
P = glib.pairs()
gn = pd.read_parquet(glib.G + "data/glonaf.parquet")
ga = set(open(glib.G + "data/glonaf_areas.txt").read().split())
gs = gn.set_index(["taxon", "area"]).status
Q = P[P.area.isin(ga)].copy()
Q["gl"] = gs.reindex(pd.MultiIndex.from_frame(Q[["taxon", "area"]])).values

for inv_min in [10, 20]:
    st = {
        "grown_neither": glib.region_means(Q[(Q.est == 0) & Q.gl.isna()], "fti", 20),
        "wcvp_only": glib.region_means(Q[(Q.est == 1) & Q.gl.isna()], "fti", 20),
        "naturalised": glib.region_means(Q[Q.gl == "Naturalized"], "fti", 20),
        "invasive": glib.region_means(Q[Q.gl == "Invasive"], "fti", inv_min),
        "native": glib.native_means("fti", 20),
    }
    d3, k3, o3, B3, BB3 = glib.slopes(st)
    inv_counts = Q[Q.gl == "Invasive"].groupby("area").size().reindex(d3.index)
    n_under_20 = int((inv_counts < 20).sum())
    print(f"\nminsp(invasive)={inv_min}: n_countries={len(d3)}, blocks={d3.l2.nunique()}, countries_with_<20_invasive={n_under_20}, min_inv={int(inv_counts.min())}, median_inv={inv_counts.median():.1f}")
    for i, k in enumerate(k3):
        lo, hi = glib.q(BB3[:, i])
        print(f"  {k:16s}: {o3[i]:.3f} ({lo:.3f} to {hi:.3f})")

print("\n" + "=" * 72)
print("2. REBUILD SOURCE-CONTROLLED FTI (fti_ctrl) & RUN FULL BOOTSTRAP CIs")
print("=" * 72)
S = pd.read_parquet("/mnt/data1/leechuck/paper-j/garden/data/sp.parquet")
D = pd.read_parquet("/mnt/data2/leechuck/paper-h/intro/data/dist.parquet")
src = pd.read_parquet("/mnt/data2/leechuck/paper-h/intro/data/src.parquet")

top_src = src["sources"].value_counts().head(25).index.tolist()
sp_src = src[src["sources"].isin(top_src)].assign(v=1).pivot_table(index="taxon", columns="sources", values="v", fill_value=0)
# Also ALL 39 sources!
all_src = src["sources"].value_counts().index.tolist()
sp_all_src = src.assign(v=1).pivot_table(index="taxon", columns="sources", values="v", fill_value=0)

CD = "/mnt/data2/leechuck/paper-g/f/climlink/data/"
taxa = pd.read_parquet(CD + "taxa.parquet")
cls = pd.read_csv(CD + "classes.tsv", sep="\t")
tc = pd.read_parquet(CD + "tc.parquet")
M = pd.read_parquet("/mnt/data1/leechuck/paper-f/climlink/data/pool.parquet").drop_duplicates("taxon")
Sf = taxa.merge(M, on="taxon", how="inner")
Sf = Sf[(Sf.n_statements >= 10) & Sf.mat.notna() & Sf.logmap.notna() & Sf.family.notna()].reset_index(drop=True)
Sf["s"] = np.arange(len(Sf))
nS = len(Sf)
t2s = pd.Series(Sf.s.values, index=Sf.t.values)
tc = tc[tc.t.isin(t2s.index)].copy()
tc["s"] = t2s.reindex(tc.t).values
X = sps.csc_matrix((np.ones(len(tc), np.float32), (tc.s.values, tc.k.values)), shape=(nS, len(cls)))
nk = np.asarray(X.sum(0)).ravel()
keep = np.flatnonzero((nk >= 200) & (nk <= 0.9 * nS))
Xk = X[:, keep].tocsr().astype("float64")

Z = sp_src.reindex(Sf["taxon"]).fillna(0.0).values.astype("float64")
fam = pd.factorize(Sf.family)[0]
rng = np.random.default_rng(5)
fold = rng.integers(0, 10, fam.max() + 1)[fam]
y_mat = Sf.mat.values

def ridge_with_src(Xa, Za, ya, alpha=1000.0):
    n = Xa.shape[0]; p = Xa.shape[1]; q = Za.shape[1]
    mux = np.asarray(Xa.mean(0)).ravel(); muz = Za.mean(0); ym = ya.mean()
    Gxx = (Xa.T @ Xa).toarray() - n * np.outer(mux, mux) + alpha * np.eye(p)
    Gxz = (Xa.T @ Za) - n * np.outer(mux, muz)
    Gzz = (Za.T @ Za) - n * np.outer(muz, muz) + 1.0 * np.eye(q)
    G = np.block([[Gxx, Gxz], [Gxz.T, Gzz]])
    rhs = np.concatenate([Xa.T @ (ya - ym), Za.T @ (ya - ym)])
    sol = sp_solve(G, rhs, assume_a="pos")
    bx, bz = sol[:p], sol[p:]
    c = ym - mux @ bx - muz @ bz
    return bx, bz, c

fti_ctrl = np.zeros(nS)
for f in range(10):
    tr = fold != f
    bx, bz, c = ridge_with_src(Xk[tr], Z[tr], y_mat[tr], 1000.0)
    fti_ctrl[~tr] = Xk[~tr] @ bx + c
Sf["fti_ctrl"] = fti_ctrl
fti_ctrl_map = Sf.set_index("taxon")["fti_ctrl"]

# Inject fti_ctrl into glib.S
S_ext = S.copy()
S_ext["fti_ctrl"] = fti_ctrl_map.reindex(S_ext.index)
S_ext["fti_ctrl_fam"] = S_ext["fti_ctrl"] - S_ext.groupby("family")["fti_ctrl"].transform("mean")
S_ext["fti_ctrl_gen"] = S_ext["fti_ctrl"] - S_ext.groupby("genus")["fti_ctrl"].transform("mean")

P["fti_ctrl"] = P["taxon"].map(S_ext["fti_ctrl"])
P["fti_ctrl_fam"] = P["taxon"].map(S_ext["fti_ctrl_fam"])
P["fti_ctrl_gen"] = P["taxon"].map(S_ext["fti_ctrl_gen"])
Q["fti_ctrl"] = Q["taxon"].map(S_ext["fti_ctrl"])

def native_col(col, minsp=20):
    n = D[D.introduced == 0][["taxon", "area"]]
    n = n[n.taxon.isin(S_ext.index)].copy()
    n["v"] = S_ext[col].reindex(n.taxon).values
    return glib.region_means(n, "v", minsp)

print("\n--- 2a. Fig 3a (Other-continent introductions) with block bootstrap ---")
nat_pairs = set(zip(D[D.introduced == 0]["taxon"], D[D.introduced == 0]["continent"]))
D_sub = D[D["taxon"].isin(S_ext.index)].copy()
D_sub["fti"] = D_sub["taxon"].map(S_ext["fti"])
D_sub["fti_ctrl"] = D_sub["taxon"].map(S_ext["fti_ctrl"])
D_sub["other_cont"] = [(t, c) not in nat_pairs for t, c in zip(D_sub["taxon"], D_sub["continent"])]
for col in ["fti", "fti_ctrl"]:
    s = {
        "native": glib.region_means(D_sub[D_sub.introduced == 0], col, 200),
        "intro": glib.region_means(D_sub[(D_sub.introduced == 1) & D_sub.other_cont], col, 50),
    }
    dd, ks, ob, B, BB = glib.slopes(s, nboot=2000, seed=0)
    r_obs = ob[1] / ob[0]
    r_lo, r_hi = glib.q(BB[:, 1] / BB[:, 0])
    print(f"  {col:10s}: n={len(dd)} blocks={dd.l2.nunique()} nat={ob[0]:.4f} int={ob[1]:.4f} ratio={r_obs:.3f} (block 95% CI {r_lo:.3f} to {r_hi:.3f})")

print("\n--- 2b. Fig 4a-b (Garden slopes) with fti_ctrl & block bootstrap ---")
for label, sub, col in [
    ("All 187, raw fti", P, "fti"),
    ("All 187, fti_ctrl", P, "fti_ctrl"),
    ("All 187, fti_ctrl within-family", P, "fti_ctrl_fam"),
    ("All 187, fti_ctrl within-genus", P, "fti_ctrl_gen"),
    ("MAT < 15, raw fti", P[P.mat < 15], "fti"),
    ("MAT >= 15, raw fti", P[P.mat >= 15], "fti"),
    ("MAT < 15, fti_ctrl", P[P.mat < 15], "fti_ctrl"),
    ("MAT >= 15, fti_ctrl", P[P.mat >= 15], "fti_ctrl"),
]:
    s = {
        "grown only": glib.region_means(sub[sub.est == 0], col, 20),
        "grown and established": glib.region_means(sub[sub.est == 1], col, 20),
        "native": native_col(col, 20),
    }
    r = glib.gap_row(label, s)
    print(f"  {label:32s}: n={r['regions']:3d} grown={r['slope grown only']:+.4f} rec={r['slope grown and established']:+.4f} nat={r['slope native']:+.4f} gap={r['gap']:+.4f} (blk {r['gap lo (blocks)']:+.4f} to {r['gap hi (blocks)']:+.4f}) ratio={r['planting share']:.3f} (blk {r['share lo (blocks)']:.3f} to {r['share hi (blocks)']:.3f})")

# Continent means removed with fti_ctrl
s_ctrl = {
    "grown only": glib.region_means(P[P.est == 0], "fti_ctrl", 20),
    "grown and established": glib.region_means(P[P.est == 1], "fti_ctrl", 20),
    "native": native_col("fti_ctrl", 20),
}
dc = pd.concat(s_ctrl, axis=1).join(glib.AM).dropna()
for c_ in ["mat", "grown only", "grown and established", "native"]:
    dc[c_] = dc[c_] - dc.groupby("continent")[c_].transform("mean")
# Bootstrap over l2 blocks
rng = np.random.default_rng(0)
blk = dc.l2.values; ub = np.unique(blk); idx = {u: np.where(blk == u)[0] for u in ub}
def fit_dc(ii):
    x = dc["mat"].values[ii]; x = x - x.mean()
    y0 = dc["grown only"].values[ii]; y0 = y0 - y0.mean()
    y1 = dc["grown and established"].values[ii]; y1 = y1 - y1.mean()
    yn = dc["native"].values[ii]; yn = yn - yn.mean()
    return np.array([x @ y0, x @ y1, x @ yn]) / (x @ x)
ob_c = fit_dc(np.arange(len(dc)))
BB_c = np.array([fit_dc(np.concatenate([idx[u] for u in rng.choice(ub, len(ub))])) for _ in range(1000)])
gl, gh = glib.q(BB_c[:, 1] - BB_c[:, 0])
print(f"  {'Continent FE, fti_ctrl':32s}: n={len(dc):3d} grown={ob_c[0]:+.4f} rec={ob_c[1]:+.4f} nat={ob_c[2]:+.4f} gap={ob_c[1]-ob_c[0]:+.4f} (blk {gl:+.4f} to {gh:+.4f})")

print("\n--- 2c. Fig 4c (Status continuum) with fti_ctrl (inv_min=10 and inv_min=20) ---")
for inv_min in [10, 20]:
    st = {
        "grown_neither": glib.region_means(Q[(Q.est == 0) & Q.gl.isna()], "fti_ctrl", 20),
        "wcvp_only": glib.region_means(Q[(Q.est == 1) & Q.gl.isna()], "fti_ctrl", 20),
        "naturalised": glib.region_means(Q[Q.gl == "Naturalized"], "fti_ctrl", 20),
        "invasive": glib.region_means(Q[Q.gl == "Invasive"], "fti_ctrl", inv_min),
        "native": native_col("fti_ctrl", 20),
    }
    d3, k3, o3, B3, BB3 = glib.slopes(st)
    print(f"  fti_ctrl, minsp(inv)={inv_min} (n={len(d3)}):")
    for i, k in enumerate(k3):
        lo, hi = glib.q(BB3[:, i])
        print(f"    {k:16s}: {o3[i]:.3f} ({lo:.3f} to {hi:.3f})")

print("\n--- 2d. Fig 3d (FirstRecords) with fti_ctrl + location bootstrap ---")
fr_dir = "/mnt/data2/leechuck/paper-h/intro/dl/seebens/"
if os.path.exists(fr_dir):
    d = pd.read_csv(fr_dir + "dataset_public.csv", sep=";", dtype=str, encoding="latin-1")
    t = pd.read_csv(fr_dir + "taxonomy_table_public.csv", dtype=str, low_memory=False, encoding="latin-1").drop_duplicates("taxonID")
    d = d.merge(t[["taxonID", "species", "kingdom", "phylum"]], on="taxonID", how="left")
    d = d[d.phylum == "Tracheophyta"].copy()
    d["yr"] = pd.to_numeric(d.firstRecordEvent.str.extract(r"(\d{4})")[0], errors="coerce")
    d = d[d.yr.between(1500, 2025) & d.species.notna()]
    w = pd.read_csv("/mnt/data2/leechuck/flopoontology/local-corpora/wcvp/raw/wcvp_distribution.csv", sep="|", usecols=["area_code_l3", "area"]).dropna().drop_duplicates("area_code_l3")
    mt = D.drop_duplicates("area").set_index("area")[["mat", "continent"]]
    norm = lambda s: s.str.lower().str.replace(r"[^a-z ]", "", regex=True).str.replace(r"\b(is|islands?|the|rep|republic)\b", "", regex=True).str.split().str.join(" ")
    w["k"] = norm(w.area); w["T"] = w.area_code_l3.str.upper().map(mt["mat"])
    nm = w.dropna(subset=["T"]).drop_duplicates("k").set_index("k")
    multi = {'united states':'ALA ARI ARK CAL COL CNT DEL FLA GEO IDA ILL INI IOW KAN KTY LOU MAI MAS MIC MIN MSI MSO MNT MRY NCA NDA NEB NEV NWH NWJ NWM NWY OHI OKL ORE PEN RHO SCA SDA TEN TEX UTA VER VRG WAS WIS WVA WYO','china':'CHC CHS CHN CHQ CHI CHM CHT','south africa':'CPP TVL OFS NAT','australia':'NSW NTA QLD SOA TAS VIC WAU','new zealand':'NZN NZS','mexico':'MXC MXE MXG MXN MXS MXT','canada':'ABT BRC MAN NBR NSC ONT QUE SAS','argentina':'AGE AGS AGW','brazil':'BZC BZE BZL BZN BZS','chile':'CLC CLN CLS','united kingdom':'GRB','great britain':'GRB','russia':'RUC RUE RUN RUS RUW','japan':'JAP','south korea':'KOR','taiwan':'TAI','czech republic':'CZE','czechia':'CZE','slovakia':'CZE','belgium':'BGM','hawaiian':'HAW','hawaii':'HAW','czech':'CZE','bhutan':'EHM','estonia':'BLT','lithuania':'BLT','latvia':'BLT','indonesia':'JAW SUM BOR SUL MOL LSI NWG','sardinia':'SAR','corsica':'COR','democratic of congo':'ZAI','bermuda':'BER','hong kong':'CHS','tristan da cunha':'TDC','lord howe':'NFK','north korea':'KOR'}
    multi["united states of america"] = multi["usa"] = multi["united states"]
    ad = w.set_index("area_code_l3")["T"]
    d["k"] = norm(d.location)
    u = pd.Series({k: (ad.reindex(multi[k].split()).mean() if k in multi else nm["T"].get(k, np.nan)) for k in d.k.unique()})
    d["T"] = d.k.map(u)
    d = d.dropna(subset=["T"])
    d = d[d.species.isin(S_ext.index)].sort_values("yr").drop_duplicates(["species", "k"])
    for col in ["fti", "fti_ctrl", "fti_ctrl_fam"]:
        d[col] = d.species.map(S_ext[col])
        e = d[d.yr < 1900].groupby("k")[col].agg(["mean", "size"])
        l = d[d.yr >= 1950].groupby("k")[col].agg(["mean", "size"])
        m = e.join(l, lsuffix="e", rsuffix="l").dropna()
        m = m[(m.sizee >= 5) & (m.sizel >= 5)]
        x = u.reindex(m.index).values; ye = m.meane.values; yl = m.meanl.values
        se = np.polyfit(x, ye, 1)[0]; sl = np.polyfit(x, yl, 1)[0]
        rng = np.random.default_rng(0); diffs = []
        for _ in range(2000):
            ii = rng.integers(0, len(x), len(x))
            diffs.append(np.polyfit(x[ii], ye[ii], 1)[0] - np.polyfit(x[ii], yl[ii], 1)[0])
        lo, hi = np.percentile(diffs, [2.5, 97.5])
        print(f"  {col:14s} (n_loc={len(m)}): <1900={se:.4f}, >=1950={sl:.4f}, diff={se-sl:+.4f} (95% CI {lo:+.4f} to {hi:+.4f}), ratio={se/sl:.2f}")
