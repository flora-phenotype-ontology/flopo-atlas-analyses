import os, sys
import numpy as np
import pandas as pd
import scipy.sparse as sps
from numpy.linalg import lstsq

S = pd.read_parquet("/mnt/data1/leechuck/paper-j/garden/data/sp.parquet")
D = pd.read_parquet("/mnt/data2/leechuck/paper-h/intro/data/dist.parquet")
src = pd.read_parquet("/mnt/data2/leechuck/paper-h/intro/data/src.parquet")

top_src = src["sources"].value_counts().head(25).index.tolist()
sp_src = src[src["sources"].isin(top_src)].assign(v=1).pivot_table(index="taxon", columns="sources", values="v", fill_value=0)
n_src = src.groupby("taxon")["sources"].nunique()
has_wfo = set(src[src["sources"] == "wfo"]["taxon"].unique())
wfo_only_set = set(n_src[n_src == 1].index) & has_wfo

J = S.join(sp_src, how="inner")
J["wfo_only"] = J.index.isin(wfo_only_set)

# Decompose FTI into cubic(Th) + source_bias
y = J["fti"].values
X_th = np.column_stack([np.ones(len(J)), J["Th"].values, J["Th"].values**2, J["Th"].values**3])
X_both = np.column_stack([X_th, J[top_src].values])
b_both = lstsq(X_both, y, rcond=None)[0]
J["fti_src_bias"] = J[top_src].values @ b_both[4:]
J["fti_debias"] = J["fti"] - J["fti_src_bias"]

# Also compute T_from_sources_only (predicting native Th from flora sources ALONE)
X_sr = np.column_stack([np.ones(len(J)), J[top_src].values])
b_sr = lstsq(X_sr, J["Th"].values, rcond=None)[0]
J["T_src_only"] = X_sr @ b_sr

print("=== A. REBUILD SOURCE-CONTROLLED FTI DIRECTLY FROM CLIMLINK TC.PARQUET ===")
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

# Align source matrix Z (top 25 flora sources) with Sf
Z_df = sp_src.reindex(Sf["taxon"]).fillna(0.0)
Z = Z_df.values.astype("float64")  # shape (nS, 25)
fam = pd.factorize(Sf.family)[0]
rng = np.random.default_rng(5)
fold_of_f = rng.integers(0, 10, fam.max() + 1)
fold = fold_of_f[fam]

# Joint ridge: y ~ Xk @ b_class + Z @ b_src + c (unpenalized Z or lightly penalized Z, penalized Xk)
# Then form-only prediction = Xk @ b_class + c (with source effects zeroed out!)
def ridge_with_src(Xa, Za, ya, alpha):
    n = Xa.shape[0]
    p = Xa.shape[1]; q = Za.shape[1]
    # Center both Xa, Za, ya
    mux = np.asarray(Xa.mean(0)).ravel()
    muz = Za.mean(0)
    ym = ya.mean()
    # Normal equations in block form
    Gxx = (Xa.T @ Xa).toarray() - n * np.outer(mux, mux) + alpha * np.eye(p)
    Gxz = (Xa.T @ Za) - n * np.outer(mux, muz)
    Gzz = (Za.T @ Za) - n * np.outer(muz, muz) + 1.0 * np.eye(q)
    G = np.block([[Gxx, Gxz], [Gxz.T, Gzz]])
    rhs = np.concatenate([Xa.T @ (ya - ym), Za.T @ (ya - ym)])
    sol = np.linalg.solve(G, rhs)
    bx, bz = sol[:p], sol[p:]
    c = ym - mux @ bx - muz @ bz
    return bx, bz, c

y_mat = Sf.mat.values
fti_ctrl = np.zeros(nS)
fti_src_part = np.zeros(nS)
for f in range(10):
    tr = fold != f
    bx, bz, c = ridge_with_src(Xk[tr], Z[tr], y_mat[tr], 1000.0)
    fti_ctrl[~tr] = Xk[~tr] @ bx + c
    fti_src_part[~tr] = Z[~tr] @ bz
Sf["fti_ctrl"] = fti_ctrl
Sf["fti_src_part"] = fti_src_part
Sf_idx = Sf.set_index("taxon")
J["fti_ctrl"] = Sf_idx["fti_ctrl"].reindex(J.index)
J["fti_src_part"] = Sf_idx["fti_src_part"].reindex(J.index)
print(f"Rebuilt source-controlled FTI (alpha=1000): corr(fti_ctrl, Th)={np.corrcoef(J.fti_ctrl, J.Th)[0,1]:.4f} (vs raw {np.corrcoef(J.fti, J.Th)[0,1]:.4f})")
J["fti_ctrl_wf"] = J["fti_ctrl"] - J.groupby("family")["fti_ctrl"].transform("mean")
J["Th_wf"] = J["Th"] - J.groupby("family")["Th"].transform("mean")
print(f"Within-family corr(fti_ctrl, Th)={np.corrcoef(J.fti_ctrl_wf, J.Th_wf)[0,1]:.4f} (vs raw {np.corrcoef(J.fti - J.groupby('family')['fti'].transform('mean'), J.Th_wf)[0,1]:.4f})")
print(f"corr(fti_ctrl, fti)={np.corrcoef(J.fti_ctrl, J.fti)[0,1]:.4f}")

# Check remaining source R^2 of fti_ctrl!
sr_wf = J[top_src] - J.groupby("family")[top_src].transform("mean")
b_chk = lstsq(np.column_stack([J["Th_wf"].values, sr_wf.values]), J["fti_ctrl_wf"].values, rcond=None)[0]
print("Max |within-family source shift| in fti_ctrl:", np.abs(b_chk[1:]).max().round(3), "C (vs 2.607 C in raw FTI)")

print("\n=== B. FIG 3a (OTHER-CONTINENT INTRODUCTIONS) ===")
# Vectorized other-continent check!
nat_pairs = set(zip(D[D.introduced == 0]["taxon"], D[D.introduced == 0]["continent"]))
D_sub = D[D["taxon"].isin(J.index)].copy()
for col in ("fti", "fti_ctrl", "fti_debias", "fti_src_bias", "T_src_only"):
    D_sub[col] = D_sub["taxon"].map(J[col])
D_sub["wfo_only"] = D_sub["taxon"].map(J["wfo_only"])
D_sub["other_cont"] = [(t, c) not in nat_pairs for t, c in zip(D_sub["taxon"], D_sub["continent"])]
nat_df = D_sub[D_sub.introduced == 0]
int_df = D_sub[(D_sub.introduced == 1) & D_sub.other_cont]

def intro_slopes(col, label, sub_int=None, sub_nat=None, min_int=50, min_nat=200):
    nd = nat_df if sub_nat is None else sub_nat
    id_ = int_df if sub_int is None else sub_int
    gn = nd.groupby("area").agg(mn=(col, "mean"), nn=(col, "count"), mat=("mat", "first"))
    gi = id_.groupby("area").agg(mi=(col, "mean"), ni=(col, "count"))
    m = gn.join(gi, how="inner")
    m = m[(m.nn >= min_nat) & (m.ni >= min_int)]
    sn = np.polyfit(m.mat, m.mn, 1)[0]
    si = np.polyfit(m.mat, m.mi, 1)[0]
    print(f"  {label:46s}: n={len(m):3d} nat={sn:+.4f} int={si:+.4f} ratio={si/sn if sn else np.nan:.3f}")

intro_slopes("fti", "Baseline (raw FTI)")
intro_slopes("fti_ctrl", "Source-controlled FTI (rebuilt with src FE)")
intro_slopes("fti_debias", "FTI minus source-bias (post-hoc)")
intro_slopes("fti_src_bias", "PURE FLORA-SOURCE BIAS component of FTI!")
intro_slopes("fti", "WFO-only species (min_int=20, min_nat=50)", int_df[int_df.wfo_only], nat_df[nat_df.wfo_only], 20, 50)

print("\n=== C. FIG 3d (FIRST RECORDS BEFORE 1900 vs AFTER 1950) ===")
fr_dir = "/mnt/data2/leechuck/paper-h/intro/dl/seebens/"
if not os.path.exists(fr_dir):
    fr_dir = "/mnt/data2/leechuck/flopoontology/analysis/applications-2026-12/round-h/intro/dl/seebens/"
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
    d = d[d.species.isin(J.index)].sort_values("yr").drop_duplicates(["species", "k"])
    for col in ("fti", "fti_ctrl", "fti_debias", "fti_src_bias", "Th"):
        d[col] = d.species.map(J[col])
    for col, nm_ in [("fti", "raw FTI"), ("fti_ctrl", "source-controlled FTI"), ("fti_debias", "FTI minus source-bias"), ("fti_src_bias", "PURE FLORA-SOURCE BIAS"), ("Th", "native Th")]:
        e = d[d.yr < 1900].groupby("k")[col].agg(["mean", "size"])
        l = d[d.yr >= 1950].groupby("k")[col].agg(["mean", "size"])
        m = e.join(l, lsuffix="e", rsuffix="l").dropna()
        m = m[(m.sizee >= 5) & (m.sizel >= 5)]
        x = u.reindex(m.index).values
        se = np.polyfit(x, m.meane.values, 1)[0]
        sl = np.polyfit(x, m.meanl.values, 1)[0]
        print(f"  {nm_:24s} (n_loc={len(m)}): <1900={se:+.4f}, >=1950={sl:+.4f}, diff={se-sl:+.4f}, ratio={se/sl if sl else np.nan:.2f}")
else:
    print("  FirstRecords dir not found")

print("\n=== D. FIG 4a-b (GARDEN SLOPES) WITH SOURCE-CONTROLLED FTI ===")
sys.path.insert(0, "/mnt/data1/leechuck/paper-j/garden")
import lib as glib
P_all = glib.pairs()
P_all = P_all[P_all["taxon"].isin(J.index)].copy()
for col in ("fti", "fti_ctrl", "fti_debias", "fti_src_bias"):
    P_all[col] = P_all["taxon"].map(J[col])
for col, nm_ in [("fti", "raw FTI"), ("fti_ctrl", "source-controlled FTI"), ("fti_debias", "FTI minus source-bias"), ("fti_src_bias", "PURE FLORA-SOURCE BIAS")]:
    g0 = P_all[P_all.est == 0].groupby("area").agg(m=(col, "mean"), n=(col, "count"), mat=("mat", "first"))
    g1 = P_all[P_all.est == 1].groupby("area").agg(m=(col, "mean"), n=(col, "count"), mat=("mat", "first"))
    m = g0.join(g1, lsuffix="_0", rsuffix="_1", how="inner")
    m = m[(m.n_0 >= 20) & (m.n_1 >= 20)]
    s0 = np.polyfit(m.mat_0, m.m_0, 1)[0]
    s1 = np.polyfit(m.mat_0, m.m_1, 1)[0]
    # native slope on same countries
    gn = nat_df.groupby("area")[col].mean().reindex(m.index)
    sn = np.polyfit(m.mat_0, gn.values, 1)[0]
    print(f"  {nm_:24s} (n={len(m)}): grown_only={s0:+.4f}, recorded={s1:+.4f}, native={sn:+.4f}, gap={s1-s0:+.4f}, ratio={s0/s1:.3f}")

print("\n=== E. FIG 4d (WITHIN-SPECIES) WITH SOURCE-CONTROLLED FTI + PLACEBO ===")
P = P_all.copy()
while True:
    a = P.groupby("taxon").est.transform("nunique") > 1
    b = P.groupby("area").est.transform("nunique") > 1
    if (a & b).all(): break
    P = P[a & b]

def demean2(M, g1, g2, it=60):
    M = np.array(M, float).reshape(len(g1), -1).copy()
    n1 = np.bincount(g1); n2 = np.bincount(g2)
    for _ in range(it):
        for j in range(M.shape[1]):
            M[:, j] -= (np.bincount(g1, M[:, j]) / n1)[g1]
            M[:, j] -= (np.bincount(g2, M[:, j]) / n2)[g2]
    return M

g1 = pd.factorize(P.taxon)[0]; g2 = pd.factorize(P.area)[0]
y_w = P.est.values.astype(float)
home_m = np.abs(P.Th.values - P.mat.values) / 5.0
rain_m = np.abs(P.Ph.values - P.logmap.values)
C_dem = demean2(np.column_stack([y_w, home_m, rain_m]), g1, g2)
yd = C_dem[:, 0]; Cd = C_dem[:, 1:]

for col, nm_ in [("fti", "raw FTI"), ("fti_ctrl", "source-controlled FTI"), ("fti_debias", "FTI minus source-bias"), ("T_src_only", "PURE FLORA-SOURCE T_hat")]:
    v = P["taxon"].map(J[col]).values
    xm = demean2(np.abs(v - P.mat.values) / 5.0, g1, g2)[:, 0]
    b = lstsq(np.column_stack([xm, Cd]), yd, rcond=None)[0]
    print(f"  {nm_:24s}: form={b[0]*100:+.2f} pts/5C, home={b[1]*100:+.2f} pts/5C")

# Joint raw FTI + T_src_only
xm_f = demean2(np.abs(P["fti"].values - P.mat.values) / 5.0, g1, g2)[:, 0]
xm_s = demean2(np.abs(P["taxon"].map(J["T_src_only"]).values - P.mat.values) / 5.0, g1, g2)[:, 0]
bj = lstsq(np.column_stack([xm_f, xm_s, Cd]), yd, rcond=None)[0]
print(f"  Joint (raw FTI + src T) : fti={bj[0]*100:+.2f}, src_T={bj[1]*100:+.2f}, home={bj[2]*100:+.2f} pts/5C")

# Permutation placebo for source-controlled FTI (50 draws)
sp_u = J.loc[P.taxon.unique()]
cls_p = sp_u.family.astype(str) + "|" + (np.floor(sp_u.Th / 2.5)).astype(str)
gi = cls_p.groupby(cls_p).indices
rng = np.random.default_rng(1)
pl_raw, pl_ctrl = [], []
for _ in range(50):
    v1 = sp_u["fti"].values.copy()
    v2 = sp_u["fti_ctrl"].values.copy()
    for _, idx_arr in gi.items():
        if len(idx_arr) > 1:
            perm = rng.permutation(idx_arr)
            v1[idx_arr] = v1[perm]
            v2[idx_arr] = v2[perm]
    f1 = pd.Series(v1, index=sp_u.index).reindex(P.taxon).values
    f2 = pd.Series(v2, index=sp_u.index).reindex(P.taxon).values
    x1 = demean2(np.abs(f1 - P.mat.values) / 5.0, g1, g2)[:, 0]
    x2 = demean2(np.abs(f2 - P.mat.values) / 5.0, g1, g2)[:, 0]
    pl_raw.append(lstsq(np.column_stack([x1, Cd]), yd, rcond=None)[0][0] * 100)
    pl_ctrl.append(lstsq(np.column_stack([x2, Cd]), yd, rcond=None)[0][0] * 100)
print(f"  Placebo (50 perms) raw FTI : mean={np.mean(pl_raw):+.2f} (range {np.min(pl_raw):+.2f} to {np.max(pl_raw):+.2f})")
print(f"  Placebo (50 perms) ctrl FTI: mean={np.mean(pl_ctrl):+.2f} (range {np.min(pl_ctrl):+.2f} to {np.max(pl_ctrl):+.2f})")
