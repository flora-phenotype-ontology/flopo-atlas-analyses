"""P1, P2: seasonal position and tracking as predictors of the gain in warm years. -> out/p_timing.tsv"""
import numpy as np, pandas as pd, os
rng = np.random.default_rng(99)
G = pd.read_parquet('data/spcellyear.parquet'); tx = pd.read_csv(os.path.expanduser('~/tmp/paper-d/flowering/data/obs-taxa.tsv'), sep='\t'); tx.columns = ['sp', 'taxon']
P = pd.read_parquet('/mnt/data2/leechuck/paper-g/f/climlink/data/pool.parquet').drop_duplicates('taxon').merge(tx, on='taxon').drop_duplicates('sp').set_index('sp'); G = G[P.family.reindex(G.sp).notna().values].reset_index(drop=True)
# season position from monthly counts of flowering photographs
C = pd.read_parquet('data/counts.parquet'); C = C[(C.nf > 0) & C.sp.isin(G.sp.unique())]; mcol = 'm' if 'm' in C else 'month'
Tm = np.load('/mnt/data2/leechuck/paper-g/e/sens/data/cru2_tmp.npy'); ct = np.nanmean(Tm[12:372].reshape(30, 12, 90, 180), 0); A = C.groupby(['sp', 'cy', 'cx', mcol]).nf.sum().reset_index()
m0 = A[mcol].values - (1 if A[mcol].max() == 12 else 0); wm = np.nanargmax(np.nan_to_num(ct[:, (A.cy.values + 45).clip(0, 89), (A.cx.values + 90).clip(0, 179)], nan=-99), 0); ang = 2 * np.pi * (m0 - wm) / 12
A['c'] = np.cos(ang) * A.nf; A['s'] = np.sin(ang) * A.nf; Q = A.groupby('sp').agg(c=('c', 'sum'), s=('s', 'sum'), nf=('nf', 'sum')); Q['pos'] = np.arctan2(Q.s, Q.c) * 12 / (2 * np.pi); Q['conc'] = np.hypot(Q.c, Q.s) / Q.nf; Q = Q[(Q.nf >= 50) & (Q.conc >= 0.3)]
print('species with season position', len(Q), Q.pos.describe().round(2).to_dict(), flush=True)
def demean(v, F, it=40):
    v = v.astype(float).copy()
    for _ in range(it):
        for f in F: n = f.max() + 1; v -= (np.bincount(f, v, n) / np.maximum(np.bincount(f, minlength=n), 1))[f]
    return v
def detr(d, v):
    g = pd.factorize(d.sc)[0]; n = g.max() + 1; c = np.bincount(g, minlength=n); t = d.year.values - (np.bincount(g, d.year.values, n) / c)[g]; v = v - (np.bincount(g, v, n) / c)[g]; return v - t * (np.bincount(g, t * v, n) / np.maximum(np.bincount(g, t * t, n), 1e-9))[g]
def slopes(d, y='yo', a='aT', trend=True):
    d = d.dropna(subset=[a]); F = [pd.factorize(d.sc)[0], pd.factorize(d.cyr)[0]]; yy = demean(d[y].values, F); da = demean(d.D.values * d[a].values, F); yy = yy - da * (da @ yy) / (da @ da)
    if trend: yy = detr(d, yy); ac = detr(d, d[a].values)
    else: ac = d[a].values - (np.bincount(F[0], d[a].values) / np.bincount(F[0]))[F[0]]
    s, si = np.unique(d.sp.values, return_inverse=True); w = np.bincount(si, ac * ac); return pd.DataFrame({'b': np.bincount(si, ac * yy) / np.maximum(w, 1e-9), 'w': w}, index=s)
rows = []
def test(check, name, S, x, nperm=2000):
    d = S.join(x.rename('x'), how='inner').join(P.family).dropna(subset=['x', 'b']); d = d[d.w > 0]; f = pd.factorize(d.family)[0]; nf = f.max() + 1; w = d.w.values; sw = np.bincount(f, w, nf)
    yc = d.b.values - (np.bincount(f, w * d.b.values, nf) / sw)[f]; xv = d.x.values; o = np.argsort(f, kind='stable'); xs = xv[o]; est = []
    for q in range(nperm + 1):
        xx = xv
        if q: xx = np.empty(len(xv)); xx[np.lexsort((rng.random(len(xv)), f))] = xs
        xm = np.bincount(f, w * xx, nf) / sw; est.append((w * xx * yc).sum() / ((w * xx * xx).sum() - (xm * xm * sw).sum()))
    est = np.array(est); r = dict(check=check, predictor=name, est=est[0], sd_null=est[1:].std(), z=est[0] / est[1:].std(), p=(1 + (np.abs(est[1:]) >= abs(est[0])).sum()) / (nperm + 1), species=len(d), families=int(nf)); rows.append(r)
    print({k: (round(float(v), 5) if isinstance(v, (float, np.floating)) else v) for k, v in r.items()}, flush=True)
tr = pd.read_csv(os.path.expanduser('~/tmp/paper-d/flowering/data/species_traits_slopes.tsv'), sep='\t').drop_duplicates('sp').set_index('sp'); tr = tr[tr.se < 3]
t3 = Q.pos.rank(pct=True); third = pd.Series(np.where(t3 < 1 / 3, 0.0, np.where(t3 > 2 / 3, 1.0, np.nan)), index=Q.index).dropna()
PRED = {'P1 season position (months after the warmest month)': Q.pos, 'P1 late third against early third': third, 'P2 tracking (days per C)': tr.slope, 'P2 control: mean onset day': tr.mean_onset}
VAR = [('primary: other photographs, trends removed', dict()), ('all photographs, trends removed', dict(y='y')), ('flowering photographs, trends removed', dict(y='yf')), ('other photographs, trends kept', dict(trend=False)), ('following year, other photographs', dict(a='aT1'))]
for lab, kw in VAR:
    S = slopes(G, **kw)
    for nm, x in PRED.items(): test(lab, nm, S, x)
for r in ('NAm', 'Eur', 'rest'):
    S = slopes(G[G.region == r])
    for nm, x in PRED.items():
        if nm.startswith('P1') or r == 'NAm': test('region ' + r + ', primary', nm, S, x)
pd.DataFrame(rows).to_csv('out/p_timing.tsv', sep='\t', index=False, float_format='%.5g')
