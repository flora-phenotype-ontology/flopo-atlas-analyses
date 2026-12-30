"""L1-L3, V1-V8: leaf habit and the response to warm years. -> out/v_leaf.tsv"""
import numpy as np, pandas as pd, os
rng = np.random.default_rng(77)
G = pd.read_parquet('data/spcellyear.parquet'); D0 = '/mnt/data2/leechuck/paper-g/f/climlink/data/'; taxa = pd.read_parquet(D0 + 'taxa.parquet'); cls = pd.read_csv(D0 + 'classes.tsv', sep='\t'); tc = pd.read_parquet(D0 + 'tc.parquet')
tx = pd.read_csv(os.path.expanduser('~/tmp/paper-d/flowering/data/obs-taxa.tsv'), sep='\t'); tx.columns = ['sp', 'taxon']
P = pd.read_parquet(D0 + 'pool.parquet').drop_duplicates('taxon').merge(tx, on='taxon').drop_duplicates('sp').set_index('sp')
T = taxa[taxa.n_statements >= 10].merge(tx, on='taxon').drop_duplicates('sp').set_index('sp'); G = G[G.sp.isin(T.index) & P.family.reindex(G.sp).notna().values].reset_index(drop=True)
# seasonal anomalies
Tm = np.load('/mnt/data2/leechuck/paper-g/e/sens/data/cru2_tmp.npy'); ct = np.nanmean(Tm[12:372].reshape(30, 12, 90, 180), 0); i = (G.cy.values + 45).clip(0, 89); j = (G.cx.values + 90).clip(0, 179); north = G.cy.values >= 0
order = np.argsort(ct[:, i, j], axis=0)
def season(months):
    a = np.zeros(len(G)); ok = np.ones(len(G), bool)
    for q in range(3):
        k = months[q]; late = k >= 9; yr = G.year.values - np.where(late & (north == COLDN), 1, 0); t = (yr - 1990) * 12 + k; o = (t >= 0) & (t < Tm.shape[0]); ok &= o; t = t.clip(0, Tm.shape[0] - 1); a += Tm[t, i, j] - ct[k, i, j]
    a /= 3; a[~ok] = np.nan; return a
COLDN = True; G['aC'] = season(order[:3]); COLDN = False; G['aW'] = season(order[-3:])
print('rows', len(G), 'species', G.sp.nunique(), 'r cold-warm season anomaly', np.corrcoef(G.aC.fillna(0), G.aW.fillna(0))[0, 1].round(3), 'r year-cold', np.corrcoef(G.aT, G.aC.fillna(0))[0, 1].round(3), 'r year-warm', np.corrcoef(G.aT, G.aW.fillna(0))[0, 1].round(3), 'sd', G.aT.std().round(2), G.aC.std().round(2), G.aW.std().round(2), flush=True)
def demean(v, F, it=40):
    v = v.astype(float).copy()
    for _ in range(it):
        for f in F: n = f.max() + 1; v -= (np.bincount(f, v, n) / np.maximum(np.bincount(f, minlength=n), 1))[f]
    return v
def slopes(d, cols=('aT',), y='y', fes=('sc', 'cyr')):
    d = d.dropna(subset=list(cols)); F = [pd.factorize(d[f])[0] for f in fes]; yy = demean(d[y].values, F); da = demean(d.D.values * d[cols[0]].values, F); yy = yy - da * (da @ yy) / (da @ da)
    C = [pd.factorize(d[f])[0] for f in fes if f != 'cyr']; A = [demean(d[c].values, C) for c in cols]; s, si = np.unique(d.sp.values, return_inverse=True); n = len(s)
    if len(A) == 1:
        w = np.bincount(si, A[0] ** 2, n); return pd.DataFrame({'b': np.bincount(si, A[0] * yy, n) / np.maximum(w, 1e-9), 'w': w}, index=s)
    a, b = A; saa = np.bincount(si, a * a, n); sbb = np.bincount(si, b * b, n); sab = np.bincount(si, a * b, n); say = np.bincount(si, a * yy, n); sby = np.bincount(si, b * yy, n); det = saa * sbb - sab ** 2; ok = det > 1e-6 * np.maximum(saa * sbb, 1e-12)
    b1 = np.where(ok, (sbb * say - sab * sby) / np.where(ok, det, 1), np.nan); b2 = np.where(ok, (saa * sby - sab * say) / np.where(ok, det, 1), np.nan)
    return pd.DataFrame({'b': b1, 'w': np.where(ok, det / np.maximum(sbb, 1e-12), 0), 'b2': b2, 'w2': np.where(ok, det / np.maximum(saa, 1e-12), 0)}, index=s)
k_of = pd.Series(cls.k.values, index=cls.c.values); t_of = pd.Series(T.index.values, index=T.t.values); tcd = tc[tc.t.isin(t_of.index)]
def members(cs):
    ks = [int(k_of[c]) for c in cs]; ob = 0
    for k in ks: ob |= int(cls.obits.iloc[k])
    return set(t_of.reindex(tcd.t[tcd.k.isin(ks)].unique()).values), set(T.index[(T.obits.values.astype('int64') & ob) != 0])
ev, ev_ref = members(['FLOPO:0005767', 'FLOPO:0012404', 'FLOPO:0993428']); de, _ = members(['FLOPO:0989003', 'FLOPO:0989016']); co, co_ref = members(['FLOPO:0980848', 'FLOPO:0992702', 'FLOPO:0989004'])
def lab(pos, ref, drop=()): s = pd.Series(0.0, index=sorted((set(ref) | set(pos)) - set(drop))); s[s.index.isin(pos)] = 1.0; return s
LAB = {'L1 evergreen against deciduous': lab(ev - de, de - ev), 'L2 coriaceous lamina': lab(co, co_ref), 'L3 evergreen against other described species': lab(ev, ev_ref)}
print({k: (int(v.sum()), int((v == 0).sum())) for k, v in LAB.items()}, flush=True)
rows = []
def test(check, name, S, bcol='b', wcol='w', nperm=1000, keep=True):
    l = LAB[name]; d = S.join(l.rename('h'), how='inner').join(P.family); d = d[np.isfinite(d[bcol]) & (d[wcol] > 0)]; f = pd.factorize(d.family)[0]; nf = f.max() + 1; h = d.h.values; w = d[wcol].values; y = d[bcol].values
    sw = np.bincount(f, w, nf); yc = y - (np.bincount(f, w * y, nf) / sw)[f]; o = np.argsort(f, kind='stable'); hs = h[o]; est = []
    for q in range(nperm + 1):
        hh = h
        if q: hh = np.empty(len(h)); hh[np.lexsort((rng.random(len(h)), f))] = hs
        hm = np.bincount(f, w * hh, nf) / sw; est.append((w * hh * yc).sum() / ((w * hh * hh).sum() - (hm * hm * sw).sum()))
    est = np.array(est); mix = np.bincount(f, h, nf); cnt = np.bincount(f, minlength=nf); r = dict(check=check, contrast=name, est=est[0], sd_null=est[1:].std(), z=est[0] / est[1:].std(), p=(1 + (np.abs(est[1:]) >= abs(est[0])).sum()) / (nperm + 1), species_with=int(h.sum()), species_without=int((1 - h).sum()), families_mixed=int(((mix > 0) & (mix < cnt)).sum()))
    if keep: rows.append(r); print({k: (round(float(v), 4) if isinstance(v, (float, np.floating)) else v) for k, v in r.items()}, flush=True)
    return r
S0 = slopes(G); SV = {'V2 following year': slopes(G, ('aT1',)), 'V3 flowering photographs': slopes(G, y='yf'), 'V3 other photographs': slopes(G, y='yo'), 'V5 colder cells': slopes(G[G.Tcell < G.drop_duplicates('cell').Tcell.median()]), 'V5 warmer cells': slopes(G[G.Tcell >= G.drop_duplicates('cell').Tcell.median()]),
      'V7 within species and year': slopes(G, fes=('sc', 'cyr', 'sy'))}
for r in ('NAm', 'Eur', 'rest'): SV['region ' + r] = slopes(G[G.region == r])
SS = slopes(G, ('aC', 'aW')); woody = P.index[P.wc_woody == 1]
for nm in LAB:
    test('V1 main', nm, S0)
    for k, S in SV.items(): test(k, nm, S)
    test('V4 cold season (joint)', nm, SS); test('V4 warm season (joint)', nm, SS, 'b2', 'w2'); test('V4 cold season alone', nm, slopes(G, ('aC',))); test('V4 warm season alone', nm, slopes(G, ('aW',)))
    test('V6 woody species only', nm, S0[S0.index.isin(woody)])
    lo = [test('', nm, slopes(G[G.year != yr]), nperm=200, keep=False) for yr in sorted(G.year.unique())]; rows.append(dict(check='V8 one year left out: range of estimate, smallest |z|', contrast=nm, est=float(np.mean([x['est'] for x in lo])), sd_null=min(x['est'] for x in lo), z=min((x['z'] for x in lo), key=abs), p=max(x['est'] for x in lo))); print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv('out/v_leaf.tsv', sep='\t', index=False, float_format='%.5g')
