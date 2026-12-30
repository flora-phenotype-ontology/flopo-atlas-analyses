"""Pair classes (congener / same family / other; shared flower visitors in GloBI) and slim tables for H2 (pairs whose mean medians are within 45 d)
and H3 (reference order from the other half of the years). Low memory: columns are read in passes."""
import numpy as np, pandas as pd, pyarrow.parquet as pq, sys; sys.path.insert(0, '/mnt/data1/leechuck/paper-f/community/scripts'); import clib
src = clib.ROOT + 'data/pairs.parquet'
A = pd.read_parquet(src, columns=['pid', 'dmd', 'don', 'don10', 'py']); mdmd = A.groupby('pid').dmd.mean().astype('float32')
half = (A.py % 2).astype('int8'); ref = A.groupby([A.pid, half]).agg(refd=('don', 'mean'), cnt=('don', 'size'), refd10=('don10', 'mean')); del A
pp = pd.read_parquet(src, columns=['pid', 'spa', 'spb', 'reg', 'cell', 'cont']).drop_duplicates('pid')
tx = pd.read_csv('/home/leechuck/tmp/paper-d/flowering/data/obs-taxa.tsv', sep='\t').drop_duplicates('species_taxon_id').set_index('species_taxon_id').taxon
w = pd.read_csv('/mnt/data2/leechuck/flopoontology/local-corpora/wcvp/raw/wcvp_names.csv', sep='|', usecols=['family', 'genus', 'taxon_status'], dtype=str); w = w[w.taxon_status == 'Accepted']; gf = w.groupby('genus').family.agg(lambda v: v.mode().iat[0]); del w
E = pd.read_csv('/mnt/data1/leechuck/paper-e/insects/flower_edges.tsv', sep='\t'); vis = E.groupby('plant').species.apply(set); vis = vis[vis.map(len) >= 5]
sps = pd.unique(np.concatenate([pp.spa.unique(), pp.spb.unique()])); nm = tx.reindex(sps); gen = nm.str.split().str[0]; fam = gen.map(gf); info = pd.DataFrame(dict(name=nm, genus=gen, family=fam), index=sps)
print('species', len(info), 'with family', info.family.notna().sum(), 'with >= 5 visitor species (bees, hoverflies)', info.name.isin(vis.index).sum())
ga = info.genus.reindex(pp.spa).values; gb = info.genus.reindex(pp.spb).values; fa = info.family.reindex(pp.spa).values; fb = info.family.reindex(pp.spb).values
pp['rel'] = np.where(ga == gb, 'congener', np.where(pd.isna(fa) | pd.isna(fb), 'unknown', np.where(fa == fb, 'family', 'other')))
na = info.name.reindex(pp.spa).values; nb = info.name.reindex(pp.spb).values; jac = np.full(len(pp), np.nan); memo = {}; vd = vis.to_dict()
for k, (a, b) in enumerate(zip(na, nb)):
    if a in vd and b in vd:
        key = (a, b)
        if key not in memo: memo[key] = len(vd[a] & vd[b]) / len(vd[a] | vd[b])
        jac[k] = memo[key]
pp['jac'] = jac; pp['share'] = np.where(np.isnan(jac), 'no data', np.where(jac == 0, 'none', np.where(jac >= 0.1, 'high', 'low'))); pp['mdmd'] = mdmd.reindex(pp.pid).values
print(pp.groupby(['reg', 'rel']).size().unstack(), pp.groupby(['reg', 'share']).size().unstack(), sep='\n'); pp.to_parquet(clib.ROOT + 'data/pair_classes.parquet', index=False)
# H2 table
cols = ['pid', 'py', 'cell', 'cyid', 'by', 'Tc', 'Tcal', 'effw', 'eff_q10', 'eff_q90', 'ov', 'ov10', 'ovs', 'dmd', 'dmd10', 'lna', 'lnb', 'dura', 'durb', 'dur10a', 'dur10b']
keep = set(pp.pid[pp.mdmd.abs() <= 45]); pf = pq.ParquetFile(src); out = []
for k in range(pf.metadata.num_row_groups):
    d = pf.read_row_group(k, columns=cols).to_pandas(); out.append(d[d.pid.isin(keep)])
C = pd.concat(out, ignore_index=True); del out; q = pp.set_index('pid')
sg = np.sign(q.mdmd.reindex(C.pid).values); sg[sg == 0] = 1; C['sep'] = (C.dmd * sg).astype('float32'); C['sep10'] = (C.dmd10 * sg).astype('float32'); C['sumdur'] = C.dura + C.durb; C['sumdur10'] = C.dur10a + C.dur10b
C = C.drop(columns=['dmd', 'dmd10', 'dura', 'durb', 'dur10a', 'dur10b']); C['yr'] = (C.py - 2020).astype('float32')
for c in ['py']: C[c] = C[c].astype('int16')
for c in ['cyid', 'by', 'cell', 'pid']: C[c] = C[c].astype('int32')
C.to_parquet(clib.ROOT + 'data/h2.parquet', index=False); print('H2 rows', len(C), 'pairs', C.pid.nunique()); del C
# H3 table
ref = ref.reset_index().rename(columns={'py': 'half'}); ref['half'] = 1 - ref.half; ref = ref[ref.cnt >= 2]; ref = ref[(ref.refd.abs() >= 5) & (ref.refd.abs() < 60)]
out = []
for k in range(pf.metadata.num_row_groups):
    d = pf.read_row_group(k, columns=['pid', 'py', 'cell', 'cyid', 'by', 'Tc', 'Tcal', 'don', 'don10', 'lna', 'lnb', 'effw']).to_pandas(); d['half'] = (d.py % 2).astype('int8'); d = d.merge(ref[['pid', 'half', 'refd', 'refd10']], on=['pid', 'half']); out.append(d)
H = pd.concat(out, ignore_index=True); H['ph'] = (H.pid.astype('int64') * 2 + H.half); H = H[H.groupby('ph').py.transform('count') >= 2].copy(); H['ph'] = pd.factorize(H.ph)[0].astype('int32')
H['rev'] = (((np.sign(H.don) != np.sign(H.refd)) & (H.don != 0)) * 100.0).astype('float32'); H['rev10'] = np.where(H.don10.notna() & H.refd10.notna(), (np.sign(H.don10) != np.sign(H.refd10)) * 100.0, np.nan).astype('float32')
H['gapo'] = (H.don * np.sign(H.refd)).astype('float32'); H['yr'] = (H.py - 2020).astype('float32'); H.to_parquet(clib.ROOT + 'data/h3.parquet', index=False); print('H3 rows', len(H), 'pair-halves', H.ph.nunique())
