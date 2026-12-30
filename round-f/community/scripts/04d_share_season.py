"""POST HOC: is the larger gain of overlap among pairs that share flower visitors explained by their position in the season (late species lengthen
more) and season length? Cell-year effects; interaction of T with the class, with the pair's mean median day and with its mean overlap."""
import numpy as np, pandas as pd, sys; sys.path.insert(0, '/mnt/data1/leechuck/paper-f/community/scripts'); import clib
pp = pd.read_parquet(clib.ROOT + 'data/pair_classes.parquet').set_index('pid'); g = clib.load(); md = g.groupby('gid').md.mean(); du = (g.en - g.on).groupby(g.gid).mean()
ids = pd.read_parquet(clib.ROOT + 'data/pairs.parquet', columns=['pid', 'ga', 'gb']).drop_duplicates('pid').set_index('pid'); pp['pmd'] = (md.reindex(ids.ga.reindex(pp.index)).values + md.reindex(ids.gb.reindex(pp.index)).values) / 2; pp['pdu'] = (du.reindex(ids.ga.reindex(pp.index)).values + du.reindex(ids.gb.reindex(pp.index)).values) / 2
C = pd.read_parquet(clib.ROOT + 'data/h2.parquet', columns=['pid', 'py', 'cell', 'cyid', 'by', 'Tc', 'ov', 'ov10', 'sep', 'lna', 'lnb', 'yr']); C = C[pp.reg.reindex(C.pid).values == 'N'].copy(); R = []
for col, cls in [('share', ['none', 'low', 'high']), ('rel', ['other', 'family', 'congener'])]:
    k = pp[col].reindex(C.pid).values; z = C[np.isin(k, cls)].copy(); k = k[np.isin(k, cls)]; z['sp'] = 0
    z['pmd'] = ((pp.pmd.reindex(z.pid).values - 170) / 30).astype('float32'); z['pdu'] = ((pp.pdu.reindex(z.pid).values - 55) / 30).astype('float32'); print(col, pd.Series(k).groupby(k).size().to_dict(), 'mean median day by class', z.groupby(k).pmd.mean().mul(30).add(170).round(1).to_dict(), 'mean season length', z.groupby(k).pdu.mean().mul(30).add(55).round(1).to_dict())
    xs = ['lna', 'lnb']
    for c in cls[1:]: z['Tx' + c] = (z.Tc * (k == c)).astype('float32'); z['yx' + c] = (z.yr * (k == c)).astype('float32'); xs += ['Tx' + c, 'yx' + c]
    z['Txmd'] = z.Tc * z.pmd; z['Txdu'] = z.Tc * z.pdu; z['yxmd'] = z.yr * z.pmd; z['yxdu'] = z.yr * z.pdu
    for y in ['ov', 'ov10', 'sep']:
        for tag, add in [('cell-year effects', []), ('cell-year effects + T x season position and length', ['Txmd', 'Txdu', 'yxmd', 'yxdu'])]:
            r = clib.fe(z, y, xs + add, ['pid', 'cyid'])
            for c in cls[1:]: o = clib.row(f'N {col}: {c} minus {cls[0]}, {tag}', r, 'Tx' + c, outcome=y); R.append(o); print(o['test'], y, 'diff %.3f (%.3f, %.3f) n %d' % (o['est'], o['lo'], o['hi'], o['n']), flush=True)
            if add:
                for t in ['Txmd', 'Txdu']: o = clib.row(f'N {col} model, {tag}', r, t, outcome=y); R.append(o); print('   ', t, y, '%.3f (%.3f, %.3f)' % (o['est'], o['lo'], o['hi']), flush=True)
    del z
pd.DataFrame(R).to_csv(clib.ROOT + 'results/h2_share_season.tsv', sep='\t', index=False, float_format='%.4f')
