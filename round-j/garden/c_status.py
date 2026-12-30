"""H1c: status from GloNAF 2.02 (naturalised or invasive) against WCVP 'introduced'. Table out/h1c_glonaf.tsv.
H1b(iv): point lists with the temperature at the list's own coordinates (CRU TS 4.10, 1961-1990). Table out/h1b_points.tsv."""
from lib import *
import sys
idx='fri' if 'rain' in sys.argv else 'fti'; x='mat' if idx=='fti' else 'logmap'; suf='' if idx=='fti' else '_rain'
gn=pd.read_parquet(G+'data/glonaf.parquet'); ga=set(open(G+'data/glonaf_areas.txt').read().split()); gs=gn.set_index(['taxon','area']).status
rows=[]
for lab,lf in [('all lists of one botanical country',None),('botanic gardens removed',L[L.ref_type.isin(OUTDOOR)])]:
    P=pairs(lf); P=P[P.area.isin(ga)].copy(); P['gl']=gs.reindex(pd.MultiIndex.from_frame(P[['taxon','area']])).values; P['nat']=P.gl.notna()
    print(lab,'pairs',len(P)); print(pd.crosstab(P.est,P.nat,margins=True).to_string())
    for col in [idx,idx+'_gen']:
        sets={'neither source':region_means(P[(P.est==0)&~P.nat],col),'WCVP introduced, not in GloNAF':region_means(P[(P.est==1)&~P.nat],col),'GloNAF naturalised':region_means(P[P.nat],col),
              'GloNAF and WCVP':region_means(P[P.nat&(P.est==1)],col),'GloNAF invasive':region_means(P[P.gl=='Invasive'],col,10),'native':native_means(col)}
        for e in ['GloNAF naturalised','WCVP introduced, not in GloNAF','GloNAF and WCVP','GloNAF invasive']:
            s={k:sets[k] for k in ['neither source',e,'native']}; r=gap_row(f'{lab} | {col} | {e} against neither source',s,a='neither source',e=e,x=x)
            r={('slope established class' if k=='slope '+e else k):v for k,v in r.items()}; rows.append(r)
save(rows,f'h1c_glonaf{suf}.tsv')

# ---- point lists at their own coordinates. Unit: the list location; intervals from resampling botanical countries and level-2 blocks
xp='T_pt' if idx=='fti' else 'P_pt'; rows=[]
for lab,lf in [('all point lists',L[(L.n_area==1)&L.T_pt.notna()]),('point lists, botanic gardens removed',L[(L.n_area==1)&L.T_pt.notna()&L.ref_type.isin(OUTDOOR)]),('point lists, botanic gardens only',L[(L.n_area==1)&L.T_pt.notna()&(L.ref_type==1)])]:
    o=O.merge(lf[['list_id','area',xp,'region_id']],on='list_id'); o=o[o.taxon.isin(S.index)]; o['st']=ST.reindex(pd.MultiIndex.from_frame(o[['taxon','area']])).values; o=o[o.st!=0]; o['est']=(o.st==1).astype(int)
    for col in [idx,idx+'_gen']:
        o['v']=S[col].reindex(o.taxon).values
        m=o.groupby(['region_id','est']).v.agg(['mean','size']).unstack(); m=m[(m['size'][0]>=20)&(m['size'][1]>=20)]; r0=lf.drop_duplicates('region_id').set_index('region_id')
        d=pd.DataFrame({'a':m['mean'][0],'e':m['mean'][1],'x':r0[xp].reindex(m.index),'area':r0.area.reindex(m.index)}).dropna(); d['xa']=AM[x].reindex(d.area).values; d['l2']=AM.l2.reindex(d.area).values
        def fit(d,xc='x',fe=False):
            X=d[xc].values.astype(float); Y=d[['a','e']].values.astype(float)
            if fe:
                g=pd.factorize(d.area)[0]; n=np.bincount(g); X=X-(np.bincount(g,X)/n)[g]; Y=Y-np.column_stack([(np.bincount(g,Y[:,j])/n)[g] for j in (0,1)])
            else: X=X-X.mean(); Y=Y-Y.mean(0)
            return X@Y/(X@X)
        for spec,kw in [('own coordinates',dict()),('temperature of the botanical country, same locations',dict(xc='xa')),('own coordinates, within botanical country (country effects)',dict(fe=True))]:
            ob=fit(d,**kw); rng=np.random.default_rng(0); out={}
            for unit in ['area','l2']:
                u=d[unit].unique(); ix={k:np.where(d[unit].values==k)[0] for k in u}; B=np.array([fit(d.iloc[np.concatenate([ix[k] for k in rng.choice(u,len(u))])],**kw) for _ in range(1000)]); out[unit]=q(B[:,1]-B[:,0])
            rows.append(dict(test=f'{lab} | {col} | {spec}',locations=len(d),countries=d.area.nunique(),**{'slope grown only':ob[0],'slope grown and established':ob[1],'gap':ob[1]-ob[0],'gap lo (countries)':out['area'][0],'gap hi (countries)':out['area'][1],'gap lo (blocks)':out['l2'][0],'gap hi (blocks)':out['l2'][1],'planting share':ob[0]/ob[1]}))
    if lab=='all point lists': print('point temperature against country temperature: r',np.corrcoef(d.x,d.xa)[0,1].round(3),'sd of difference',(d.x-d.xa).std().round(2))
save(rows,f'h1b_points{suf}.tsv')
