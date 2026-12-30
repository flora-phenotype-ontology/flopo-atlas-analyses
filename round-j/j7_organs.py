"""J7 pilot: for each trait state, how much of the variation among species lies between families, between genera within
families, and within genera; and how much climate (range temperature, rain) explains within genera. Compared by organ.
Noise ceiling: 'reliability' of the trait (agreement between floras), as stored with the labels."""
import numpy as np, pandas as pd
l=pd.read_parquet('/mnt/data2/leechuck/paper-g/f/morphospace/data/labels.parquet'); m=pd.read_parquet('/mnt/data2/leechuck/paper-g/f/morphospace/data/meta.parquet').drop_duplicates('taxon').set_index('taxon')
print(l.head(3).to_string()); print(l.groupby('trait').reliability.agg(['mean','min','max']).round(2).to_string())
ORG={'leaf':'leaf','flower':'flower','corolla':'flower','inflorescence':'flower','fruit':'fruit','habit':'plant','life':'plant','posture':'plant','branching':'plant','stem':'stem','spines':'plant','substrate':'plant'}
rows=[]
for t,lt in l.groupby('trait'):
    lt=lt.drop_duplicates('taxon').set_index('taxon'); a=lt.allowed.str.get_dummies('|').astype(float); a=a.div(a.sum(axis=1),axis=0)
    fam,gen=lt.family,lt.genus; rel=lt.reliability.mean()
    for s in a.columns:
        y=a[s]; p=y.mean()
        if p<0.03 or p>0.97 or y.sum()<300: continue
        T=((y-p)**2).sum(); yf=y.groupby(fam).transform('mean'); yg=y.groupby(gen).transform('mean')
        bf=((yf-p)**2).sum()/T; bg=((yg-yf)**2).sum()/T; wg=((y-yg)**2).sum()/T
        # null expectation of between-group share from group counts alone
        n=len(y); ef=(fam.nunique()-1)/(n-1); eg=(gen.nunique()-fam.nunique())/(n-1)
        d=pd.concat([y.rename('y'),m.mat,m.logmap],axis=1,join='inner').dropna(); g=gen.reindex(d.index); k=g.map(g.value_counts())>2; d=d[k]; X=d.values-d.groupby(g[k].values).transform('mean').values
        r2=np.nan
        if len(X)>500 and X[:,0].var()>0:
            b=np.linalg.lstsq(X[:,1:],X[:,0],rcond=None)[0]; r2=1-((X[:,0]-X[:,1:]@b)**2).sum()/(X[:,0]**2).sum()
        rows.append(dict(trait=t,state=s,organ=ORG.get(t.split('_')[0],'?'),n=n,freq=p,family=bf-ef,genus=bg-eg,lineage=bf+bg-ef-eg,within=wg,climate_within_genus=r2,reliability=rel))
r=pd.DataFrame(rows); r['lineage_rel']=r.lineage/r.reliability; r.to_csv('out/j7.tsv',sep='\t',index=False,float_format='%.4g')
w=lambda d:pd.Series({'states':len(d),'family':d.family.mean(),'genus':d.genus.mean(),'lineage':d.lineage.mean(),'lineage/reliability':d.lineage_rel.mean(),'climate within genus':d.climate_within_genus.mean(),'reliability':d.reliability.mean()})
pd.set_option('display.width',220)
print(r.groupby('organ').apply(w).round(3).to_string()); print(r.groupby('trait').apply(w).sort_values('lineage').round(3).to_string())
