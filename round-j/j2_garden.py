"""J2 pilot: slope of the mean form temperature index of a region's species on the region's temperature, for
(a) native species, (b) species WCVP lists as introduced there, (c) alien species grown there (WorldCuP lists) that WCVP
does not list for the region at all (cultivated only), (d) alien species grown there that WCVP lists as introduced."""
import numpy as np, pandas as pd
W='dl/worldcup/TablesCSV/'
o=pd.read_csv(W+'occurrence.csv',usecols=['list_id','taxon_orig_id']); to=pd.read_csv(W+'taxon_orig.csv',low_memory=False); ta=pd.read_csv(W+'taxon_acc.csv',usecols=['taxon_acc_id','taxon_name_acc','infraspecific_rank','hybrid'])
li=pd.read_csv(W+'list.csv',usecols=['list_id','region_id','list_year']); rt=pd.read_csv(W+'region_tdwg.csv',dtype=str); rt=rt[rt.tdwg_code.str.match(r'^[A-Z]{3}(-[A-Z]{2})?$')]; rt['tdwg_code']=rt.tdwg_code.str[:3]; rt=rt.drop_duplicates(); rt['region_id']=rt.region_id.astype(int)
print([c for c in to.columns])
o=o.merge(to[['taxon_orig_id','taxon_acc_id']],on='taxon_orig_id').merge(ta,on='taxon_acc_id').merge(li,on='list_id').merge(rt,on='region_id')
o['taxon']=o.taxon_name_acc.str.split().str[:2].str.join(' '); o=o[o.hybrid==0]
cu=o[['taxon','tdwg_code','list_year']].rename(columns={'tdwg_code':'area'}).groupby(['taxon','area']).list_year.min().reset_index(); print('cultivated species x region',len(cu),cu.taxon.nunique(),cu.area.nunique())
D=pd.read_parquet('/mnt/data2/leechuck/paper-h/intro/data/dist.parquet'); I=pd.read_parquet('/mnt/data2/leechuck/paper-g/f/sort/data/index.parquet').drop_duplicates('taxon').set_index('taxon')
am=D.drop_duplicates('area').set_index('area')[['mat','logmap','continent']]
x=cu.merge(D[['taxon','area','introduced']],on=['taxon','area'],how='left'); x['cls']=np.where(x.introduced.isna(),'cultivated only',np.where(x.introduced==1,'cultivated and introduced','cultivated native'))
print(x.cls.value_counts().to_string())
nat=D[D.introduced==0].groupby('taxon').mat.mean().rename('Tnat')   # home temperature of each species
sets={'native (WCVP)':D[D.introduced==0][['taxon','area']],'introduced (WCVP)':D[D.introduced==1][['taxon','area']],
      'introduced (WCVP), not on a cultivation list there':D[D.introduced==1].merge(cu[['taxon','area']],on=['taxon','area'],how='left',indicator=True).query("_merge=='left_only'")[['taxon','area']],
      'cultivated only':x[x.cls=='cultivated only'][['taxon','area']],'cultivated and introduced':x[x.cls=='cultivated and introduced'][['taxon','area']]}
areas=set(cu.area); rows=[]; rng=np.random.default_rng(1)
def slope(S,col,minsp=20,only=None):
    S=S.join(I[['fti','family']],on='taxon').join(nat,on='taxon').dropna(subset=['fti','Tnat'])
    if only is not None: S=S[S.area.isin(only)]
    S['fam']=S.fti-S.family.map(I.groupby('family').fti.mean())
    g=S.groupby('area')[col].agg(['mean','size']); g=g[g['size']>=minsp].join(am).dropna()
    def b(d): return np.polyfit(d.mat,d['mean'],1)[0]
    bs=[b(g.sample(frac=1,replace=True,random_state=i)) for i in range(400)]
    return len(g),int(g['size'].median()),b(g),np.percentile(bs,2.5),np.percentile(bs,97.5)
for lab,S in sets.items():
    for col,cl in [('fti','form index'),('fam','form index within family'),('Tnat','home temperature')]:
        rows.append((lab,cl,'regions with a cultivation list')+slope(S,col,only=areas))
r=pd.DataFrame(rows,columns=['species set','outcome','regions used','regions','median species','slope per C','lo','hi']); r.to_csv('out/j2.tsv',sep='\t',index=False,float_format='%.4g'); pd.set_option('display.width',250); print(r.round(3).to_string())
