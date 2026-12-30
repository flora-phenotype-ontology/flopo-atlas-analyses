"""Species coverage and matched height tests. Input is round-e/macro's master.parquet."""
import sys
from pathlib import Path
import pandas as pd
import numpy as np

root = Path(sys.argv[1])
out = Path('results')
m = pd.read_parquet(root/'macro/data/master.parquet')
m['cur'] = m.cu_height
m['flora'] = m.fl_height
m['plus'] = m.cur.fillna(m.flora)
m['release'] = m.plus.fillna(m.pl_height)
m['bulk'] = m.release.fillna(m.ph_height)
layers = ['cur','flora','plus','release','bulk']
m[layers].count().rename('species').to_csv(out/'coverage.tsv',sep='\t')
d = m.dropna(subset=['abslat','region','mat']).copy()
d['lat']=d.abslat/10
print("species with climate", len(d)); assert m.index.is_unique
def save(name, rows):
    frame=pd.DataFrame(rows)
    frame.to_csv(out/(name+'.tsv'),sep='\t',index=False,float_format='%.7g')
    print(frame.round(4).to_string(index=False))
def slope(group, y):
    return np.polyfit(group.lat,group[y],1)[0]

def paired(group,ref,pred,tag):
    q=group.dropna(subset=[ref,pred,'genus'])
    x=q.lat
    y=q[ref]
    p=q[pred]
    cross=pd.DataFrame(dict(n=1,x=x,xx=x*x,y=y,p=p,xy=x*y,xp=x*p)).groupby(q.genus).sum().to_numpy()
    rng=np.random.default_rng(23)
    n,sx,sxx,sy,sp,sxy,sxp=np.vstack([cross[rng.integers(len(cross),size=len(cross))].sum(0) for _ in range(2000)]).T
    b=(sxy-sx*sy/n)/(sxx-sx**2/n)
    bp=(sxp-sx*sp/n)/(sxx-sx**2/n)
    stats=dict(sample=tag,ref=ref,model=pred,n=len(q),genera=len(cross),
               rho=y.corr(p,method='spearman'),factor=10**np.median(abs(y-p)),
               reference=slope(q,ref),estimate=slope(q,pred),delta=slope(q,pred)-slope(q,ref))
    for k,v in zip(['reference','estimate','delta'],[b,bp,bp-b]):
        stats[k+'_l'],stats[k+'_h']=np.quantile(v,[.025,.975])
    return stats

# All slope comparisons in the coverage series use the same inclusion criteria.
# For the principal matched gap analysis the three predictions share the same test species.
save('layers',[paired(d,k,k,k) for k in layers])
save('sources',[paired(d,r,'flora',r) for r in ['cur','cug_height','cua_height','cut_height']])
omissions=[]
for area in sorted(d.continent.dropna().unique()):
    sub=d[d.continent!=area]
    row={'omitted':area}
    for k in ['cur','flora']:
        q=sub.dropna(subset=[k])
        row[k]=slope(q,k)
        row[k+'_n']=len(q)
    omissions.append(row)
save('omissions',omissions)

def medians(train,test,by):
    groups=dict(iter(train.groupby(by)))
    lookup={}
    for key,q in test.groupby(by):
        if key not in groups: continue
        a=groups[key]
        for gen in q.genus.unique():
            eligible=a.flora[a.genus!=gen]
            if len(eligible)>=10: lookup[(*key,gen)]=eligible.median()
    return [lookup.get(k,np.nan) for k in test[by+['genus']].itertuples(index=False,name=None)]

# Coarse growth forms ordered as in the regional analysis.
def lifetype(s):
    terms=['annual','epiph','tree','liana|climb|scrambl','subshrub','shrub|bamboo','geophyte','perennial|biennial|helophyte|hydro']
    return np.select([s.fillna('').str.lower().str.contains(t) for t in terms],np.arange(len(terms)),default=-1)
m['life']=lifetype(m.lifeform_description)
d['life']=m.life
train=m.dropna(subset=['family','genus','flora'])
gap=d[d.flora.isna()].dropna(subset=['cur','family','genus']).copy()
gap['family_median']=medians(train,gap,['family'])
gap['form_median']=medians(train[train.life>=0],gap,['family','life'])
g=gap.dropna(subset=['ph_height','family_median'])
print("paired coverage", len(g),g.d3_height.count())
print("species with curated and photograph height, no flora height", len(g))
rows=[]
for name,q,ref,targets in [
    ('photo',g,'cur',['family_median','ph_height','d3_height']),
    ('growth form',g.dropna(subset=['form_median']),'cur',['family_median','form_median','ph_height']),
    ('tropics',g[g.tropshare==1],'cur',['family_median','ph_height']),
    ('TRY',g,'cut_height',['family_median','ph_height']),
    ('AusTraits',g,'cua_height',['family_median','ph_height']),
    ('released',gap,'cur',['pl_height']),
    ('matched release',g.dropna(subset=['pl_height']),'cur',['pl_height','ph_height']),
    *[(e,gap[gap.plev_height==e],'cur',['pl_height']) for e in ['photos','sheets','both']]]:
    for t in targets: rows.append(paired(q,ref,t,name))
save('gaps',rows)
w=g[g.groupby('genus').genus.transform('size')>=3]
v=w[['cur','ph_height']]-w.groupby('genus')[['cur','ph_height']].transform('mean')
save('within',[dict(species=len(w),genera=w.genus.nunique(),r=v.cur.corr(v.ph_height))])
# Whole-plant-only sensitivity, using exact accepted name matches and explicit height,
# with no stem records and no propagation of values from higher ranks.
a=pd.read_parquet(root/'atlas/slim/all.parquet',filters=[('quality_label','==','height'),('entity_label','==','whole plant'),('status','==','accepted')],columns=['taxon_name','source','low_m','high_m','negated','stage_label','bearer_state_label','scope_label','positioned_part_label','specimen_condition'])
mask=~a.negated
for k in ['stage_label','bearer_state_label','scope_label','positioned_part_label','specimen_condition']:
    mask &= a[k].fillna('').eq('')
a['h']=a.high_m.fillna(a.low_m)
a=a[mask & a.h.between(.0001,130) & a.taxon_name.isin(d.index)].copy()
a['logh']=np.log10(a.h)
rows=[]
for ex in ['none']+a.source.value_counts().index.tolist():
    med=a.loc[a.source!=ex].groupby('taxon_name').logh.median()
    q=d.join(med,how='inner')
    both=q.dropna(subset=['cur'])
    rows.append(dict(omit=ex,n=len(q),slope=slope(q,'logh'),overlap=len(both),curated=slope(both,'cur'),flora=slope(both,'logh')))
save('whole_plant',rows)
for name in ['patterns','pattern_diffs','composition_height','weight_sensitivity','weights']:
    r=pd.read_csv(root/f'macro/out/{name}.tsv',sep='\t')
    if 'trait' in r: r=r[r.trait=='height']
    if 'model' in r: r=r[r.model=='latitude']
    r.to_csv(out/f'{name}.tsv',sep='\t',index=False)
