"""Score the two media on identical cases. Single reference classes are immutable.
For multiple references report membership and probability mass, invariant to order."""
import sys
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.sparse import csr_matrix

root=Path(sys.argv[1])
tv=Path(sys.argv[2])
out=Path('results')
mods=['photo','sheet','d3']
cols=['taxon','trait','ref','set']+[m+'_'+s for m in mods for s in ['top','pref']]
c=pd.read_parquet(root/'vision/data/cat.parquet',columns=cols)
sp=pd.read_parquet(root/'vision/data/species.parquet',columns=['taxon','family','genus'])
c=c.dropna(subset=['photo_top','sheet_top','d3_top']).merge(sp,on='taxon',how='left',validate='many_to_one')
c['genus']=c.genus.fillna(c.taxon.str.split().str[0])
# A species divides one vote among all its possible states. Exclude the focal genus.
labels=pd.read_csv(tv/'labels-v6.tsv',sep='\t',quoting=3)
labels=labels[~labels.trait.str.startswith('absent_')].copy()
labels['state']=labels.allowed.str.split('|')
labels['votes']=1/labels.state.str.len()
ex=labels.explode('state')
ex['state']=ex.state.str.lower().str.strip().str.replace(r'[\s-]+','_',regex=True)
gf=['trait','family']
key=gf+['genus']
family=ex.groupby(gf+['state']).votes.sum().rename('f').reset_index()
genus=ex.groupby(key+['state']).votes.sum().rename('g').reset_index()
b=c[key].drop_duplicates().dropna().merge(family,on=gf).merge(genus,on=key+['state'],how='left')
b['other']=b.f-b.g.fillna(0)
b=b[b.groupby(key).other.transform('sum')>=3-1e-8]
b=b.sort_values(['other','state'],ascending=[False,True]).drop_duplicates(key)
c=c.merge(b[key+['state']],on=key,how='left',validate='many_to_one')
print('cases',len(c),'family available',c.state.notna().sum())
rng=np.random.default_rng(20261224)
def evaluate(d,models,label,trait='all'):
    # equal weights for states within a trait, then for traits
    keys=['trait','ref']
    ix=pd.MultiIndex.from_frame(d[keys])
    ic,cl=pd.factorize(ix)
    t,traits=pd.factorize(cl.get_level_values(0))
    nt=np.bincount(t)
    ig,gs=pd.factorize(d.genus)
    hits=np.array([d[k].eq(d.ref).to_numpy(dtype=float) for k in models])
    scores=np.array([np.bincount(ic,h)/np.bincount(ic) for h in hits])
    avg=np.array([np.bincount(t,s)/nt for s in scores])
    sel=nt>=2
    res=dict(panel=label,trait=trait,n=len(d),species=d.taxon.nunique(),genera=len(gs),traits=sel.sum(),states=nt[sel].sum())
    for k,v in zip(models,avg): res[k]=np.mean(v[sel])
    if trait!='all':
        assert len(traits)==1 and all(sel)
        # Paired genus resampling, all observed classes required.
        counts=csr_matrix((np.ones(len(d)),(ig,ic)),shape=(len(gs),len(cl))).toarray()
        diff=csr_matrix((hits[0]-hits[-1],(ig,ic)),shape=counts.shape).toarray()
        draws=[]
        for _ in range(10):
            w=rng.multinomial(len(gs),np.full(len(gs),1/len(gs)),100)
            den=w@counts
            ok=den.min(axis=1)>0
            draws.extend(((w[ok]@diff)/den[ok]).mean(1))
        res['draws']=len(draws)
        res['gain']=res['photo_top']-res['state']
        res['lo'],res['hi']=np.quantile(draws,[.025,.975])
    return res

rows=[]; multi=[]; detail=[]
for panel,d in c.groupby('set'):
    single=~d.ref.str.contains(';')
    one=d[single]
    rows.append(evaluate(one,[m+'_top' for m in mods],panel))
    fam=one.dropna(subset=['state'])
    if panel=='flora':
        for tr,q in fam.groupby('trait'):
            detail.append(evaluate(q,[m+'_top' for m in mods]+['state'],panel,tr))
        rows.append(evaluate(fam,[m+'_top' for m in mods]+['state'],'family subset'))
    q=d[~single]
    if len(q):
        val=dict(panel=panel,n=len(q))
        for m in mods:
            val[m+'_hit']=np.mean([a in b.split(';') for a,b in zip(q[m+'_top'],q.ref)])
            val[m+'_mass']=q[m+'_pref'].mean()
            assert 0<=val[m+'_mass']<=1.0001
        multi.append(val)
for name,r in [('single',rows),('multiple',multi),('family',detail)]:
    df=pd.DataFrame(r).rename(columns={'state':'family',**{m+'_top':m for m in mods}})
    print(df.round(4).to_string(index=False))
    df.to_csv(out/f'{name}.tsv',sep='\t',index=False,float_format='%.7g')
for name in ['pair-test','predicted-layer-calibration','size-slopes']:
    x=pd.read_csv(root/f'vision/results/{name}.tsv',sep='\t')
    x.to_csv(out/f'{name}.tsv',sep='\t',index=False)
