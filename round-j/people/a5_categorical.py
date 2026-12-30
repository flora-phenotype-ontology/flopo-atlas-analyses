"""A5: categorical flora traits against use, within genus, family-clustered errors, Benjamini-Hochberg over all tests. -> out/a5_categorical.tsv"""
import numpy as np, pandas as pd, lib
from lib import *
from scipy import stats
from multiprocessing import Pool
b=load(); C=controls(b); l2=lambda s:np.log2(s+1)
ATT=pd.DataFrame({'spec':l2(b.n_spec),'spec2':l2(b.n_spec)**2,'photo':l2(b.n_photo),'photo2':l2(b.n_photo)**2,'wiki':l2(b.n_wiki),'year':b.year0,'seq':b.seq}); CA=pd.concat([C,ATT],axis=1); CH=pd.concat([C,b[['height']]],axis=1)
lab=pd.read_parquet('/mnt/data2/leechuck/paper-g/f/morphospace/data/labels.parquet'); T={}
for t in sorted(lab.trait.unique()):
    a=lab[lab.trait==t].drop_duplicates('taxon').set_index('taxon').allowed.str.get_dummies('|').astype(float); a=a.div(a.sum(axis=1),axis=0)
    for s in a.columns:
        if a[s].sum()>=800: T[t+'='+s]=a[s].reindex(b.index)
def job(k):
    out=[]
    for o,col in [('any use','use'),('medicine','u_ME')]:
        for tag,c in [('base',C),('+ attention',CA),('+ height',CH)]:
            n,ng,be,se,z=one(b,b[col],T[k],c); out.append(dict(trait=k.split('=')[0],state=k.split('=')[1],outcome=o,model=tag,n=n,genera=ng,n_state=float(T[k].sum()),b=be,rel=be/lib.LAST_MEAN,z=z))
    return out
if __name__=='__main__':
    with Pool(6) as p: rows=[r for x in p.imap_unordered(job,list(T),chunksize=2) for r in x]
    r=pd.DataFrame(rows); r['p']=2*stats.norm.sf(r.z.abs())
    def bh(p):
        p=np.asarray(p); o=np.argsort(p); q=np.empty(len(p)); q[o]=np.minimum.accumulate((p[o]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]; return q
    r['q_bh']=np.nan
    for m_ in r.model.unique(): k=(r.model==m_)&r.p.notna(); r.loc[k,'q_bh']=bh(r.p[k])
    r=r.sort_values(['model','outcome','z']); r.to_csv(P+'out/a5_categorical.tsv',sep='\t',index=False,float_format='%.4g')
    sm=r.groupby(['model','outcome']).apply(lambda g:pd.Series(dict(tests=len(g),q05=int((g.q_bh<0.05).sum()),beyond3=int((g.z.abs()>=3).sum()),expected3=round(0.0027*len(g),2)))); sm.to_csv(P+'out/a5_summary.tsv',sep='\t'); print(sm)
    pd.set_option('display.width',220); pd.set_option('display.max_rows',400); x=r[(r.model=='base')&(r.outcome=='any use')]; w=r.pivot_table(index=['trait','state'],columns=['outcome','model'],values='z').round(1); w['q']=x.set_index(['trait','state']).q_bh.round(4); w['rel']=x.set_index(['trait','state']).rel.round(2)
    print(w[w.q<0.05].sort_values(('any use','base')).to_string())
