"""Shared code of the garden analysis."""
import numpy as np, pandas as pd
G='/mnt/data1/leechuck/paper-j/garden/'
D=pd.read_parquet('/mnt/data2/leechuck/paper-h/intro/data/dist.parquet')
S=pd.read_parquet(G+'data/sp.parquet'); L=pd.read_parquet(G+'data/lists.parquet'); O=pd.read_parquet(G+'data/occ.parquet')
AM=D.drop_duplicates('area').set_index('area')[['mat','logmap','continent','abslat']]
_w=pd.read_csv('/mnt/data2/leechuck/flopoontology/local-corpora/wcvp/raw/wcvp_distribution.csv',sep='|',usecols=['region_code_l2','area_code_l3','region']).dropna().drop_duplicates('area_code_l3')
AM['l2']=_w.assign(a=_w.area_code_l3.str.upper()).set_index('a').region_code_l2.reindex(AM.index).astype('Int64').astype(str)
ST=D.set_index(['taxon','area']).introduced   # WCVP status: 0 native, 1 introduced
OUTDOOR=[2,3,4,5,6,7]   # reference types other than botanic garden or arboretum
S['fti_fam']=S.fti-S.groupby('family').fti.transform('mean'); S['fti_gen']=S.fti-S.groupby('genus').fti.transform('mean')
S['fri_fam']=S.fri-S.groupby('family').fri.transform('mean'); S['fri_gen']=S.fri-S.groupby('genus').fri.transform('mean')
_b=np.polyfit(S.Th,S.fti,1); S['fti_res']=S.fti-np.polyval(_b,S.Th)   # form beyond home temperature
# continents on which a species is native (for 'other continents only')
NATC=D[D.introduced==0].groupby('taxon').continent.agg(frozenset)

def pairs(lists=None,single=True):
    """species x botanical country pairs from the chosen lists; alien pairs only (native by WCVP dropped).
    single: only lists linked to exactly one botanical country."""
    l=L if lists is None else lists
    if single: l=l[l.n_area==1]
    o=O.merge(l[['list_id','area','list_year','source_id','ref_type']],on='list_id'); o['nb']=(o.ref_type!=1).astype(int)
    p=o.groupby(['taxon','area']).agg(n_lists=('list_id','nunique'),n_src=('source_id','nunique'),y0=('list_year','min'),y1=('list_year','max'),nb=('nb','max')).reset_index()
    p['st']=ST.reindex(pd.MultiIndex.from_frame(p[['taxon','area']])).values
    p=p[p.st!=0].copy(); p['bg_only']=p.nb==0; p['est']=(p.st==1).astype(int); p=p[p.taxon.isin(S.index)&p.area.isin(AM.index)]
    return p.join(S,on='taxon').join(AM,on='area')

def region_means(p,col,minsp=20):
    g=p.groupby('area')[col].agg(['mean','size']); return g[g['size']>=minsp]['mean']

def native_means(col,minsp=20):
    n=D[D.introduced==0][['taxon','area']]; n=n[n.taxon.isin(S.index)]; n=n.assign(v=S[col].reindex(n.taxon).values); return region_means(n,'v',minsp)

def slopes(sets,x='mat',nboot=1000,seed=0,weights=None):
    """sets: dict name -> Series (regional mean, index area). Same regions for all sets.
    Returns table of slopes with intervals from resampling regions and from resampling WCVP level-2 blocks, and the frame."""
    d=pd.concat({k:v for k,v in sets.items()},axis=1).join(AM).dropna(subset=list(sets)+[x]); ks=list(sets); X=d[x].values; Y=d[ks].values
    def b(i):
        xx=X[i]-X[i].mean(); return (xx@(Y[i]-Y[i].mean(0)))/(xx@xx)
    obs=b(np.arange(len(d))); rng=np.random.default_rng(seed); n=len(d)
    B=np.array([b(rng.integers(0,n,n)) for _ in range(nboot)])
    blk=d.l2.values; ub=np.unique(blk); idx={u:np.where(blk==u)[0] for u in ub}
    BB=np.array([b(np.concatenate([idx[u] for u in rng.choice(ub,len(ub))])) for _ in range(nboot)])
    return d,ks,obs,B,BB

def q(v): return np.percentile(v,[2.5,97.5])
def gap_row(label,sets,a='grown only',e='grown and established',x='mat',**kw):
    """one row: slopes of all sets, gap e-a, planting share a/e, with region and block intervals"""
    d,ks,obs,B,BB=slopes(sets,x=x,**kw); i,j=ks.index(a),ks.index(e); r=dict(test=label,regions=len(d),blocks=d.l2.nunique())
    for k,o in zip(ks,obs): r['slope '+k]=o
    r['gap']=obs[j]-obs[i]; r['gap lo']=q(B[:,j]-B[:,i])[0]; r['gap hi']=q(B[:,j]-B[:,i])[1]; r['gap lo (blocks)']=q(BB[:,j]-BB[:,i])[0]; r['gap hi (blocks)']=q(BB[:,j]-BB[:,i])[1]
    sh=B[:,i]/B[:,j]; shb=BB[:,i]/BB[:,j]; r['planting share']=obs[i]/obs[j]; r['share lo']=q(sh)[0]; r['share hi']=q(sh)[1]; r['share lo (blocks)']=q(shb)[0]; r['share hi (blocks)']=q(shb)[1]
    return r
def std_sets(p,col='fti',minsp=20,native=True):
    s={'grown only':region_means(p[p.est==0],col,minsp),'grown and established':region_means(p[p.est==1],col,minsp),'all grown':region_means(p,col,minsp)}
    if native: s['native']=native_means(col,minsp)
    return s
def save(rows,name):
    r=pd.DataFrame(rows); r.to_csv(G+'out/'+name,sep='\t',index=False,float_format='%.4g'); pd.set_option('display.width',300,'display.max_columns',40,'display.max_colwidth',60); print(r.round(3).to_string()); return r
