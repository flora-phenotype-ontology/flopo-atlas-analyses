"""D5-D7: joint model of size traits, per channel, continent and period"""
import numpy as np, pandas as pd, os, sys
import d1_attention as D
from d1_attention import m,A,C,dem
M=pd.read_parquet('/mnt/data2/leechuck/paper-g/e/macro/data/master.parquet'); M=M.set_index('taxon') if 'taxon' in M else M; M=M[~M.index.duplicated()]
cu=['cu_height','cu_leaf_length','cu_leaf_area','cu_seed_mass','cu_seed_length','cu_fruit_length']; print('curated columns',cu)
if cu: A['databases']=np.log2(M[cu].notna().sum(axis=1).reindex(m.index)+1)
lab=D.l; col=lab[lab.trait=='flower_colour'].drop_duplicates('taxon').set_index('taxon').allowed; bright=col.str.contains('red|orange|pink|purple|blue|yellow').astype(float); dull=(~col.str.contains('red|orange|pink|purple|blue|yellow|white')).astype(float)
fl=m.petal_length.combine_first(m.flower_diameter-np.log10(2)).rename('flower')   # petal length, else half the flower diameter
X=pd.concat([fl,m.height,m.leaf_length,m.seed_length],axis=1)/np.log10(2)
def fit(y,X,mask=None,ex=None,fam=False):
    d=pd.concat([y.rename('y'),X,C]+([ex] if ex is not None else []),axis=1,join='inner').dropna()
    if mask is not None: d=d[mask.reindex(d.index).fillna(False).values.astype(bool)]
    g=pd.factorize(m.genus.reindex(d.index))[0]; k=np.bincount(g)[g]>1; g=pd.factorize(g[k])[0]; Z=dem(d.values[k].astype(float),g); y_,Q=Z[:,0],Z[:,1:]; q=X.shape[1]; Q=Q[:,(Q.std(0)>1e-9)|(np.arange(Q.shape[1])<q)]; s=Q.std(0); Q=Q/s
    P=np.linalg.pinv(Q.T@Q,rcond=1e-10); b=P@(Q.T@y_); e=y_-Q@b; U=np.zeros((g.max()+1,Q.shape[1])); np.add.at(U,g,Q*e[:,None]); V=P@(U.T@U)@P; se=np.sqrt(np.diag(V)); return len(y_),(b/s)[:q],(b/se)[:q]
def show(t,r): print(f'{t:44s} n={r[0]:6d} '+'  '.join(f'{b:+.3f} ({z:+.1f})' for b,z in zip(r[1],r[2])),flush=True)
if __name__=='__main__':
    ch=[c for c in A.columns]
    print('\nJOINT flower, height, leaf length, seed length (per doubling)'); [show(c,fit(A[c],X)) for c in ch]
    X3=X[['flower','height','leaf_length']]; print('\nJOINT flower, height, leaf length'); [show(c,fit(A[c],X3)) for c in ch]
    if 'specimens' in A: show('photographs at equal specimens',fit(A.photographs,X3,ex=pd.concat([A.specimens.rename('e'),(A.specimens**2).rename('e2')],axis=1)))
    if 'databases' in A: show('databases at equal photographs',fit(A.databases,X3,ex=pd.concat([A.photographs.rename('e')],axis=1)))
    X4=pd.concat([fl/np.log10(2),m.height/np.log10(2),bright.rename('bright'),dull.rename('dull')],axis=1); print('\nflower, height, bright colour, dull (green or brown) against white'); [show(c,fit(A[c],X4)) for c in ch]
    print('\nBY CONTINENT photographs: flower, height, leaf'); one=m.continents
    for c in sorted(set(one.str.split('|').explode())): 
        try: show(c,fit(A.photographs,X3,one==c)); show('   discovery',fit(A.discovery,X3,one==c))
        except Exception as e: print(c,e)
    print('\nBY PERIOD OF DESCRIPTION photographs')
    for a,b in [(1753,1850),(1850,1900),(1900,1950),(1950,2026)]: show(f'{a}-{b}',fit(A.photographs,X3,m.year0.between(a,b-1)))
    print('\nBY RANGE photographs'); [show(f'{a}-{b} countries',fit(A.photographs,X3,m.n_areas.between(a,b))) for a,b in [(1,1),(2,4),(5,400)]]
    print('\nLARGE FAMILIES photographs'); 
    for f in m.family.value_counts().index[:22]:
        try: show(f,fit(A.photographs,X3,m.family==f))
        except Exception as e: print(f,e)
