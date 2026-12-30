"""J2 checks: paired difference of slopes over the same regions; form beyond home temperature; by list period; outdoor proxy (species grown in 5+ regions dropped / kept)."""
import numpy as np, pandas as pd, runpy
g=runpy.run_path('j2_garden.py'); x,I,nat,am,D,cu=g['x'],g['I'],g['nat'],g['am'],g['D'],g['cu']
b=np.polyfit(*(lambda d:(d.Tnat,d.fti))(I[['fti']].join(nat).dropna()),1); print('form on home temperature among species',b.round(3))
x=x.join(I[['fti','family']],on='taxon').join(nat,on='taxon').dropna(subset=['fti','Tnat']); x['res']=x.fti-(b[0]*x.Tnat+b[1]); x['fam']=x.fti-x.family.map(I.groupby('family').fti.mean())
N=D[D.introduced==0][['taxon','area']].join(I[['fti','family']],on='taxon').join(nat,on='taxon').dropna(); N['res']=N.fti-(b[0]*N.Tnat+b[1]); N['fam']=N.fti-N.family.map(I.groupby('family').fti.mean())
def means(S,col): 
    q=S.groupby('area')[col].agg(['mean','size']); return q[q['size']>=20]['mean']
def cmp(col,A,B,lab):
    d=pd.concat([means(A,col).rename('a'),means(B,col).rename('b'),means(N,col).rename('n')],axis=1).join(am).dropna()
    f=lambda d:[np.polyfit(d.mat,d[c],1)[0] for c in 'abn']; s=f(d); bs=np.array([f(d.sample(frac=1,replace=True,random_state=i)) for i in range(500)])
    pr=lambda v:'%.3f (%.3f to %.3f)'%(np.median(v) if 0 else v.mean(),*np.percentile(v,[2.5,97.5]))
    print(f"{lab:55s} {col:4s} regions {len(d):3d} | cultivated only {s[0]:.3f} | cultivated+introduced {s[1]:.3f} | native {s[2]:.3f} | difference {pr(bs[:,1]-bs[:,0])} | shares of native {s[0]/s[2]:.2f}, {s[1]/s[2]:.2f}")
co,ci=x[x.cls=='cultivated only'],x[x.cls=='cultivated and introduced']
for col in ['fti','fam','res','Tnat']: cmp(col,co,ci,'all lists')
k=x.taxon.map(x.groupby('taxon').area.nunique())
cmp('fti',co[k<5],ci[k<5],'species grown in fewer than 5 regions'); cmp('fti',co[k>=5],ci[k>=5],'species grown in 5+ regions')
cmp('fti',co[co.list_year<1950],ci[ci.list_year<1950],'first listed before 1950'); cmp('fti',co[co.list_year>=1990],ci[ci.list_year>=1990],'first listed 1990 or later')
w=x.taxon.map(I.wc_woody); cmp('fti',co[w==1],ci[w==1],'woody'); cmp('fti',co[w==0],ci[w==0],'not woody')
