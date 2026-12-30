"""B0 follow-up (post hoc, after seeing that printed spans widen with range): which summary of the printed range carries the petal-range relation? -> out/b0_widening.tsv"""
import numpy as np, pandas as pd
from lib import *
b=load(); CB=controls(b).drop(columns=['a','a2']); Y=np.log2(b.nat); rows=[]
def row(tag,trait,y,x,ctrl,sub=None):
    n,ng,be,se,z=one(b,y,x,ctrl,sub); return dict(test=tag,trait=trait,n=n,genera=ng,b=be,se=se,z=z)
for v in ['petal_length','flower_diameter','seed_length','leaf_length','fruit_length','n_flowers']:
    lo,hi,mid=b[v+'_lo'],b[v+'_hi'],b[v]; print(v,'value equals mean of log low, high:',np.isclose(mid,(lo+hi)/2,atol=2e-3).mean().round(3),' equals log of arithmetic mid:',np.isclose(mid,np.log10((10**lo+10**hi)/2),atol=2e-3).mean().round(3),' span 0:',(lo==hi).mean().round(3))
    am=np.log10((10**lo+10**hi)/2); sp=(hi-lo)/L2
    rows.append(row('species value (as in the table)',v,Y,mid/L2,CB)); rows.append(row('geometric midpoint of printed range',v,Y,(lo+hi)/2/L2,CB)); rows.append(row('arithmetic midpoint of printed range',v,Y,am/L2,CB))
    rows.append(row('printed low',v,Y,lo/L2,CB)); rows.append(row('printed high',v,Y,hi/L2,CB))
    rows.append(row('species with a single printed value (no span)',v,Y,mid/L2,CB,lo==hi)); rows.append(row('species with a printed span',v,Y,mid/L2,CB,hi>lo))
    rows.append(row('geometric midpoint, span in model',v,Y,(lo+hi)/2/L2,pd.concat([CB,sp.rename('sp'),(sp**2).rename('sp2')],axis=1)))
    rows.append(row('printed high, span in model',v,Y,hi/L2,pd.concat([CB,sp.rename('sp'),(sp**2).rename('sp2')],axis=1)))
    for (t,n,ng,be,se,z) in fit(b,Y,pd.DataFrame({'low':lo/L2,'high':hi/L2}),CB): rows.append(dict(test='low and high jointly: '+t,trait=v,n=n,genera=ng,b=be,se=se,z=z))
    # widening at each end, per doubling of countries, at equal specimens? (x = log2 countries)
    rows.append(row('y = printed low (doublings); x = log2 countries',v,lo/L2,Y,CB)); rows.append(row('y = printed high (doublings); x = log2 countries',v,hi/L2,Y,CB))
    sub=b.annual>=0.5 if v=='petal_length' else None
    if sub is not None:
        rows.append(row('annuals (floras): printed high',v,Y,hi/L2,CB,sub)); rows.append(row('annuals (floras): arithmetic midpoint',v,Y,am/L2,CB,sub)); 
        wa=b.lifeform.fillna('').str.lower().str.contains('annual'); rows.append(row('WCVP annual: printed high',v,Y,hi/L2,CB,wa)); rows.append(row('WCVP annual: printed low',v,Y,lo/L2,CB,wa)); rows.append(row('WCVP annual: single printed value',v,Y,mid/L2,CB,wa&(lo==hi)))
        rows.append(row('WCVP not annual: printed high',v,Y,hi/L2,CB,~wa)); rows.append(row('WCVP not annual: species value',v,Y,mid/L2,CB,~wa))
r=pd.DataFrame(rows); r.to_csv(P+'out/b0_widening.tsv',sep='\t',index=False,float_format='%.4g'); pd.set_option('display.width',220); pd.set_option('display.max_rows',300); print(r.round(3).to_string())
