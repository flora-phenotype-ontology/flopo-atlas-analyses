"""Plain sizes for A: share of species with a recorded use by fifth of size within the genus (genera with >= 5 species with the trait). -> out/a8_fifths.tsv"""
import numpy as np, pandas as pd
from lib import *
b=load(); rows=[]
for v in ['height','fruit_length','petal_length','flower_diameter','leaf_length']:
    for lab,sub in [('all species',b.nat>0),('species of 1-3 countries',b.nat<=3)]:
        d=b[b[v].notna()&sub].copy(); d['k']=d.groupby('genus')[v].transform('size'); d=d[d.k>=5]; d['fifth']=np.ceil(d.groupby('genus')[v].rank(pct=True)*5).clip(1,5).astype(int)
        t=d.groupby('fifth').agg(species=('use','size'),share_used=('use','mean'),share_medicine=('u_ME','mean'),share_food=('u_HF','mean'),share_materials=('u_MA','mean'),share_ornamental_env=('u_EU','mean'),share_food2026=('food26','mean'),share_duke=('duke','mean'),median_countries=('nat','median'),median_specimens=('n_spec','median'),share_photographed=('n_photo',lambda s:(s>0).mean()),median_size=(v,lambda s:10**s.median())).reset_index()
        t.insert(0,'set',lab); t.insert(0,'trait',v); rows.append(t)
r=pd.concat(rows); r.to_csv(P+'out/a8_fifths.tsv',sep='\t',index=False,float_format='%.4g'); pd.set_option('display.width',250); print(r[r.fifth.isin([1,5])].round(3).to_string())
