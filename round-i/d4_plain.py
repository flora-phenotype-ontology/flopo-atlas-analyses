"""plain numbers: single-country species in five classes of flower size and height relative to their genus"""
from d2_joint import *
A['photo']=A.photographs>0; A['photo10']=A.photographs>=np.log2(11); A['db']=A.databases>0
d=pd.concat([fl,m.height,m.leaf_length,A[['photo','photo10','sequence','db']],m[['year0','genus','n_areas']]],axis=1); d=d.loc[:,~d.columns.duplicated()]
for v in ['flower','height','leaf_length']:
    q=d.dropna(subset=[v]); q=q[q.n_areas<=3]; q=q[q.groupby('genus')[v].transform('size')>=5]; r=q[v]-q.groupby('genus')[v].transform('median'); c=pd.qcut(r.rank(method='first'),5,labels=False)
    print(v,len(q),'factor between outer fifths',round(10**(r[c==4].median()-r[c==0].median()),1)); print(q.groupby(c)[['photo','photo10','sequence','db','year0']].agg('mean').round(3).to_string())
