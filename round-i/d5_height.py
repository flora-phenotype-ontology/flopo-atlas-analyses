"""Post hoc (26 Dec 2026): is a species with a taller flora height, within its genus, more likely to have a height in a trait database? Also at equal specimens and at equal photographs."""
from d2_joint import *
H=M.cu_height.notna().astype(float).reindex(m.index).fillna(0); X3=X[['flower','height','leaf_length']]; X1=X[['height']]
sq=lambda s:pd.concat([s.rename('e'),(s**2).rename('e2')],axis=1)
show('curated height ~ height',fit(H,X1)); show('  equal specimens',fit(H,X1,ex=sq(A.specimens))); show('  equal photographs',fit(H,X1,ex=sq(A.photographs)))
show('curated height ~ flower, height, leaf',fit(H,X3)); show('  equal specimens',fit(H,X3,ex=sq(A.specimens)))
show('specimens at equal photographs',fit(A.specimens,X3,ex=sq(A.photographs)))
one=m.continents
for c in ['AFRICA','ASIA-TEMPERATE','NORTHERN AMERICA','SOUTHERN AMERICA','ASIA-TROPICAL']: show(c,fit(H,X1,one==c))
d=pd.concat([m.height,H.rename('h'),m.genus],axis=1).dropna(); r=d.groupby('genus').height.rank(pct=True); k=d.groupby('genus').height.transform('size')>=5; q=np.ceil(r[k]*5).clip(1,5); print(d[k].groupby(q).h.agg(['mean','size']))
