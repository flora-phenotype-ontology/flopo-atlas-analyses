"""H2, post hoc check (added after the primary result was seen): is the form term a finer thermometer of home climate?
Flexible home-climate controls: regional temperature (and its square) interacted with home temperature, its square, native minimum,
maximum, native latitude, home rain, and with the WCVP climate class of the species. Table out/h2_extra.tsv."""
from lib import *
import d_within_lib as W
P=W.prep(pairs()); T=(P.mat.values-15)/5; ex={}
for n,v in [('Th',P.Th.values),('Th2',P.Th.values**2),('Thmin',P.Th_min.values),('Thmax',P.Th_max.values),('lat',P.lat_h.values),('Ph',P.Ph.values),('nnat',np.log(P.n_nat.values))]:
    v=(v-v.mean())/v.std(); ex['T_x_'+n]=T*v; ex['T2_x_'+n]=T**2*v
cl=P.climate.fillna('unknown'); 
for c in cl.value_counts().index[1:]:
    if (cl==c).sum()>200: ex['T_x_'+c]=T*(cl==c).values; ex['T2_x_'+c]=T**2*(cl==c).values
rows=W.run(P,['form','home','other']+list(ex),'M14 primary + flexible home climate x regional temperature',extra=ex)[:3]
ex2=dict(ex); 
for n in ['wc_woody','wc_annual']:
    v=P[n].fillna(0.5).values; ex2['T_x_'+n]=T*v; ex2['T2_x_'+n]=T**2*v
rows+=W.run(P,['form','home','other']+list(ex2),'M15 M14 + woody and annual x regional temperature',extra=ex2)[:3]
# index within genus: mismatch of the genus-centred part only (form of the species relative to its genus)
g=S.groupby('genus').fti.transform('mean').reindex(P.taxon).values; ex3={'form_genus':np.abs(g-P.mat.values)/5}
rows+=W.run(P,['form','form_genus','home','other'],'M16 form mismatch with the mismatch of the genus mean in the model',extra=ex3)
save(rows,'h2_extra.tsv')
