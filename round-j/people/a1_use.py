"""A: use against size. A0 printed values, A1 attention, A2 abundance/range measures, A3 sharp contrasts, A4 continents x categories + placebo, A7 independent lists.
Within genus, family-clustered errors. -> out/a_*.tsv"""
import numpy as np, pandas as pd, sys
import lib
from lib import *
b=load(); C=controls(b); l2=lambda s:np.log2(s+1)
ATT=pd.DataFrame({'spec':l2(b.n_spec),'spec2':l2(b.n_spec)**2,'photo':l2(b.n_photo),'photo2':l2(b.n_photo)**2,'wiki':l2(b.n_wiki),'year':b.year0,'seq':b.seq}); CA=pd.concat([C,ATT],axis=1)
SZ=['height','fruit_length','petal_length','flower_diameter','leaf_length','seed_length','n_flowers']; X={v:b[v]/L2 for v in SZ}
USE={'any use':'use','medicine':'u_ME','human food':'u_HF','materials':'u_MA','environmental':'u_EU','poison':'u_PO','animal food':'u_AF','social':'u_SU','fuel':'u_FU','gene source':'u_GS','invertebrate food':'u_IF'}
def row(tag,trait,out,y,x,ctrl,sub=None,rel=True):
    import lib; n,ng,be,se,z=one(b,y,x,ctrl,sub); mu=lib.LAST_MEAN
    return dict(test=tag,trait=trait,outcome=out,n=n,genera=ng,b=be,rel=be/mu if rel else np.nan,z=z,rate=mu)
def save(rows,name):
    r=pd.DataFrame(rows); r.to_csv(P+'out/'+name,sep='\t',index=False,float_format='%.4g'); print('\n==',name); print(r.round(3).to_string()); return r
# ---- A0 printed low/high
rows=[]
for v in ['height','fruit_length','petal_length','flower_diameter','leaf_length']:
    for o in ['any use','medicine']:
        y=b[USE[o]]
        rows.append(row('species value',v,o,y,X[v],C))
        rows.append(row('printed low value',v,o,y,b[v+'_lo']/L2,C)); rows.append(row('printed high value',v,o,y,b[v+'_hi']/L2,C))
        rows.append(row('species value, statements and sources in model',v,o,y,X[v],pd.concat([C,b[[v+'_st',v+'_ns']]],axis=1)))
        rows.append(row('species with one statement only',v,o,y,X[v],C,b[v+'_st']==1))
    rows.append(row('printed span (high-low) on use, value in model',v,'any use',b.use,(b[v+'_hi']-b[v+'_lo'])/L2,pd.concat([C,b[v]],axis=1)))
save(rows,'a0_printed.tsv')
# ---- A1 attention
rows=[]
for v in SZ:
    for o in ['any use','medicine']:
        y=b[USE[o]]; k=CA.notna().all(axis=1)&b[v].notna()
        rows.append(row('a base (same species)',v,o,y,X[v],C,k))
        rows.append(row('a + specimens',v,o,y,X[v],pd.concat([C,ATT[['spec','spec2']]],axis=1),k))
        rows.append(row('a + photographs',v,o,y,X[v],pd.concat([C,ATT[['photo','photo2']]],axis=1),k))
        rows.append(row('a + all attention',v,o,y,X[v],CA,k))
        rows.append(row('c no photograph',v,o,y,X[v],C,k&(b.n_photo==0)))
        rows.append(row('c at most 5 specimens',v,o,y,X[v],C,k&(b.n_spec<=5)))
        rows.append(row('c no photograph, + specimens, wiki, year, seq',v,o,y,X[v],pd.concat([C,ATT[['spec','spec2','wiki','year','seq']]],axis=1),k&(b.n_photo==0)))
    UF=b[[u for u in USE.values() if u!='use']]
    for ch,yy in [('photographs',ATT.photo),('specimens',ATT.spec),('wikipedia',ATT.wiki),('year of description (later = +)',b.year0)]:
        rows.append(row('b attention, base',v,ch,yy,X[v],C,rel=False)); rows.append(row('b attention, + 10 use flags',v,ch,yy,X[v],pd.concat([C,UF],axis=1),rel=False))
        rows.append(row('b attention, unused species only',v,ch,yy,X[v],C,b.use==0,rel=False))
A1=save(rows,'a1_attention.tsv')
# use effect on attention itself
rows=[]
for ch,yy in [('photographs',ATT.photo),('specimens',ATT.spec),('wikipedia',ATT.wiki),('year of description',b.year0),('sequence',b.seq)]:
    rows.append(row('use -> attention',ch,'log2 or years',yy,b.use,C,rel=False)); rows.append(row('medicine -> attention',ch,'log2 or years',yy,b.u_ME,C,rel=False))
save(rows,'a1_use_on_attention.tsv')
# ---- A2 abundance / range measures
rows=[]
for v in ['height','fruit_length','petal_length','leaf_length']:
    for o in ['any use','medicine']:
        y=b[USE[o]]
        for lab,rc in [('countries',None),('summed area',np.log2(b.area_km2)),('latitudinal extent',np.log2(b.lat_span+1))]:
            c=C if rc is None else pd.concat([C,rc.rename('r'),(rc**2).rename('r2')],axis=1)
            rows.append(row('range: '+lab,v,o,y,X[v],c))
        rows.append(row('one country only',v,o,y,X[v],C,b.nat==1)); rows.append(row('one country only + all attention',v,o,y,X[v],CA,b.nat==1))
        rows.append(row('never introduced',v,o,y,X[v],C,b.intr==0))
        rows.append(row('family effects instead of genus',v,o,*[y,X[v],C])) if 0 else None
save([r for r in rows if r],'a2_range.tsv')
# ---- A3 sharp contrasts
lab=pd.read_parquet('/mnt/data2/leechuck/paper-g/f/morphospace/data/labels.parquet'); ft=lab[lab.trait=='fruit_type'].drop_duplicates('taxon').set_index('taxon').allowed
print(ft.str.get_dummies('|').sum().sort_values().tail(15)); fleshy=ft.str.contains('berry|drupe|pome').reindex(b.index).fillna(False)
noEU=b.u_EU==0; rows=[]
for v in ['petal_length','flower_diameter']:
    for s,o in [('S1','medicine'),('S2','materials'),('S3','poison')]:
        rows.append(row(s+' irrelevant organ, no ornamental use',v,o,b[USE[o]],X[v],C,noEU)); rows.append(row(s+' same + all attention',v,o,b[USE[o]],X[v],CA,noEU))
        rows.append(row(s+' same + height, leaf length',v,o,b[USE[o]],X[v],pd.concat([C,b[['height','leaf_length']]],axis=1),noEU))
rows.append(row('S4 irrelevant organ: leaf, fleshy-fruited','leaf_length','human food',b.u_HF,X['leaf_length'],C,fleshy)); rows.append(row('S4 + all attention','leaf_length','human food',b.u_HF,X['leaf_length'],CA,fleshy))
rows.append(row('S4 + height','leaf_length','human food',b.u_HF,X['leaf_length'],pd.concat([C,b.height],axis=1),fleshy))
rows.append(row('S4 comparison: fruit, fleshy-fruited','fruit_length','human food',b.u_HF,X['fruit_length'],C,fleshy))
for v,o in [('height','materials'),('fruit_length','human food'),('petal_length','environmental'),('seed_length','human food'),('height','fuel')]:
    rows.append(row('relevant organ',v,o,b[USE[o]],X[v],C)); rows.append(row('relevant organ + all attention',v,o,b[USE[o]],X[v],CA))
# S5 joint
J=pd.DataFrame({v:X[v] for v in ['height','leaf_length','fruit_length','petal_length']})
for o in ['any use','medicine','human food','materials','poison','environmental','animal food','fuel','social']:
    for tag,c in [('S5 joint model, 4 organs',C),('S5 joint + all attention',CA)]:
        for (v,n,ng,be,se,z) in fit(b,b[USE[o]],J,c): rows.append(dict(test=tag,trait=v,outcome=o,n=n,genera=ng,b=be,rel=be/lib.LAST_MEAN,z=z,rate=lib.LAST_MEAN))
J3=J[['height','leaf_length','petal_length']]
for o in ['any use','medicine']:
    for (v,n,ng,be,se,z) in fit(b,b[USE[o]],J3,C): rows.append(dict(test='S5b joint, 3 organs (no fruit)',trait=v,outcome=o,n=n,genera=ng,b=be,rel=be/lib.LAST_MEAN,z=z,rate=lib.LAST_MEAN))
    for (v,n,ng,be,se,z) in fit(b,b[USE[o]],J3,C,noEU): rows.append(dict(test='S5b joint, 3 organs, no ornamental use',trait=v,outcome=o,n=n,genera=ng,b=be,rel=be/lib.LAST_MEAN,z=z,rate=lib.LAST_MEAN))
save(rows,'a3_sharp.tsv')
# ---- A4 continents x categories; placebo
rows=[]
for v in SZ:
    for o in USE: rows.append(row('all species',v,o,b[USE[o]],X[v],C)); rows.append(row('all species + attention',v,o,b[USE[o]],X[v],CA))
one_c=~b.conts.fillna('').str.contains(r'\|')&(b.conts.fillna('')!='')
for cont in sorted(b.conts[one_c].unique()):
    s=one_c&(b.conts==cont)
    for v in ['height','fruit_length','petal_length','flower_diameter','leaf_length']:
        for o in ['any use','medicine']: rows.append(row('continent: '+cont,v,o,b[USE[o]],X[v],C,s))
PL={}
for t in ['leaf_apex','leaf_base']:
    a=lab[lab.trait==t].drop_duplicates('taxon').set_index('taxon').allowed.str.get_dummies('|').astype(float); a=a.div(a.sum(axis=1),axis=0)
    for s_ in a.columns:
        if a[s_].sum()>=800: PL[t+'='+s_]=a[s_].reindex(b.index)
for k,x in PL.items():
    for o in USE: rows.append(row('placebo',k,o,b[USE[o]],x,C))
A4=save(rows,'a4_grid.tsv')
sm=[]
for tag,g in [('sizes x 11 outcomes',A4[A4.test=='all species']),('sizes x 11 outcomes + attention',A4[A4.test=='all species + attention']),('5 sizes x continents x 2',A4[A4.test.str.startswith('continent')]),('placebo: leaf apex and base states x 11',A4[A4.test=='placebo'])]:
    g=g.dropna(subset=['z']); sm.append(dict(set=tag,tests=len(g),beyond3=int((g.z.abs()>=3).sum()),expected3=round(0.0027*len(g),2),beyond2=int((g.z.abs()>=2).sum()),expected2=round(0.0455*len(g),1),positive=int((g.z>0).sum()),median_abs_z=g.z.abs().median()))
save(sm,'a4_summary.tsv')
# ---- A7 independent lists
rows=[]; notME=b.u_ME==0; dn=np.log2(b.duke_n.where(b.duke_n>0))
for v in SZ:
    rows.append(row('Duke medicinal, all species',v,'Duke',b.duke,X[v],C)); rows.append(row('Duke medicinal, all + attention',v,'Duke',b.duke,X[v],CA))
    rows.append(row('Duke, species not medicinal in WCUP',v,'Duke',b.duke,X[v],C,notME)); rows.append(row('Duke, species with no WCUP use at all',v,'Duke',b.duke,X[v],C,b.use==0))
    rows.append(row('Duke number of records (log2), listed species',v,'records',dn,X[v],C,rel=False))
    s=(b.use==0); rows.append(row('food 2026 new, against species in neither list',v,'food26 new',b.food26_new,X[v],C,s)); rows.append(row('food 2026 new + attention',v,'food26 new',b.food26_new,X[v],CA,s))
    rows.append(row('food 2026 (all)',v,'food26',b.food26,X[v],C))
    rows.append(row('number of use categories, used species',v,'n categories',b.n_use,X[v],C,b.use==1,rel=False)); rows.append(row('number of use categories, used species + attention',v,'n categories',b.n_use,X[v],CA,b.use==1,rel=False))
save(rows,'a7_independent.tsv')
