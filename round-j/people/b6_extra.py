"""Post hoc follow-ups for B (written after the main B tables were seen): (1) Grossenbacher clades: petal and mating system jointly; (2) floras: share of annuals and effect in annuals;
(3) annuals: range measures, joint model, conservative printed high; latitude bands. -> out/b7_gross_joint.tsv, out/b7_floras_annual.tsv, out/b7_annuals.tsv"""
import numpy as np, pandas as pd
from lib import *
b=load(); CB=controls(b).drop(columns=['a','a2']); Y=np.log2(b.nat); wa=b.lifeform.fillna('').str.lower().str.contains('annual'); X=b.petal_length/L2; XH=b.petal_length_hi/L2
G=pd.read_csv(P+'out/b1_gross_species.tsv',sep='\t',index_col=0); G['pet2']=G.petal_length/L2; G['lnat']=np.log2(G.nat); d=G[['lnat','self','pet2','clade']].dropna(); d=d[d.groupby('clade').self.transform('nunique')>1]
dm=d[['lnat','self','pet2']]-d.groupby('clade')[['lnat','self','pet2']].transform('mean'); rows=[]
import statsmodels.api as sm
for cols in [['self'],['pet2'],['self','pet2']]:
    m=sm.OLS(dm.lnat,dm[cols]).fit(cov_type='HC1')
    for c in cols: rows.append(dict(model='+'.join(cols),term=c,n=len(dm),clades=d.clade.nunique(),b=m.params[c],z=m.tvalues[c]))
pd.DataFrame(rows).to_csv(P+'out/b7_gross_joint.tsv',sep='\t',index=False,float_format='%.4g'); print(pd.DataFrame(rows).round(3).to_string())
S=b.sources.str.get_dummies('|'); cc=CB[[c for c in CB if not c.startswith('src_')]]; rows=[]
for s in S.sum().sort_values(ascending=False).index:
    k=(S[s]==1)&b.petal_length.notna()
    if k.sum()<800: continue
    r=dict(flora=s,species_with_petal=int(k.sum()),share_annual=float(wa[k].mean()))
    for lab,sub,x in [('all',k,X),('annual',k&wa,X),('not_annual',k&~wa,X),('all_high',k,XH)]:
        n,ng,be,se,z=one(b,Y,x,cc,sub); r.update({'n_'+lab:n,'b_'+lab:be,'z_'+lab:z})
    rows.append(r)
r=pd.DataFrame(rows); r.to_csv(P+'out/b7_floras_annual.tsv',sep='\t',index=False,float_format='%.4g'); pd.set_option('display.width',250); print(r.round(3).to_string())
from scipy import stats; print('share annual vs effect, Spearman',stats.spearmanr(r.share_annual,r.b_all))
rows=[]
def row(tag,y,x,ctrl,sub): n,ng,be,se,z=one(b,y,x,ctrl,sub); return dict(test=tag,n=n,genera=ng,b=be,se=se,z=z)
for lab,sub in [('WCVP annuals',wa),('not annual',~wa)]:
    for o,y in [('log2 countries',Y),('log2 summed area',np.log2(b.area_km2)),('latitudinal extent (deg)',b.lat_span),('highest latitude (deg)',b.lat_max)]:
        rows.append(row(f'{lab}: {o} on petal length',y,X,CB,sub)); rows.append(row(f'{lab}: {o} on printed high petal length',y,XH,CB,sub))
    rows.append(row(f'{lab}: countries on petal, + height, leaf length',Y,X,pd.concat([CB,b[['height','leaf_length']]],axis=1),sub))
    rows.append(row(f'{lab}: countries on petal, + specimens',Y,X,pd.concat([CB,np.log2(b.n_spec+1).rename('sp')],axis=1),sub))
    rows.append(row(f'{lab}: countries on petal, errors by genus',*[Y,X,CB,sub])) 
    for v in ['height','leaf_length','n_flowers','seed_length','fruit_length']: rows.append(row(f'{lab}: countries on {v}',Y,b[v]/L2,CB,sub))
    for band,s in [('<23.5',b.abslat<23.5),('23.5-40',(b.abslat>=23.5)&(b.abslat<40)),('>=40',b.abslat>=40)]: rows.append(row(f'{lab}: countries on petal, latitude {band}',Y,X,CB,sub&s))
    rows.append(row(f'{lab}: introduced anywhere (0/1) on petal, native range in model',(b.intr>0).astype(float),X,pd.concat([CB,Y.rename('ny'),(Y**2).rename('ny2')],axis=1),sub))
# families among annuals: leave one family out
fam=b.family[wa&b.petal_length.notna()].value_counts().head(8)
for f in fam.index: rows.append(row(f'WCVP annuals without {f} ({fam[f]} species)',Y,X,CB,wa&(b.family!=f)))
r=pd.DataFrame(rows); r.to_csv(P+'out/b7_annuals.tsv',sep='\t',index=False,float_format='%.4g'); pd.set_option('display.max_rows',200); print(r.round(3).to_string())
