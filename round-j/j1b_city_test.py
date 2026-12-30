import numpy as np, pandas as pd
C=pd.read_parquet('out/j1_counts.parquet')
I=pd.read_parquet('/mnt/data2/leechuck/paper-g/f/sort/data/index.parquet').drop_duplicates('taxon').set_index('taxon')
D=pd.read_parquet('/mnt/data2/leechuck/paper-h/intro/data/dist.parquet'); ever=set(D[D.introduced==1].taxon)
c=pd.read_csv('dl/geonames/cities15000.txt',sep='\t',header=None,usecols=[1,4,5,8,14],names=['name','lat','lon','cc','pop'],quoting=3); big=c[c['pop']>=500000].reset_index(drop=True)
C=C.join(I[['fti','mat','family','wc_woody','wc_annual']],on='taxon').dropna(subset=['fti','mat'])
# form beyond range temperature: residual of fti on mat (all species)
b=np.polyfit(I.mat.dropna().reindex(I.fti.dropna().index).dropna(),I.fti.reindex(I.mat.dropna().index).dropna().reindex(I.mat.dropna().reindex(I.fti.dropna().index).dropna().index),1)
C['res']=C.fti-(b[0]*C.mat+b[1]); print('slope of form index on range temperature among species',round(b[0],3))
C['fam_fti']=C.fti-C.family.map(I.groupby('family').fti.mean())
def test(S,lab,inner=1,outer=2,minsp=40):
    g=S.groupby(['city','z'])[['fti','mat','res','fam_fti','wc_woody','wc_annual']].agg(['mean','size'])
    a=g.xs(inner,level='z'); o=g.xs(outer,level='z'); k=a.index.intersection(o.index); a,o=a.loc[k],o.loc[k]
    k=(a[('fti','size')]>=minsp)&(o[('fti','size')]>=minsp); a,o=a[k],o[k]
    out=[]
    for v in ['mat','fti','res','fam_fti','wc_woody','wc_annual']:
        d=(a[(v,'mean')]-o[(v,'mean')]); out.append((lab,v,len(d),d.mean(),d.mean()/(d.std()/np.sqrt(len(d))),(d>0).mean()))
    return out,(a[('fti','mean')]-o[('fti','mean')]),(a[('mat','mean')]-o[('mat','mean')])
rows=[]
r,dF,dT=test(C,'all species'); rows+=r
rows+=test(C[~C.taxon.isin(ever)],'never introduced anywhere')[0]
rows+=test(C[C.taxon.isin(ever)],'introduced somewhere')[0]
rows+=test(C[C.n>=3],'species with 3+ observations in the zone')[0]
rows+=test(C,'inner ring 5-15 km against countryside',inner=3)[0]
R=pd.DataFrame(rows,columns=['species','outcome','cities','core minus ring','z','share of cities >0']); R.to_csv('out/j1.tsv',sep='\t',index=False,float_format='%.4g'); print(R.round(3).to_string())
# dose: city size and latitude
x=pd.DataFrame({'dF':dF,'dT':dT}).join(big[['name','lat','pop','cc']]); x['lp']=np.log10(x['pop'])
print('correlation of form difference with log population',round(x.dF.corr(x.lp),3),' with thermal-range difference',round(x.dF.corr(x.dT),3))
for lab,s in [('|lat|<23.5',x.lat.abs()<23.5),('23.5-40',(x.lat.abs()>=23.5)&(x.lat.abs()<40)),('>=40',x.lat.abs()>=40)]:
    d=x[s]; print(lab,len(d),'form',round(d.dF.mean(),3),'z',round(d.dF.mean()/(d.dF.std()/np.sqrt(len(d))),1),'range temp',round(d.dT.mean(),3),'z',round(d.dT.mean()/(d.dT.std()/np.sqrt(len(d))),1))
x.to_csv('out/j1_cities.tsv',sep='\t',float_format='%.4g')
