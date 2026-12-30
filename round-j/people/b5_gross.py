"""B1: Grossenbacher et al. 2015 mating systems (Zenodo 4994066) against our petal length and ranges. -> out/b1_gross_*.tsv"""
import numpy as np, pandas as pd, glob, os, io
from lib import *
from scipy import stats
b=load(); R='/mnt/data2/leechuck/flopoontology/local-corpora/'
n=pd.read_csv(R+'wcvp/raw/wcvp_names.csv',sep='|',usecols=['plant_name_id','taxon_rank','taxon_status','taxon_name','accepted_plant_name_id'],dtype=str)
acc=n[(n.taxon_rank=='Species')&(n.taxon_status=='Accepted')].drop_duplicates('taxon_name'); id2=acc.set_index('plant_name_id').taxon_name
n['acc']=n.accepted_plant_name_id.map(id2); nm=n.dropna(subset=['acc']).sort_values('taxon_status',key=lambda s:s!='Accepted').drop_duplicates('taxon_name').set_index('taxon_name').acc
rd=lambda f:pd.read_csv(io.StringIO(open(f,encoding='latin-1').read().replace('\r\n','\n').replace('\r','\n')),dtype=str)
G=[]
for f in sorted(glob.glob(P+'dl/gross/ms/data mating system/*.csv')):
    d=rd(f); gen=os.path.basename(f).split('.')[0].capitalize(); d['clade']=os.path.basename(f)[:-4]; d['name']=gen+' '+d.species.str.strip().str.lower().str.replace('_',' ').str.split().str[0]; G.append(d[['clade','name','mate.sys']])
G=pd.concat(G).dropna(subset=['mate.sys']); G['ms']=G['mate.sys'].str.strip().str.lower(); print(G.ms.value_counts().to_string())
G['t']=G.name.map(nm); cnt=[('species with mating system',len(G)),('matched to accepted species',G.t.notna().sum())]; G=G.dropna(subset=['t']).drop_duplicates('t').set_index('t')
G=G[G.index.isin(b.index)]; cnt.append(('in our table',len(G))); G=G.join(b[['genus','family','nat','area_km2','lat_span','lat_max','petal_length','flower_diameter','height','leaf_length','n_flowers','abslat','annual','lifeform']])
G['self']=G.ms.map({'s':1.0,'o':0.0}); G['self3']=G.ms.map({'s':1.0,'o':0.0,'m':0.5,'v':0.5}); cnt+=[('selfers in our table',int((G.self==1).sum())),('outcrossers',int((G.self==0).sum())),('with petal length and s or o',int((G.self.notna()&G.petal_length.notna()).sum())),('with flower diameter and s or o',int((G.self.notna()&G.flower_diameter.notna()).sum()))]
G.to_csv(P+'out/b1_gross_species.tsv',sep='\t'); pd.DataFrame(cnt,columns=['what','n']).to_csv(P+'out/b1_gross_counts.tsv',sep='\t',index=False); print(pd.DataFrame(cnt).to_string())
def within(y,x,d,cl='clade'):
    d=d[[y,x,cl]].dropna(); d=d[d.groupby(cl)[x].transform('nunique')>1]
    if len(d)<8: return len(d),0,np.nan,np.nan,np.nan
    yy=d[y]-d.groupby(cl)[y].transform('mean'); xx=d[x]-d.groupby(cl)[x].transform('mean'); be=(xx*yy).sum()/(xx**2).sum(); e=yy-be*xx
    se=np.sqrt(((xx*e).groupby(d[cl]).sum()**2).sum())/(xx**2).sum(); 
    # permutation within clade
    rng=np.random.default_rng(0); bp=[]
    for _ in range(2000):
        xp=d.groupby(cl)[x].transform(lambda s:rng.permutation(s.values)); xp=xp-xp.groupby(d[cl]).transform('mean'); bp.append((xp*yy).sum()/(xp**2).sum())
    return len(d),d[cl].nunique(),be,be/se,(1+(np.abs(bp)>=abs(be)).sum())/2001
G['pet2']=G.petal_length/L2; G['fd2']=G.flower_diameter/L2; G['lnat']=np.log2(G.nat); G['larea']=np.log2(G.area_km2); G['lspan']=np.log2(G.lat_span+1); G['h2']=G.height/L2
rows=[]
for tag,y,x in [('(a) petal length (doublings), selfer minus outcrosser','pet2','self'),('(a) flower diameter','fd2','self'),('(a) petal length, mixed = 0.5','pet2','self3'),('(a) height (comparison)','h2','self'),
                ('(b) log2 countries, selfer minus outcrosser','lnat','self'),('(b) log2 summed area','larea','self'),('(b) log2 latitudinal extent+1','lspan','self'),('(b) highest latitude (deg)','lat_max','self'),
                ('(c) log2 countries per doubling of petal length, their clades','lnat','pet2'),('(c) log2 summed area per doubling of petal length','larea','pet2')]:
    r=within(y,x,G); rows.append(dict(test=tag,n=r[0],clades=r[1],b=r[2],z=r[3],p_perm=r[4]))
# their ranges against ours: sister table
S=rd(P+'dl/gross/sister.summary.table.csv'); S['gen']=S.genus.str.split('.').str[0].str.capitalize()
a=pd.DataFrame({'name':S.gen+' '+S['sp.A'].str.lower().str.split('_').str[0],'r':pd.to_numeric(S['A.range.res0.5'],errors='coerce')}); c=pd.DataFrame({'name':S.gen+' '+S['sp.B'].str.lower().str.split('_').str[0],'r':pd.to_numeric(S['B.range.res0.5'],errors='coerce')})
T=pd.concat([a,c]).dropna().drop_duplicates('name'); T['t']=T.name.map(nm); T=T.dropna().drop_duplicates('t').set_index('t').join(b[['nat','area_km2','genus']],how='inner'); 
rows.append(dict(test='their range area (0.5 deg cells) against our countries: Spearman',n=len(T),clades=T.genus.nunique(),b=stats.spearmanr(T.r,T.nat)[0],z=np.nan,p_perm=stats.spearmanr(T.r,T.nat)[1]))
rows.append(dict(test='their range area against our summed area: Spearman',n=len(T),clades=T.genus.nunique(),b=stats.spearmanr(T.r,T.area_km2)[0],z=np.nan,p_perm=stats.spearmanr(T.r,T.area_km2)[1]))
T['lr']=np.log2(T.r); T['ln']=np.log2(T.nat); w=T[T.groupby('genus').ln.transform('size')>1]; rr=stats.spearmanr(w.lr-w.groupby('genus').lr.transform('mean'),w.ln-w.groupby('genus').ln.transform('mean'))
rows.append(dict(test='same within genus (deviations): Spearman',n=len(w),clades=w.genus.nunique(),b=rr[0],z=np.nan,p_perm=rr[1]))
# sister pairs: selfer-outcrosser pairs, their ranges and our ranges, our petal
S['A']=(S.gen+' '+S['sp.A'].str.lower().str.split('_').str[0]).map(nm); S['B']=(S.gen+' '+S['sp.B'].str.lower().str.split('_').str[0]).map(nm); so=S[S['mate.diff'].isin(['s_o','o_s'])].copy()
so['s']=np.where(so['sp.A.mate']=='s',so.A,so.B); so['o']=np.where(so['sp.A.mate']=='s',so.B,so.A); so=so.dropna(subset=['s','o']); so=so[so.s.isin(b.index)&so.o.isin(b.index)]
for lab,f in [('sister pairs s-o: log2 countries, selfer minus outcrosser',lambda t:np.log2(b.nat[t].values)),('sister pairs s-o: log2 summed area',lambda t:np.log2(b.area_km2[t].values)),('sister pairs s-o: petal length (doublings)',lambda t:b.petal_length[t].values/L2),('sister pairs s-o: height (doublings)',lambda t:b.height[t].values/L2)]:
    d=pd.DataFrame({'d':f(so.s)-f(so.o),'g':so.genus.values}).dropna(); cm=d.groupby('g').d.mean()   # clade means, as in their sign test
    rows.append(dict(test=lab+' (mean of clade means; p = sign test over clades)',n=len(d),clades=len(cm),b=cm.mean(),z=cm.mean()/(cm.std()/np.sqrt(len(cm))) if len(cm)>2 else np.nan,p_perm=stats.binomtest(int((cm>0).sum()),int((cm!=0).sum())).pvalue if (cm!=0).sum() else np.nan))
r=pd.DataFrame(rows); r.to_csv(P+'out/b1_gross.tsv',sep='\t',index=False,float_format='%.4g'); pd.set_option('display.width',250); print(r.round(3).to_string())
print(G.groupby('clade').agg(n=('self','size'),s=('self',lambda s:(s==1).sum()),o=('self',lambda s:(s==0).sum()),petal=('petal_length','count'),fd=('flower_diameter','count')).to_string())
