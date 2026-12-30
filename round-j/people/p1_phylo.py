"""A6 / B5: phylogenetically independent species pairs on the Smith & Brown GBMB tree. For each test the tips with data are paired from the
tips upward (no branch used twice); difference in outcome against difference in size, regression through the origin with differences in
covariates; errors clustered by family; sign test. -> out/p1_phylo.tsv"""
import numpy as np, pandas as pd, re, sys
from lib import *
from scipy import stats
sys.setrecursionlimit(100000)
b=load(); R='/mnt/data2/leechuck/flopoontology/local-corpora/'
n=pd.read_csv(R+'wcvp/raw/wcvp_names.csv',sep='|',usecols=['plant_name_id','taxon_rank','taxon_status','taxon_name','accepted_plant_name_id'],dtype=str)
acc=n[(n.taxon_rank=='Species')&(n.taxon_status=='Accepted')].drop_duplicates('taxon_name'); id2=acc.set_index('plant_name_id').taxon_name
n['acc']=n.accepted_plant_name_id.map(id2); nm=n.dropna(subset=['acc']).sort_values('taxon_status',key=lambda s:s!='Accepted').drop_duplicates('taxon_name').set_index('taxon_name').acc.to_dict()
s=open('/mnt/data2/leechuck/paper-i/dl/GBMB.tre').read().strip()
# parse newick into children lists (iterative)
tok=re.findall(r'[(),;]|[^(),;]+',s); kids=[[]]; name=[None]; stack=[0]; cur=0; last=None
for t in tok:
    if t=='(':
        kids.append([]); name.append(None); i=len(kids)-1; kids[stack[-1]].append(i); stack.append(i); last=None
    elif t==',': last=None
    elif t==')': last=stack.pop()
    elif t==';': break
    else:
        lab=t.split(':')[0]
        if last is None:
            if lab: kids.append([]); name.append(lab); kids[stack[-1]].append(len(kids)-1)
        else: last=None
tips=[i for i in range(len(kids)) if not kids[i] and name[i]]; print('tips',len(tips))
tn={}; seen=set()
for i in tips:
    t=nm.get(name[i].replace('_',' '))
    if t is not None and t in b.index and t not in seen: tn[i]=t; seen.add(t)
print('tips matched to our species',len(tn))
order=[]; st=[0]
while st:
    i=st.pop(); order.append(i); st.extend(kids[i])
def pairs(ok):
    left={}; out=[]
    for i in reversed(order):
        if not kids[i]:
            if i in tn and tn[i] in ok: left[i]=tn[i]
            continue
        L=[left.pop(k) for k in kids[i] if k in left]
        while len(L)>=2: out.append((L.pop(),L.pop()))
        if L: left[i]=L[0]
    return out
C=pd.DataFrame({'la':np.log2(b.nat),'abslat':b.abslat,'mat':b.mat,'logmap':b.logmap,'woody':b.woody_wcvp.fillna(0)})
def test(tag,y,x,cov,within=True):
    d=pd.concat([y.rename('y'),x.rename('x'),C[cov]],axis=1).dropna(); pr=pairs(set(d.index)); A=d.loc[[p[0] for p in pr]].values-d.loc[[p[1] for p in pr]].values
    ga=b.genus.loc[[p[0] for p in pr]].values; gb=b.genus.loc[[p[1] for p in pr]].values; fam=b.family.loc[[p[0] for p in pr]].values; res=[]
    for lab,k in [('pairs within a genus',ga==gb),('all pairs',np.ones(len(pr),bool))]:
        M=A[k]; M=M[M[:,1]!=0]; f=pd.factorize(fam[k][A[k][:,1]!=0])[0]; yy,xx,Q=M[:,0],M[:,1],M[:,2:]
        if Q.shape[1]:
            bq=np.linalg.lstsq(Q,np.c_[yy,xx],rcond=None)[0]; yy=yy-Q@bq[:,0]; xx=xx-Q@bq[:,1]
        be=xx@yy/(xx@xx); e=yy-be*xx; se=np.sqrt((np.bincount(f,xx*e)**2).sum())/(xx@xx)
        sg=np.sign(M[:,0])*np.sign(M[:,1]); pos=int((sg>0).sum()); neg=int((sg<0).sum())
        res.append(dict(test=tag,pairs_set=lab,pairs=len(M),b=be,z=be/se,same_sign=pos,opposite_sign=neg,p_sign=stats.binomtest(pos,pos+neg).pvalue if pos+neg else np.nan))
    return res
rows=[]; Y=np.log2(b.nat)
for v in ['petal_length','flower_diameter','height','leaf_length','n_flowers','seed_length','fruit_length']:
    x=b[v]/L2
    rows+=test('range (log2 countries) on '+v,Y,x,['abslat','mat','logmap'])
    if v in('petal_length','height','fruit_length','leaf_length','flower_diameter'):
        rows+=test('any use on '+v,b.use,x,['la','abslat','mat','logmap']); rows+=test('medicine on '+v,b.u_ME,x,['la','abslat','mat','logmap'])
    if v=='petal_length':
        rows+=test('range (log2 summed area) on petal_length',np.log2(b.area_km2),x,['abslat','mat','logmap'])
        wa=b.lifeform.fillna('').str.lower().str.contains('annual'); rows+=test('range on petal_length, WCVP annuals',Y[wa],x,['abslat','mat','logmap']); rows+=test('range on petal_length, not annual',Y[~wa],x,['abslat','mat','logmap'])
        rows+=test('range on printed high petal length',Y,b.petal_length_hi/L2,['abslat','mat','logmap']); rows+=test('range on printed high petal length, WCVP annuals',Y[wa],b.petal_length_hi/L2,['abslat','mat','logmap'])
        rows+=test('range on petal_length, + height difference',Y,x,['abslat','mat','logmap']) if 0 else []
r=pd.DataFrame(rows); r.to_csv(P+'out/p1_phylo.tsv',sep='\t',index=False,float_format='%.4g'); pd.set_option('display.width',220); print(r.round(4).to_string())
