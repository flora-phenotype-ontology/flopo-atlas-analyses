"""J4/J5 pilot: sister-clade contrasts of species richness for every categorical trait state, and a parsimony count of origins.
Units: genera. Tree: Smith & Brown GBMB, one tip per genus (first tip met). Richness: accepted species per genus in WCVP."""
import numpy as np, pandas as pd, re, sys
from scipy.stats import binomtest
R='/mnt/data2/leechuck/flopoontology/local-corpora/'
n=pd.read_csv(R+'wcvp/raw/wcvp_names.csv',sep='|',usecols=['taxon_rank','taxon_status','genus','species_hybrid'],dtype=str)
rich=n[(n.taxon_rank=='Species')&(n.taxon_status=='Accepted')].genus.value_counts()
l=pd.read_parquet('/mnt/data2/leechuck/paper-g/f/morphospace/data/labels.parquet')
# tree -> nested lists of genus tips
s=open('/mnt/data2/leechuck/paper-i/dl/GBMB.tre').read().strip()
tok=re.findall(r'[(),;]|[^(),;]+',s)
stack=[[]]; seen=set()
for t in tok:
    if t=='(': stack.append([])
    elif t==')': c=stack.pop(); stack[-1].append(c)
    elif t in ',;': pass
    else:
        if stack[-1] and isinstance(stack[-1][-1],list) and t[0] in ':0123456789' : continue  # branch length / support after ')'
        g=t.split(':')[0].split('_')[0]
        if t[0]==':' : continue
        stack[-1].append(g)
root=stack[0][0]
# prune to one tip per genus (first met), collapse
def prune(x):
    if isinstance(x,str):
        if x in seen or x not in rich.index: return None
        seen.add(x); return x
    ch=[c for c in (prune(c) for c in x) if c is not None]
    if not ch: return None
    return ch[0] if len(ch)==1 else ch
sys.setrecursionlimit(100000); tree=prune(root); print('genera on tree',len(seen),'of',len(rich),'; species in them',int(rich[list(seen)].sum()),'of',int(rich.sum()))
def run(state,name):
    # state: Series genus -> 1/0 (pure) or -1 (mixed)
    out=[]; orig=[0,0]
    def rec(x):
        # returns (richness, n1, n0, mixed, fitch set)
        if isinstance(x,str):
            v=state.get(x,None); r=rich[x]
            if v is None: return (r,0,0,0,None)
            if v==1: return (r,1,0,0,{1})
            if v==0: return (r,0,1,0,{0})
            return (r,0,0,1,{0,1})
        cs=[rec(c) for c in x]
        if len(cs)==2:
            a,b=cs
            for p,q in ((a,b),(b,a)):
                if p[1]>0 and p[2]==0 and p[3]==0 and q[2]>0 and q[1]==0 and q[3]==0: out.append((p[0],q[0],p[1],q[2]))
        f=None
        for c in cs:
            if c[4] is None: continue
            if f is None: f=set(c[4])
            elif f&c[4]: f=f&c[4]
            else: f=f|c[4]; orig[0]+=1
        return (sum(c[0] for c in cs),sum(c[1] for c in cs),sum(c[2] for c in cs),sum(c[3] for c in cs),f)
    rec(tree)
    if len(out)<15: return None
    o=np.array(out,float); d=np.log2(o[:,0]/o[:,1]); k=d!=0; w=(d[k]>0).sum(); nn=k.sum()
    return dict(trait=name,pairs=len(o),richer_with_state=int(w),informative=int(nn),share=w/nn,p=binomtest(int(w),int(nn)).pvalue,mean_log2_ratio=d.mean(),changes=orig[0],genera_1=int((state==1).sum()),genera_0=int((state==0).sum()))
rows=[]
SEEDS=[1,2,3,4,5]
for t,lt in l.groupby('trait'):
    lt=lt.drop_duplicates('taxon'); lt=lt[lt.genus.isin(seen)]
    for st in sorted(set('|'.join(lt.allowed).split('|'))):
        has=lt.allowed.str.split('|').map(lambda v: st in v)
        if has.sum()<300: continue
        rs=[]
        for sd in SEEDS:
            pick=lt.assign(h=has.astype(int)).sample(frac=1,random_state=sd).drop_duplicates('genus').set_index('genus').h   # one random described species per genus
            r=run(pick,t+'='+st)
            if r: rs.append(r)
        if len(rs)==len(SEEDS):
            d=pd.DataFrame(rs); m_=d.median(numeric_only=True).to_dict(); m_['trait']=t+'='+st; m_['share_min']=d.share.min(); m_['share_max']=d.share.max(); rows.append(m_)
r=pd.DataFrame(rows); 
# shuffled control: permute states among scored genera of the same family is costly; here count expected false positives
r['q']=(r.p.rank()/len(r)).rdiv(r.p).clip(upper=1) if 0 else r.p*len(r)/r.p.rank()
r=r.sort_values('p'); r.to_csv('out/j4_random.tsv',sep='\t',index=False,float_format='%.4g')
pd.set_option('display.width',250); print(len(r),'trait states tested; p<0.05:',(r.p<0.05).sum(),'expected by chance',round(0.05*len(r),1)); print(r.head(40).round(3).to_string())
