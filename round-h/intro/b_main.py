from lib import *
A=pd.read_parquet('data/sp.parquet').reset_index().dropna(subset=['fti','fri','family','cont']); src=pd.read_parquet('data/src.parquet'); w=pd.read_parquet('data/dist.parquet')
out=[]
def base(d): return np.column_stack([spl(d.T_nat),spl(d.P_nat),spl(d.L_nat),np.log(d.n_nat),np.log(d.n_int),dum(d.cont)])
def rec(nm,**k): out.append(dict(test=nm,**k)); print(nm,{a:(round(b,4) if isinstance(b,float) else b) for a,b in k.items()},flush=True)
for oc,x in (('T_int','fti'),('P_int','fri')):
    rec(f'raw {oc}~{x}',**fit(A,A[oc],A[x],np.ones((len(A),1))+np.random.default_rng(0).normal(size=(len(A),1))*1e-3))
    rec(f'G2 {oc}~{x}',**fit(A,A[oc],A[x],base(A)))
    rec(f'G2 genus effects {oc}~{x}',**fit(A,A[oc],A[x],base(A),fe='genus'))
    OW=A.cont.isin(['EUROPE','AFRICA','ASIA-TEMPERATE','ASIA-TROPICAL']); NW=A.cont.isin(['NORTHERN AMERICA','SOUTHERN AMERICA'])
    for nm,m in (('Old World',OW),('New World',NW),('n_int>=3',A.n_int>=3),('n_int<=2',A.n_int<=2),('n_nat>=5',A.n_nat>=5)): d=A[m]; rec(f'{nm} {oc}~{x}',**fit(d,d[oc],d[x],base(d)))
    top=src.sources.value_counts().index[:25]; Z=np.column_stack([A.taxon.isin(src.taxon[src.sources==s]).values.astype(float) for s in top]); rec(f'C1 source dummies {oc}~{x}',**fit(A,A[oc],A[x],np.column_stack([base(A),Z])))
    lf=A.wc_woody.notna()|A.wc_annual.notna(); L=np.column_stack([A.wc_woody.fillna(-1)==1,A.wc_woody.isna(),A.wc_annual.fillna(0)==1]).astype(float); rec(f'C3 life form {oc}~{x}',**fit(A,A[oc],A[x],np.column_stack([base(A),L])))
    rec(f'C1+C3 {oc}~{x}',**fit(A,A[oc],A[x],np.column_stack([base(A),L,Z])))
# C4 placebo: half of native countries from the other half, same species, n_nat>=4
N=w[(w.introduced==0)&w.taxon.isin(A.taxon)].copy(); N['h']=np.random.default_rng(1).integers(0,2,len(N))
h=N.pivot_table(index='taxon',columns='h',values=['mat','logmap','abslat'],aggfunc='mean').dropna(); h.columns=[f'{a}{b}' for a,b in h.columns]
d=A.merge(h,on='taxon'); C=np.column_stack([spl(d.mat0),spl(d.logmap0),spl(d.abslat0),np.log(d.n_nat),np.log(d.n_int),dum(d.cont)])
for y,x,oc in (('mat1','fti','T_int'),('logmap1','fri','P_int')):
    rec(f'C4 other native half {y}~{x}',**fit(d,d[y],d[x],C)); rec(f'C4 same species, half native as control {oc}~{x}',**fit(d,d[oc],d[x],C))
    rec(f'C4b both halves controlled {oc}~{x}',**fit(d,d[oc],d[x],np.column_stack([C,spl(d.mat1),spl(d.logmap1),spl(d.abslat1)])))
pd.DataFrame(out).to_csv('out/g2.tsv',sep='\t',index=False)
