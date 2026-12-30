"""C2: climate from photographs in 2-degree cells, native cells as control, introduced cells as outcome; and image-read form index"""
from lib import *
F='/mnt/data1/leechuck/paper-f/'
A=pd.read_parquet('data/sp.parquet').reset_index().dropna(subset=['fti','fri','family','cont'])
s=pd.read_parquet(F+'winners/spcell.parquet',columns=['sp','cy','cx','nat','intro']); tx=pd.read_csv('/home/leechuck/tmp/paper-d/flowering/data/obs-taxa.tsv',sep='\t').rename(columns={'species_taxon_id':'sp'})[['sp','taxon']].drop_duplicates('sp')
c=pd.read_parquet(F+'sort/data/spcellyear.parquet',columns=['cy','cx','Tcell','Pcell']).drop_duplicates(['cy','cx']); s=s.merge(c,on=['cy','cx']).merge(tx,on='sp'); s['P']=np.log(s.Pcell+5) if s.Pcell.max()>20 else s.Pcell
def ag(d,q): return d.groupby('taxon').agg(**{'t'+q:('Tcell','mean'),'p'+q:('P','mean'),'lo'+q:('Tcell','min'),'hi'+q:('Tcell','max'),'c'+q:('Tcell','size')})
d=A.merge(ag(s[s.nat>0],'n'),on='taxon').merge(ag(s[s.intro>0],'i'),on='taxon'); d=d[(d.cn>=5)&(d.ci>=3)]; print('cells with climate',len(c),'species',len(d)); out=[]
def base(d): return np.column_stack([spl(d.T_nat),spl(d.P_nat),spl(d.L_nat),np.log(d.n_nat),np.log(d.n_int),dum(d.cont)])
ph=lambda d:np.column_stack([spl(d.tn),spl(d.pn),spl(d.lon),spl(d.hin),np.log(d.cn),np.log(d.ci)])
def rec(nm,**k): out.append(dict(test=nm,**k)); print(nm,{a:(round(b,4) if isinstance(b,float) else b) for a,b in k.items()},flush=True)
for y,yc,x in (('ti','T_int','fti'),('pi','P_int','fri')):
    rec(f'cells {y}~{x}, country controls',**fit(d,d[y],d[x],base(d)))
    rec(f'cells {y}~{x}, country+cell controls',**fit(d,d[y],d[x],np.column_stack([base(d),ph(d)])))
    rec(f'countries {yc}~{x}, country+cell controls',**fit(d,d[yc],d[x],np.column_stack([base(d),ph(d)])))
pd.DataFrame(out).to_csv('out/c2.tsv',sep='\t',index=False)
