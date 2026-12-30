"""D: effect of flora-stated traits on six channels of human attention, within genus, at equal range size, latitude, climate, continent, source flora"""
import numpy as np, pandas as pd, re, os, sys
R='/mnt/data2/leechuck/flopoontology/local-corpora/'; sys.path.insert(0,'/mnt/data2/leechuck/paper-h/intro'); from lib import dem
m=pd.read_parquet('/mnt/data2/leechuck/paper-g/f/morphospace/data/meta.parquet').drop_duplicates('taxon').set_index('taxon'); l=pd.read_parquet('/mnt/data2/leechuck/paper-g/f/morphospace/data/labels.parquet')
m=m[m.n_areas.notna()&m.abslat.notna()&m.logmap.notna()]
n=pd.read_csv(R+'wcvp/raw/wcvp_names.csv',sep='|',usecols=['plant_name_id','ipni_id','taxon_rank','taxon_status','taxon_name','accepted_plant_name_id'],dtype=str)
acc=n[(n.taxon_rank=='Species')&(n.taxon_status=='Accepted')].drop_duplicates('taxon_name'); id2=acc.set_index('plant_name_id').taxon_name
n['acc']=n.accepted_plant_name_id.map(id2); nm=n.dropna(subset=['acc']).sort_values('taxon_status',key=lambda s:s!='Accepted').drop_duplicates('taxon_name').set_index('taxon_name').acc; ip=n.dropna(subset=['acc','ipni_id']).drop_duplicates('ipni_id').set_index('ipni_id').acc
A=pd.DataFrame(index=m.index)
if os.path.exists('data/counts.tsv'):
    c=pd.read_csv('data/counts.tsv',sep='\t',dtype={'specieskey':str}); c['t']=c.species.map(nm); c=c.dropna(subset=['t']); p=c.pivot_table(index='t',columns='basisofrecord',values='n',aggfunc='sum').reindex(m.index).fillna(0)
    A['photographs']=np.log2(p.HUMAN_OBSERVATION+1); A['specimens']=np.log2(p.PRESERVED_SPECIMEN+1)
else:
    t=pd.read_csv(os.path.expanduser('~/tmp/paper-d/flowering/data/obs-taxa.tsv'),sep='\t').set_index('species_taxon_id').taxon; c=pd.read_parquet('data/cells.parquet',columns=['sp','n']).groupby('sp').n.sum(); c.index=c.index.map(t); A['photographs']=np.log2(c.groupby(level=0).sum().reindex(m.index).fillna(0)+1)
w=pd.read_csv('data/wd.tsv',sep='\t',header=None,names=['i','n']); w['t']=w.i.map(ip); w=w.dropna(); A['wikipedia']=np.log2(w.groupby('t').n.max().reindex(m.index)+1)   # species with an entry
tip=set(x.replace('_',' ') for x in re.findall(r'[(,]([A-Z][A-Za-z\-]+_[a-z\-]+)[^:,()]*:',open('dl/GBMB.tre').read())); tip={nm.get(x) for x in tip}; A['sequence']=m.index.isin(tip).astype(float)
b=pd.read_csv('dl/bachman.csv',usecols=['taxon_name','observed_threat','predicted_threat','combined'],dtype=str).drop_duplicates('taxon_name').set_index('taxon_name').reindex(m.index); A['redlist']=b.observed_threat.notna().astype(float).where(b.combined.notna())
A['discovery']=-(m.year0-1753)/100
print(A.describe().round(2).to_string())
la=np.log(m.n_areas); C=pd.DataFrame({'a':la,'a2':la**2,'a3':la**3,'lat':m.abslat,'lat2':m.abslat**2,'mat':m.mat,'mat2':m.mat**2,'p':m.logmap,'p2':m.logmap**2},index=m.index)
cont=m.continents.str.get_dummies('|').astype(float); src=m.sources.str.get_dummies('|').astype(float); src=src.loc[:,src.sum()>500]; C=pd.concat([C,cont,src,m.year0.rename('y') if 0 else None],axis=1)
def eff(y,x,extra=None,k0=None):
    d=pd.concat([y.rename('y'),x.rename('x'),C]+([extra.rename('e'),(extra**2).rename('e2')] if extra is not None else []),axis=1,join='inner').dropna()
    if k0 is not None: d=d[k0.reindex(d.index).fillna(False).values]
    g=pd.factorize(m.genus.reindex(d.index))[0]; k=np.bincount(g)[g]>1; g=pd.factorize(g[k])[0]; M=dem(d.values[k].astype(float),g); y_,x_,Q=M[:,0],M[:,1],M[:,2:]; Q=Q[:,Q.std(0)>1e-9]; Q=Q/Q.std(0); ev,U=np.linalg.eigh(Q.T@Q); k_=ev>ev[-1]*1e-9; q=Q@(U[:,k_]/np.sqrt(ev[k_]))
    x_=x_-q@(q.T@x_); y_=y_-q@(q.T@y_); b=x_@y_/(x_@x_); e=y_-b*x_; se=np.sqrt((np.bincount(g,x_*e)**2).sum())/(x_@x_); return len(y_),b,b/se
def job(k):
    x=TT[k]; x=x[x.index.isin(m.index)]; o=[(k,c)+eff(A[c],x) for c in A.columns]
    if 'specimens' in A: o.append((k,'photographs|specimens')+eff(A.photographs,x,A.specimens))
    return o
def main():
    T={}
    for v in ['height','flower_diameter','petal_length','leaf_length','leaf_area','fruit_length','seed_length','n_flowers']: T[v+' (per doubling)']=m[v].dropna()/np.log10(2)
    for t in sorted(l.trait.unique()):
        a=l[l.trait==t].drop_duplicates('taxon').set_index('taxon').allowed.str.get_dummies('|').astype(float); a=a.div(a.sum(axis=1),axis=0)
        for s in a.columns:
            if a[s].sum()>=500: T[t+'='+s]=a[s]
    global TT; TT=T
    from multiprocessing import Pool
    with Pool(12) as p: rows=[o for x in p.imap_unordered(job,list(T),chunksize=1) for o in x]
    r=pd.DataFrame(rows,columns='trait channel n b z'.split()); r.to_csv('out/d1.tsv',sep='\t',index=False,float_format='%.4g')
    B=r.pivot(index='trait',columns='channel',values='b'); Z=r.pivot(index='trait',columns='channel',values='z'); S=Z.photographs; 
    print(pd.concat([B.round(3),Z.round(1).add_suffix('_z')],axis=1).loc[S.sort_values().index].to_string()); print('rank correlation of effects (z)\n',Z.corr('spearman').round(2).to_string())

if __name__=='__main__': main()
