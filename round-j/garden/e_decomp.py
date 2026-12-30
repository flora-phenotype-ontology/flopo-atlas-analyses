"""H3 decomposition of the introduced-species slope into the planting step and the establishment step; hemispheres;
leave one continent out; and H6: what random planting and establishment by home climate alone would give.
Tables out/h3_decomp.tsv, out/h6_null.tsv, out/fig_regions.tsv (regional means for the figure)."""
from lib import *
import sys
idx='fri' if 'rain' in sys.argv else 'fti'; x='mat' if idx=='fti' else 'logmap'; suf='' if idx=='fti' else '_rain'; hm='Th' if idx=='fti' else 'Ph'; bw=2.5 if idx=='fti' else 0.1
# hemisphere of a botanical country: median latitude of its point lists
lat=L[L.latitude.notna()&(L.n_area==1)].groupby('area').latitude.median(); south=set(lat[lat<0].index); north=set(lat[lat>=0].index)
if 'nullonly' not in sys.argv:
    rows=[]
    def sets_all(P,col):
        s=std_sets(P,col); i=D[D.introduced==1][['taxon','area']]; i=i[i.taxon.isin(S.index)]; i=i.assign(v=S[col].reindex(i.taxon).values); s['all WCVP introduced']=region_means(i,'v')
        k=i.merge(P[['taxon','area']],on=['taxon','area'],how='left',indicator=True); s['WCVP introduced, on no list of the region']=region_means(k[k._merge=='left_only'],'v'); return s
    for lab,lf in [('all lists',None),('botanic gardens removed',L[L.ref_type.isin(OUTDOOR)])]:
        P=pairs(lf)
        for col in [idx,idx+'_fam',idx+'_gen']:
            s=sets_all(P,col); rows.append(gap_row(f'{lab} | {col} | all regions',s,x=x))
            if col!=idx+'_fam':
                for hl,hs in [('northern hemisphere',north),('southern hemisphere',south)]: rows.append(gap_row(f'{lab} | {col} | {hl}',{k:v[v.index.isin(hs)] for k,v in s.items()},x=x))
                for c in sorted(AM.continent.unique()):
                    if c=='ANTARCTICA': continue
                    keep=set(AM.index[AM.continent!=c]); rows.append(gap_row(f'{lab} | {col} | without {c.title()}',{k:v[v.index.isin(keep)] for k,v in s.items()},x=x))
                # within continents: continent means removed from index and temperature
                d=pd.concat(s,axis=1).join(AM).dropna(subset=list(s)+[x]); cm=d.groupby('continent')[list(s)+[x]].transform('mean'); dd=d.copy(); dd[list(s)+[x]]=d[list(s)+[x]]-cm
                AM2=AM.copy(); AM2[x]=dd[x].reindex(AM.index); import lib; old=lib.AM; lib.AM=AM2; rows.append(gap_row(f'{lab} | {col} | within continents (continent means removed)',{k:dd[k] for k in s},x=x)); lib.AM=old
        if lab=='all lists': pd.concat(sets_all(P,idx),axis=1).join(AM[[x,'continent','l2']]).join(P.groupby(['area','est']).size().unstack().rename(columns={0:'n grown only',1:'n established'})).to_csv(G+f'out/fig_regions{suf}.tsv',sep='\t',float_format='%.4g')
    r=save(rows,f'h3_decomp{suf}.tsv')
    for k in ['slope grown only','slope grown and established','slope all grown','slope all WCVP introduced']: r['of native: '+k[6:]]=r[k]/r['slope native']
    r.to_csv(G+f'out/h3_decomp{suf}.tsv',sep='\t',index=False,float_format='%.4g')


# ---- H6 nulls. Unit region; draws repeated 200 times; the slope over the same regions as the base case
P=pairs(); rng=np.random.default_rng(3); base=pd.concat(std_sets(P,idx),axis=1).join(AM).dropna(); reg=base.index; Pr=P[P.area.isin(reg)]
sl=lambda m:np.polyfit(base[x].values,m.reindex(reg).values,1)[0]
pool=Pr.drop_duplicates('taxon')[['taxon',idx,hm]]; pool['bin']=np.floor(pool[hm]/bw); a=Pr[Pr.est==0]; e=Pr[Pr.est==1]; a=a.assign(bin=np.floor(a[hm]/bw)); e=e.assign(bin=np.floor(e[hm]/bw))
def draw_from(target,source,keys):
    """for each row of target a random row of source with the same keys; returns regional mean of idx of the draws (rows without a match dropped)"""
    src=source.assign(u=rng.random(len(source))).sort_values(keys+['u']); src['k']=src.groupby(keys).cumcount(); n=src.groupby(keys).size().rename('n')
    t=target[list(dict.fromkeys(keys+['area']))].join(n,on=keys).dropna(subset=['n']); t['k']=(rng.random(len(t))*t.n.values).astype(int); m=t.merge(src[keys+['k',idx]],on=keys+['k']); return m.groupby('area')[idx].mean(),len(m)/len(target)
res={k:[] for k in ['planting at random from the global grown pool','planting at random within home class','established drawn at random among the grown of the region','established drawn among the grown of the region within home class','matched share']}
for _ in range(200):
    res['planting at random from the global grown pool'].append(sl(a.assign(v=pool[idx].values[rng.integers(0,len(pool),len(a))]).groupby('area').v.mean()))
    res['planting at random within home class'].append(sl(draw_from(a,pool,['bin'])[0]))
    res['established drawn at random among the grown of the region'].append(sl(draw_from(e,pd.concat([a,e]),['area'])[0]))
    m,f=draw_from(e,pd.concat([a,e]),['area','bin']); res['established drawn among the grown of the region within home class'].append(sl(m)); res['matched share'].append(f)
obs=dict(zip(['grown only','grown and established','all grown','native'],[sl(base[k]) for k in ['grown only','grown and established','all grown','native']]))
out=[dict(quantity='observed slope: '+k,value=v) for k,v in obs.items()]+[dict(quantity=k,value=np.mean(v),lo=np.percentile(v,2.5),hi=np.percentile(v,97.5)) for k,v in res.items()]
gapm=obs['grown and established']-np.array(res['established drawn among the grown of the region within home class']); gapr=obs['grown and established']-np.array(res['established drawn at random among the grown of the region'])
out+=[dict(quantity='establishment step: observed minus random among grown',value=gapr.mean(),lo=np.percentile(gapr,2.5),hi=np.percentile(gapr,97.5)),dict(quantity='establishment step beyond home class',value=gapm.mean(),lo=np.percentile(gapm,2.5),hi=np.percentile(gapm,97.5)),
      dict(quantity='planting step beyond home class (observed grown only minus random within home class)',value=obs['grown only']-np.mean(res['planting at random within home class']))]
pd.DataFrame(out).assign(regions=len(reg),note='lo/hi: spread over 200 random draws, not a sampling interval').to_csv(G+f'out/h6_null{suf}.tsv',sep='\t',index=False,float_format='%.4g'); print(pd.DataFrame(out).round(4).to_string())
