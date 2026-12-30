"""Post hoc checks of the base gap: coldest region dropped; regions weighted; minimum species 50; median instead of mean. Table out/h1_posthoc.tsv."""
from lib import *
import lib
P=pairs(); rows=[]
cold=AM.mat.idxmin(); print('coldest region',cold,AM.mat.min())
rows.append(gap_row('regions below 0 C dropped',std_sets(P[P.mat>=0],'fti'))); rows.append(gap_row('regions below 0 C dropped, index within genus',std_sets(P[P.mat>=0],'fti_gen')))
rows.append(gap_row('at least 50 species per class and region',std_sets(P,'fti',50))); rows.append(gap_row('at least 10 species per class and region',std_sets(P,'fti',10)))
med=lambda p,col:(lambda g:g[g['size']>=20]['median'])(p.groupby('area')[col].agg(['median','size']))
rows.append(gap_row('regional median instead of mean',{'grown only':med(P[P.est==0],'fti'),'grown and established':med(P[P.est==1],'fti'),'all grown':med(P,'fti'),'native':native_means('fti')}))
# species counted once per class: each species weighted by 1/number of regions in the class (widespread species cannot dominate)
for ce,nm in [(0,'grown only'),(1,'grown and established')]: pass
k=P.groupby(['taxon','est']).area.transform('size'); w=1/k
wm=lambda p,ww:(lambda g:g[g.n>=20].m)(pd.DataFrame({'m':(p.fti*ww).groupby(p.area).sum()/ww.groupby(p.area).sum(),'n':p.groupby('area').size()}))
rows.append(gap_row('species weighted by 1/number of regions of its class',{'grown only':wm(P[P.est==0],w[P.est==0]),'grown and established':wm(P[P.est==1],w[P.est==1]),'all grown':region_means(P,'fti'),'native':native_means('fti')}))
# species grown in few regions against many
n=P.groupby('taxon').area.transform('nunique'); rows.append(gap_row('species grown in fewer than 5 regions',std_sets(P[n<5],'fti'))); rows.append(gap_row('species grown in 5 to 19 regions',std_sets(P[n.between(5,19)],'fti'))); rows.append(gap_row('species grown in 20+ regions',std_sets(P[n>=20],'fti')))
save(rows,'h1_posthoc.tsv')
