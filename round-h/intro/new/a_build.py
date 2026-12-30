import pandas as pd, numpy as np
R='/mnt/data2/leechuck/flopoontology/local-corpora/'; F='/mnt/data1/leechuck/paper-f/'
n=pd.read_csv(R+'wcvp/raw/wcvp_names.csv',sep='|',usecols=['plant_name_id','taxon_rank','taxon_status','taxon_name'],dtype=str)
n=n[(n.taxon_rank=='Species')&(n.taxon_status=='Accepted')].drop_duplicates('taxon_name')
w=pd.read_csv(R+'wcvp/raw/wcvp_distribution.csv',sep='|',usecols=['plant_name_id','continent','area_code_l3','introduced','extinct','location_doubtful'],dtype={'plant_name_id':str})
w=w[(w.extinct==0)&(w.location_doubtful==0)&w.area_code_l3.notna()]
cc=pd.read_csv(R+'trait-vision/applications/colour-countries.tsv',sep='\t',usecols=['country','mat','logmap','abslat']).rename(columns={'country':'area'})
w['area']=w.area_code_l3.str.upper()
w=w.merge(n[['plant_name_id','taxon_name']],on='plant_name_id').merge(cc,on='area').rename(columns={'taxon_name':'taxon'})
w=w.drop_duplicates(['taxon','area'])
w[['taxon','area','continent','introduced','mat','logmap','abslat']].to_parquet('data/dist.parquet')
g=lambda d,s:d.groupby('taxon').agg(**{'T_'+s:('mat','mean'),'P_'+s:('logmap','mean'),'L_'+s:('abslat','mean'),'n_'+s:('mat','size')})
a=g(w[w.introduced==0],'nat').join(g(w[w.introduced==1],'int'),how='inner')
c=w[w.introduced==0].groupby(['taxon','continent']).size().reset_index(name='n').sort_values(['taxon','n'],ascending=[True,False]).drop_duplicates('taxon').set_index('taxon').continent
a['cont']=c
I=pd.read_parquet('/mnt/data2/leechuck/paper-h/intro/new/data/index.parquet').drop_duplicates('taxon').set_index('taxon')
a=a.join(I[['family','genus','fti','fri','wc_woody','wc_annual']],how='left')
l=pd.read_csv(R+'trait-vision/labels-v6.tsv',sep='\t',usecols=['taxon','sources'])
s=l.dropna().drop_duplicates(); s=s.assign(sources=s.sources.str.split('[|,;]')).explode('sources').drop_duplicates()
s.to_parquet('data/src.parquet')
print('introduced species',len(a),'with form index',a.fti.notna().sum()); print(a[['n_int','n_nat','T_int','T_nat']].describe())
print(s.sources.value_counts().to_string())
a.to_parquet('data/sp.parquet')
