import pandas as pd, gzip
e=pd.read_csv('/home/leechuck/tmp/paper-d/foodchain/edges.tsv.gz',sep='\t',dtype=str); print(len(e)); print(e.group.value_counts().head(10)); print(e.type.value_counts().head(10)); print(e.cord.value_counts().head(15)); print(e.part.value_counts().head(12))
e=e[e.ccls.eq('Insecta')&e.taxon.notna()&e.cons.str.contains(' ',na=False)]; p=e.drop_duplicates(['taxon','cons']); print('insect-plant pairs',len(p),'insects',p.cons.nunique(),'plants',p.taxon.nunique())
