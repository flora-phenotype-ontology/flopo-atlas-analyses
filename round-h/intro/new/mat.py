import scipy.sparse as sps
from lib import *
D='/mnt/data2/leechuck/paper-g/f/climlink/data/'
def load():
    I=pd.read_parquet('/mnt/data2/leechuck/paper-h/intro/new/data/index.parquet').drop_duplicates('taxon').reset_index(drop=True)
    t=pd.read_parquet(D+'taxa.parquet').drop_duplicates('taxon').set_index('taxon').t; tc=pd.read_parquet(D+'tc.parquet'); cls=pd.read_csv(D+'classes.tsv',sep='\t')
    m=pd.Series(I.index.values,index=t.reindex(I.taxon).values); tc=tc[tc.t.isin(m.index)]
    X=sps.csr_matrix((np.ones(len(tc),np.float32),(m.reindex(tc.t).values,tc.k.values)),shape=(len(I),len(cls))); X.data[:]=1
    return I,X,cls
