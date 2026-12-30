"""Count distinct atlas taxa for three ways of asking the same question."""
from pathlib import Path
from collections import defaultdict,Counter
import sys
import pandas as pd
import pyarrow.parquet as pq

base=Path(sys.argv[1])/'atlas'
children=defaultdict(set)
for line in (base/'tmp/subclass.tsv').read_text().splitlines()[1:]:
    x,p=[i.strip('<>').rsplit('/',1)[-1].replace('_',':') for i in line.split('\t')]
    children[p].add(x)
def descend(value):
    seen=set()
    stack=[value]
    while stack:
        v=stack.pop()
        if v not in seen:
            seen.add(v)
            stack.extend(children[v])
    return seen
queries=[('leaf','hairy','PATO:0000454'),('leaf','lobed','PATO:0001979'),
         ('leaf','pinnate','PATO:0000410'),('flower','yellow','FLOPO:0988004')]
index={root:descend(root) for _,_,root in queries}
hits=defaultdict(set)
tot=Counter()
for batch in pq.ParquetFile(base/'slim/all.parquet').iter_batches(batch_size=200000,
        columns=['status','taxon','low','high','negated','organ_group','quality_id','quality_label']):
    a=batch.to_pandas()
    tot.update(a.status.value_counts().to_dict())
    q=a[a.status.eq('accepted') & ~a.negated & a.low.isna() & a.high.isna() & a.organ_group.isin(['organ-leaf','organ-flower'])]
    for taxon,organ,ids,names in q[['taxon','organ_group','quality_id','quality_label']].itertuples(index=False,name=None):
        if not ids or not names: continue
        ids,names=ids.split('|'),names.split('|')
        if len(ids)!=len(names): continue
        for i,l in zip(ids,names):
            for part,word,v in queries:
                if organ!='organ-'+part: continue
                if i==v: hits[v,'direct'].add(taxon)
                if word in l: hits[v,'match'].add(taxon)
                if i in index[v]: hits[v,'hierarchy'].add(taxon)
                if word=='hairy' and l=='villous': hits[v,'villous'].add(taxon)
rows=[]
for part,word,v in queries:
    exact,match,tree=[hits[v,k] for k in ['direct','match','hierarchy']]
    rows.append(dict(part=part,word=word,root=v,direct=len(exact),literal=len(match),hierarchy=len(tree),
                     added=len(tree-match),outside=len(match-tree),villous_only=len(hits[v,'villous']-tree)))
print(tot)
print(rows)
pd.DataFrame(rows).to_csv('results/queries.tsv',sep='\t',index=False)
for name in ['dis_by_status','dis_by_mark_ref','cross_num','cross_cat']:
    x=pd.read_csv(base/f'tables/{name}.tsv',sep='\t')
    x.to_csv(f'results/{name}.tsv',sep='\t',index=False)
