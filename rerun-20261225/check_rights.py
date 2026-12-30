"""Every trait table of a source without a text licence: no words in the text columns. Reads all rows."""
import csv,gzip,json,sys,subprocess
from concurrent.futures import ProcessPoolExecutor
j=json.load(open('downloads.json')); no=set(j['text_rights']['not_included']); csv.field_size_limit(10**9)
def one(a):
    key,path=a; p=subprocess.Popen(['pigz','-dc',path],stdout=subprocess.PIPE,text=True,encoding='utf-8'); h=p.stdout.readline().rstrip('\n').split('\t')
    ix=[h.index(c) for c in ('source_text','context','comparison') if c in h]; n=bad=0
    for l in p.stdout:
        f=l.rstrip('\n').split('\t'); n+=1; bad+=any(f[i].strip() for i in ix)
    return key,n,bad,[h[i] for i in ix]
jobs=[(f['source'],f['path']) for f in j['files'] if f.get('table')=='traits' and f['format']=='tsv' and f['source'] in no]
with ProcessPoolExecutor(8) as ex: res=list(ex.map(one,jobs))
for r in res: print(*r)
print('tables',len(res),'rows',sum(r[1] for r in res),'rows with words',sum(r[2] for r in res))
