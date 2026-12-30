import json,time,urllib.request as u,zipfile,shutil
import sys
k=open('data/gbif_key.txt').read().strip(); H={'User-Agent':'research-client/1.0'}
while True:
    d=json.load(u.urlopen(u.Request('https://api.gbif.org/v1/occurrence/download/'+k,headers=H),timeout=60))
    if d['status'] in('SUCCEEDED','FAILED','KILLED','CANCELLED'): break
    time.sleep(60)
print(d['status'],d.get('doi'),d.get('size'))
if d['status']=='SUCCEEDED':
    open('data/counts.zip','wb').write(u.urlopen(u.Request(d['downloadLink'],headers=H),timeout=300).read()); z=zipfile.ZipFile('data/counts.zip'); n=[x for x in z.namelist() if x.endswith('.csv') or x.endswith('.tsv')][0]; shutil.copyfileobj(z.open(n),open('data/counts.tsv','wb')); print(open('data/counts.tsv').readline())
