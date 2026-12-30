import json,time,urllib.parse,urllib.request as u
H={'User-Agent':'research-client/1.0','Accept':'application/json'}; todo=[0,1,3,4,5,6,7,8,9]; f=open('data/wd.tsv','a'); tries={}
while todo:
    d=todo.pop(0); q='SELECT ?i ?n WHERE { ?t wdt:P961 ?i ; wikibase:sitelinks ?n . FILTER(STRENDS(?i,"%s-1")||STRENDS(?i,"%s-2")||STRENDS(?i,"%s-3")||STRENDS(?i,"%s-4")) }'%(d,d,d,d)
    try:
        r=json.load(u.urlopen(u.Request('https://query.wikidata.org/sparql?format=json&query='+urllib.parse.quote(q),headers=H),timeout=75))['results']['bindings']
        f.writelines(f"{x['i']['value']}\t{x['n']['value']}\n" for x in r); f.flush(); print(d,len(r),flush=True)
    except Exception as e:
        print(d,e,flush=True); tries[d]=tries.get(d,0)+1
        if tries[d]<4: todo.append(d)
    time.sleep(70)
