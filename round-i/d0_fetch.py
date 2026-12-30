import json,sys,time,urllib.parse,urllib.request as u
from concurrent.futures import ThreadPoolExecutor
H={'User-Agent':'research-client/1.0','Accept':'application/json'}
def get(url,t=100):
    for k in range(3):
        try: return json.load(u.urlopen(u.Request(url,headers=H),timeout=t))
        except Exception as e: err=e; time.sleep(3)
    return {'err':str(err)}
def gbif(a):
    b,o=a; q=f'https://api.gbif.org/v1/occurrence/search?limit=0&taxonKey=7707728&basisOfRecord={b}&facet=speciesKey&facetLimit=50000&facetOffset={o}'
    r=get(q); return a,(r['facets'][0]['counts'] if r.get('facets') else r)
if sys.argv[1]=='gbif':
    jobs=[(b,o) for b in ['PRESERVED_SPECIMEN','HUMAN_OBSERVATION'] for o in range(0,400000,50000)]
    with ThreadPoolExecutor(3) as p, open('data/gbif_counts.tsv','w') as f:
        for (b,o),c in p.map(gbif,jobs):
            print(b,o,len(c) if isinstance(c,list) else c,flush=True)
            if isinstance(c,list): f.writelines(f"{b}\t{x['name']}\t{x['count']}\n" for x in c)
else:
    def wd(d):
        q='SELECT ?i ?n WHERE { ?t wdt:P961 ?i ; wikibase:sitelinks ?n . FILTER(STRENDS(?i,"%s-1")||STRENDS(?i,"%s-2")||STRENDS(?i,"%s-3")||STRENDS(?i,"%s-4")) }'%(d,d,d,d)
        return d,get('https://query.wikidata.org/sparql?format=json&query='+urllib.parse.quote(q),70)
    with ThreadPoolExecutor(3) as p, open('data/wd.tsv','w') as f:
        for d,r in p.map(wd,range(10)):
            c=r.get('results',{}).get('bindings'); print(d,len(c) if c else r,flush=True)
            if c: f.writelines(f"{x['i']['value']}\t{x['n']['value']}\n" for x in c)
