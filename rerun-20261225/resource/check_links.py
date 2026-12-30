from concurrent.futures import ThreadPoolExecutor
from urllib.request import Request, urlopen
links = [
    'https://flopo.phenomebrowser.net/',
    'https://flopo.phenomebrowser.net/downloads',
    'https://flopo.phenomebrowser.net/sparql',
    'https://doi.org/10.5281/zenodo.25461137',
    'https://zenodo.org/api/records/25461137',
    'https://github.com/flora-phenotype-ontology/flopoontology',
    'https://github.com/flora-phenotype-ontology/flopoontology/blob/v2026-11-30/ontology/flopo.owl',
    'https://github.com/flora-phenotype-ontology/FLOPOVision',
    'https://huggingface.co/bio-ontology-research-group/FLOPOVision',
    'https://huggingface.co/bio-ontology-research-group/FLOPOVision-Sheet',
    'https://bio2vec.net/data/flopovision/',
    'https://doi.org/10.15468/dl.wxp2vn']
def check(url):
    try:
        with urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0'}), timeout=15) as f:
            import re
            s=f.read(200000).decode('utf8','replace')
            title=re.search(r'<title>(.*?)</title>',s,re.S)
            return url,f.status,(title.group(1).strip() if title else s[:110])
    except Exception as e:
        return url,str(e)
with ThreadPoolExecutor(5) as pool:
    for result in pool.map(check, links): print(*result)
