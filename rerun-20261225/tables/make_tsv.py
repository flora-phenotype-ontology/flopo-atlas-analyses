"""Trait tables of release 20261225-1900 for the paper, from its N-Quads (read only), with the functions of tools/atlas_downloads.py."""
import json, os, sys, time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
sys.path.insert(0, '/mnt/data2/leechuck/flopoontology')
import tools.atlas_downloads as D
REL = Path('/mnt/data2/leechuck/flopoontology/local-corpora/saudi-flora/releases/20261225-1900'); OUT = Path('/mnt/data1/leechuck/paper-g/tsv')
t0 = time.time(); meta = json.loads((REL / 'release.json').read_text()); present = [g for g in meta['graphs'] if (REL / g['file']).stat().st_size]
D.LOOKUP = D.Lookup(REL, meta['graphs']); print('lookup', round(time.time() - t0), flush=True)
per = defaultdict(dict)
for g in present:
    n = g['graph'].rsplit('/graph/', 1)[-1]
    if '/' in n: s, k = n.rsplit('/', 1); per[s][k] = str(REL / g['file'])
tasks = sorted(((s, k.get('index'), k.get('places'), str(OUT)) for s, k in per.items()), key=lambda t: -(os.path.getsize(t[1]) if t[1] else 0))
res = []
with ProcessPoolExecutor(max_workers=4) as pool:
    for r in pool.map(D.source_tables, tasks): res.append(r); print(r['source'], r.get('traits'), round(time.time() - t0), flush=True)
order = sorted(per); rows = {r['source']: r for r in res}
cnt = defaultdict(int)
for r in res:
    for t, c in r['taxa'].items(): cnt[t] += c
gz, nm = D.Gz(OUT / 'taxa.tsv.gz', D.TAXON_COLUMNS), D.Gz(OUT / 'taxon-names.tsv.gz', D.NAME_COLUMNS)
for iri in sorted(D.LOOKUP.taxa):
    p = D.LOOKUP.taxa[iri]
    if not any(o == D.FB + 'Taxon' for o in p.get(D.RDF_TYPE, [])): continue
    gz.write(D._cells(iri, p, D.TAXON_COLUMNS, {'trait_records': str(cnt.get(iri, 0))}))
    for node in p.get(D.FB + 'printedName', []): nm.write(D._cells(node, D.LOOKUP.taxa.get(node, {}), D.NAME_COLUMNS, {'taxon': iri}))
gz.close(); nm.close()
gz = D.Gz(OUT / 'terms.tsv.gz', D.TERM_COLUMNS)
for iri in sorted(D.LOOKUP.vocab):
    if D.LOOKUP.vocab[iri].get(D.FB + 'curie'): gz.write(D._cells(iri, D.LOOKUP.vocab[iri], D.TERM_COLUMNS))
gz.close()
for s in order:
    if (OUT / f'traits-{s}.tsv.gz').exists() and not rows[s].get('traits'): (OUT / f'traits-{s}.tsv.gz').unlink()
D._concatenate([OUT / f'traits-{s}.tsv.gz' for s in order if rows[s].get('traits')], OUT / 'traits-all.tsv.gz')
for f in OUT.glob('.*.part.gz'): f.unlink()
print('done', sum(r.get('traits', 0) for r in res), round(time.time() - t0), flush=True)
