"""Trait tables of release 20261225-1900 for the paper, from its N-Quads (read only), with the row functions of tools/atlas_downloads.py.
Streams slices of each index file (its subjects are sorted, a record's alternatives follow it), so memory stays small.
usage: make_tsv2.py [source ...]   (without a source: all, then taxa, names, terms and traits-all)"""
import json, os, subprocess, sys, time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
sys.path.insert(0, '/mnt/data2/leechuck/flopoontology')
import pyoxigraph as ox
import tools.atlas_downloads as D
REL = Path('/mnt/data2/leechuck/flopoontology/local-corpora/saudi-flora/releases/20261225-1900'); OUT = Path('/mnt/data1/leechuck/paper-g/tsv')
SLICE = 48 << 20; FB = D.FB; SEP = b'/alternative/'
def root(line): return line.split(b'> ', 1)[0].split(SEP, 1)[0]
def bounds(path):
    size = os.path.getsize(path); cuts = [0]
    with open(path, 'rb') as f:
        while cuts[-1] + SLICE < size:
            f.seek(cuts[-1] + SLICE); f.readline(); first = f.readline()
            if not first: break
            r = root(first)
            while True:
                pos = f.tell(); l = f.readline()
                if not l or root(l) != r: break
            if not l: break
            cuts.append(pos)
    return list(zip(cuts, cuts[1:] + [size]))
def work(t):
    source, path, i, a, b = t
    with open(path, 'rb') as f: f.seek(a); buf = f.read(b - a)
    data = {}
    for q in ox.parse(input=buf, format=ox.RdfFormat.N_QUADS):
        if isinstance(q.subject, ox.BlankNode): continue
        data.setdefault(q.subject.value, {}).setdefault(q.predicate.value, []).append(q.object.value)
    keys = list(data); first, last = keys[0], keys[-1]; ok = all(x < y for x, y in zip(keys, keys[1:])); del buf
    part = OUT / f'.p-{source}-{i:05d}.gz'; counts = defaultdict(int); n = 0; missing = 0
    proc = subprocess.Popen(['gzip', '-4'], stdin=subprocess.PIPE, stdout=part.open('wb'))
    for s, props in data.items():
        if FB + 'TraitRecord' not in props.get(D.RDF_TYPE, []): continue
        pairs = []
        for node in props.get(FB + 'alternative', []):
            alt = data.get(node)
            if alt is None: missing += 1; continue
            if alt.get(FB + 'quality') and alt.get(FB + 'frequency'): pairs.append(f"{D.curie(alt[FB + 'quality'][0])}={alt[FB + 'frequency'][0]}")
        proc.stdin.write(('\t'.join(D._cells(s, props, D.TRAIT_COLUMNS, {'alternative_frequencies': '|'.join(sorted(pairs))})) + '\n').encode()); n += 1
        if props.get(FB + 'taxon'): counts[props[FB + 'taxon'][0]] += 1
    proc.stdin.close(); assert proc.wait() == 0
    return source, i, n, dict(counts), ok, missing, first, last
if __name__ == '__main__':
    t0 = time.time(); only = set(sys.argv[1:]); meta = json.loads((REL / 'release.json').read_text())
    D.LOOKUP = D.Lookup(REL, meta['graphs']); print('lookup', round(time.time() - t0), flush=True)
    idx = {}
    for g in meta['graphs']:
        n = g['graph'].rsplit('/graph/', 1)[-1]
        if n.endswith('/index') and (REL / g['file']).stat().st_size: idx[n[:-6]] = str(REL / g['file'])
    if only: idx = {s: p for s, p in idx.items() if s in only}
    tasks = [(s, p, i, a, b) for s, p in idx.items() for i, (a, b) in enumerate(bounds(p))]; tasks.sort(key=lambda t: t[3] - t[4]); print('slices', len(tasks), flush=True)
    res = defaultdict(list); cnt = defaultdict(int)
    with ProcessPoolExecutor(max_workers=6) as pool:
        for k, r in enumerate(pool.map(work, tasks)):
            res[r[0]].append(r); assert r[5] == 0, ('alternative outside its slice', r[:3])
            for t, c in r[3].items(): cnt[t] += c
            if k % 50 == 0: print(k, round(time.time() - t0), flush=True)
    head = subprocess.run(['gzip', '-c'], input=('\t'.join(D.header(D.TRAIT_COLUMNS)) + '\n').encode(), stdout=subprocess.PIPE, check=True).stdout
    def join(target, parts):
        with open(target, 'wb') as o:
            o.write(head)
            for p in parts: o.write(p.read_bytes())
    allparts = []
    for s in sorted(res):
        rs = sorted(res[s], key=lambda r: r[1]); parts = [OUT / f'.p-{s}-{r[1]:05d}.gz' for r in rs]
        seam = all(x[7] < y[6] for x, y in zip(rs, rs[1:])); tot = sum(r[2] for r in rs)
        print(s, tot, 'sorted', all(r[4] for r in rs), 'slices in order', seam, flush=True)
        if tot: join(OUT / f'traits-{s}.tsv.gz', parts); allparts += parts
    if not only:
        join(OUT / 'traits-all.tsv.gz', allparts)
        gz, nm = D.Gz(OUT / 'taxa.tsv.gz', D.TAXON_COLUMNS), D.Gz(OUT / 'taxon-names.tsv.gz', D.NAME_COLUMNS)
        for iri in sorted(D.LOOKUP.taxa):
            p = D.LOOKUP.taxa[iri]
            if not any(o == FB + 'Taxon' for o in p.get(D.RDF_TYPE, [])): continue
            gz.write(D._cells(iri, p, D.TAXON_COLUMNS, {'trait_records': str(cnt.get(iri, 0))}))
            for node in p.get(FB + 'printedName', []): nm.write(D._cells(node, D.LOOKUP.taxa.get(node, {}), D.NAME_COLUMNS, {'taxon': iri}))
        gz.close(); nm.close(); gz = D.Gz(OUT / 'terms.tsv.gz', D.TERM_COLUMNS)
        for iri in sorted(D.LOOKUP.vocab):
            if D.LOOKUP.vocab[iri].get(FB + 'curie'): gz.write(D._cells(iri, D.LOOKUP.vocab[iri], D.TERM_COLUMNS))
        gz.close()
    for f in OUT.glob('.p-*.gz'): f.unlink()
    print('done', sum(r[2] for v in res.values() for r in v), round(time.time() - t0), flush=True)
