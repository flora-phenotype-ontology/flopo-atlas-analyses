"""Per-photograph trait scores (held-out fold head for training genera, full head otherwise), sizes, organ head, metadata.
python score_photos.py BASE HEADS OUT --array-index I --array-size K"""
import argparse, csv, json, math, sys, datetime
from pathlib import Path
import numpy as np, torch
sys.path.insert(0, str(Path(__file__).resolve().parent))
import bulk_final as bf

p = argparse.ArgumentParser(); p.add_argument('base', type=Path); p.add_argument('heads', type=Path); p.add_argument('out', type=Path)
p.add_argument('--array-index', type=int, default=0); p.add_argument('--array-size', type=int, default=1); p.add_argument('--threads', type=int, default=32)
p.add_argument('--chunk', type=int, default=20000); p.add_argument('--batch'); p.add_argument('--limit', type=int, default=0)
a = p.parse_args()
torch.set_num_threads(a.threads); dev = 'cuda' if torch.cuda.is_available() else 'cpu'
cfg, traits, sizes = bf.load_heads(a.heads, dev)
train_genera = set(cfg['training_genera'])
ucols = cfg['ucols']; ufill = np.array([cfg['u_fill'][c] for c in ucols], np.float32)
kf, kr = ucols.index('pv:phenovision:flower'), ucols.index('pv:phenovision:fruit')
amap = bf.name_map(a.base / 'scale-v2' / 'map.tsv')
a.out.mkdir(parents=True, exist_ok=True)
cols = [f'{t}={c}' for t, h in traits.items() for c in h['classes']] + [f'size:{s}' for s in sizes['sizes']] + [f'organ:{o}' for o in ('bark', 'flower', 'fruit', 'habit', 'leaf', 'other')]
(a.out / 'columns.json').write_text(json.dumps(cols))
onet = None
todo = sorted(b for b in (a.base / 'emb').glob('batch-*') if (b / 'DONE').exists() and not (a.out / f'{b.name}.scores.npy').exists())
if a.batch: todo = [b for b in todo if b.name == a.batch]
else: todo = [b for b in todo if int(b.name.split('-')[1]) % a.array_size == a.array_index]
for b in todo:
    meta = {}
    genus_of = {}
    for r in csv.DictReader(open(a.base / 'manifests' / f'{b.name}.tsv'), delimiter='\t'):
        s = int(r['species_taxon_id'])
        try:
            d = datetime.date.fromisoformat(r['observed_on']); lat = float(r['latitude']); lon = float(r['longitude'])
        except Exception:
            continue
        meta[int(r['photo_id'])] = (s, lat, lon, d.year, d.month, d.timetuple().tm_yday, int(r['observer_id'] or 0), int(r['position'] or 0))
        if s not in genus_of: genus_of[s] = amap.get(s, r['taxon']).split()[0]
    shards = sorted(b.glob('shard-*.npy'))
    x = np.concatenate([np.load(s) for s in shards])
    ids = np.concatenate([np.array(s.with_suffix('.ids').read_text().split(), dtype=np.int64) for s in shards])
    keep = np.array([int(i) in meta for i in ids])
    x, ids = x[keep], ids[keep]
    if a.limit: x, ids = x[:a.limit], ids[:a.limit]
    z = np.load(a.base / 'pfold' / f'{b.name}.npz')
    pi, ph = z['photo_ids'], z['pheno'].astype(np.float32)
    order = np.argsort(pi, kind='stable'); pos = np.minimum(np.searchsorted(pi[order], ids), len(pi) - 1); hit = pi[order][pos] == ids
    u = np.tile(ufill, (len(ids), 1)); u[hit, kf] = ph[order[pos[hit]], 0]; u[hit, kr] = ph[order[pos[hit]], 1]
    M = np.array([meta[int(i)] for i in ids], dtype=np.float64)
    spid = M[:, 0].astype(np.int64)
    fold_sp = {s: (bf.bucket(g) // 2 if g in train_genera else 5) for s, g in genus_of.items()}
    fold = np.array([fold_sp[int(s)] for s in spid])
    if onet is None: onet = bf.organ_head(a.base / 'organ-gate', x.shape[1], dev)
    out = np.zeros((len(ids), len(cols)), np.float16)
    with torch.no_grad():
        for s0 in range(0, len(ids), a.chunk):
            xs = torch.from_numpy(x[s0:s0 + a.chunk]).float().to(dev); us = torch.from_numpy(u[s0:s0 + a.chunk]).to(dev)
            fs = fold[s0:s0 + a.chunk]; n = len(fs); blk = np.zeros((n, len(cols)), np.float32); c0 = 0
            groups = [(f, np.flatnonzero(fs == f)) for f in range(6)]
            for t, h in traits.items():
                C = len(h['classes'])
                for f, j in groups:
                    if not len(j): continue
                    jt = torch.from_numpy(j).to(dev)
                    lg, att = h['heads'][f](xs[jt], us[jt])
                    lq = torch.log_softmax(torch.log_softmax(lg.double(), 1).clamp(min=math.log(1e-8)) / h['T'][f], 1)
                    blk[j, c0:c0 + C] = torch.exp(lq).float().cpu().numpy()
                c0 += C
            K = len(sizes['sizes'])
            for f, j in groups:
                if len(j): blk[j, c0:c0 + K] = sizes['nets'][f](xs[torch.from_numpy(j).to(dev)]).cpu().numpy() * sizes['sd'] + sizes['mu']
            c0 += K
            blk[:, c0:c0 + 6] = torch.softmax(onet(xs), -1).cpu().numpy()
            out[s0:s0 + n] = blk
    m = np.zeros(len(ids), dtype=[('photo', 'i8'), ('species', 'i4'), ('lat', 'f4'), ('lon', 'f4'), ('year', 'i2'), ('month', 'i1'), ('doy', 'i2'), ('observer', 'i4'), ('position', 'i1'), ('fold', 'i1'), ('fl', 'f4'), ('fr', 'f4')])
    m['photo'] = ids; m['species'] = spid; m['lat'] = M[:, 1]; m['lon'] = M[:, 2]; m['year'] = M[:, 3]; m['month'] = M[:, 4]; m['doy'] = M[:, 5]; m['observer'] = M[:, 6]; m['position'] = M[:, 7]; m['fold'] = fold; m['fl'] = u[:, kf]; m['fr'] = u[:, kr]
    np.save(a.out / f'{b.name}.meta.npy', m)
    tmp = a.out / f'{b.name}.tmp.npy'; np.save(tmp, out); tmp.rename(a.out / f'{b.name}.scores.npy')
    print(b.name, 'photographs', len(ids), 'full-head share', round(float((fold == 5).mean()), 3), 'columns', len(cols), flush=True)
