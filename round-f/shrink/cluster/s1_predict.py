"""Per-sheet size predictions for all pilot sheets, every sheet scored by a head that saw no species of its genus.
Instrument A: heads on the species' flora value (ridge; MLP as in the paper).  Instrument B: ridge on the per-sheet
LeafMachine3 measurement.  Features: BioCLIP 2 whole-sheet embedding + mean of the 12 tile embeddings.
    python s1_predict.py OUT
Writes OUT/pred.npz (ids, fold, columns), OUT/lm3_sheets.tsv, OUT/s1.json."""
import sys, os, csv, glob, hashlib, json, time, collections
import numpy as np, torch
B = '/ibex/project/c2014/hohndor/flopo-herb'; O = sys.argv[1]
torch.set_num_threads(int(os.environ.get('SLURM_CPUS_PER_TASK', 4))); torch.manual_seed(0); np.random.seed(0)
t0 = time.time()
def log(*a): print(f'[{time.time()-t0:7.0f}s]', *a, flush=True)
def fold_of(genus): return (int(hashlib.md5(genus.encode()).hexdigest()[:8], 16) % 10) // 2

# ---- sheets
taxon, genus = {}, {}
with open(B + '/gbif/pilot.tsv', newline='') as f:
    for r in csv.DictReader(f, delimiter='\t', quoting=csv.QUOTE_NONE):
        taxon[int(r['gbifID'])] = r['taxon']; genus[int(r['gbifID'])] = r['genus'] or r['taxon'].split()[0]
log('pilot rows', len(taxon))
Xs, ids, seen = [], [], set()
for d in ('images', 'images-gbif'):
    for p in sorted(glob.glob(f'{B}/emb-bc2-tiles/{d}/sheets-*.npy')):
        i1 = [int(x) for x in open(p[:-4] + '.ids').read().split()]
        tp = p.replace('sheets-', 'tiles-')
        if not os.path.exists(tp): continue
        i2 = [int(x) for x in open(tp[:-4] + '.ids').read().split()]
        W = np.load(p); T = np.load(tp)
        if i1 != i2 or len(i1) != len(W) or len(i2) != len(T): log('skip mismatched', p); continue
        k = np.array([(g in taxon) and (g not in seen) for g in i1])
        seen.update(i1)
        if not k.any(): continue
        Xs.append(np.concatenate([W[k].astype(np.float16), T[k].astype(np.float32).mean(1).astype(np.float16)], 1))
        ids += [g for g, kk in zip(i1, k) if kk]
X = np.concatenate(Xs); del Xs; ids = np.array(ids, np.int64); N, D = X.shape
log('sheets', N, 'features', D)
mu = X[::7].astype(np.float32).mean(0); sd = X[::7].astype(np.float32).std(0) + 1e-6
def feat(rows): return torch.from_numpy((X[rows].astype(np.float32) - mu) / sd)
species = sorted({taxon[g] for g in ids.tolist()}); sidx = {s: i for i, s in enumerate(species)}; S = len(species)
sp = np.array([sidx[taxon[g]] for g in ids.tolist()]); fold = np.array([fold_of(genus[g]) for g in ids.tolist()])
nsheet = np.bincount(sp, minlength=S)

# ---- flora values
TR = ['leaf_length', 'leaf_width', 'leaf_area', 'leaflet_length', 'height', 'seed_length', 'fruit_length', 'petal_length']
Y = np.full((S, len(TR)), np.nan, np.float32)
with open(B + '/labels/measure-labels-v4.tsv', newline='') as f:
    for r in csv.DictReader(f, delimiter='\t', quoting=csv.QUOTE_NONE):
        if r['taxon'] in sidx and r['trait'] in TR: Y[sidx[r['taxon']], TR.index(r['trait'])] = float(r['log10_m'])
ymu, ysd = np.nanmean(Y, 0), np.nanstd(Y, 0)
Yz = (Y - ymu) / ysd
log('species', S, 'with flora value', dict(zip(TR, (~np.isnan(Y)).sum(0).tolist())))

# ---- LeafMachine3 per sheet
per = collections.defaultdict(lambda: collections.defaultdict(list)); cf = {}
for p in sorted(glob.glob(B + '/lm3/runs/s15k-*/reports/Data/leaf_measurements.csv')):
    with open(p, newline='') as f:
        for r in csv.DictReader(f):
            if r['detection_class'] != 'Leaf_WHOLE': continue
            g = int(r['image_stem']); cf[g] = (r['cf_source'], r['cf_px_per_cm'])
            def fl(k):
                try: v = float(r[k]); return v if v > 0 else None
                except ValueError: return None
            c = fl('cf_px_per_cm')
            L = fl('lamina_tip_base_length_cm'); Wd = fl('landmark_leaf_width_cm'); A = fl('lamina_area_incl_holes_cm2')
            Lb = fl('rotated_bbox_dim_max_px'); Wb = fl('rotated_bbox_dim_min_px'); Ap = fl('lamina_area_incl_holes_px')
            if L: per[g]['len'].append(np.log10(L))
            if Wd: per[g]['wid'].append(np.log10(Wd))
            if A: per[g]['area'].append(np.log10(A))
            if L and Wd: per[g]['lw'].append(np.log10(L / Wd))
            if Lb and c: per[g]['blen'].append(np.log10(Lb / c))
            if Wb and c: per[g]['bwid'].append(np.log10(Wb / c))
            if Lb: per[g]['blen_px'].append(np.log10(Lb))
            if Ap: per[g]['area_px'].append(np.log10(Ap))
size = {}                                      # image size and megapixels, all LM3 sheets
for p in sorted(glob.glob(B + '/lm3/runs/s15k-*/reports/Data/specimen_summary.csv')):
    with open(p, newline='') as f:
        for r in csv.DictReader(f): size[int(r['image_stem'])] = (r['original_width'], r['original_height'], r['cf_source'], r['cf_px_per_cm'], r['n_leaves_measured'])
KEYS = ['len', 'wid', 'area', 'lw', 'blen', 'bwid', 'blen_px', 'area_px']
with open(O + '/lm3_sheets.tsv', 'w') as o:
    o.write('gbifID\ttaxon\tgenus\twidth_px\theight_px\tcf_source\tcf_px_per_cm\tn_measured\t' + '\t'.join(f'n_{k}\tmed_{k}\tp90_{k}' for k in KEYS) + '\n')
    for g, (w, h, cs, c, nm) in size.items():
        row = [str(g), taxon.get(g, ''), genus.get(g, ''), w, h, cs, c, nm]
        for k in KEYS:
            v = per[g][k] if g in per else []
            row += [str(len(v)), f'{np.median(v):.4f}' if v else '', f'{np.percentile(v, 90):.4f}' if v else '']
        o.write('\t'.join(row) + '\n')
log('LM3 sheets', len(size), 'with whole leaves', len(per))

# ---- ridge on Gram matrices
def gram(rows, w, Ymat):
    """X'WX, X'WY, weights sum over rows with a value (one Gram per target because of missing values is avoided: rows = rows with the target)."""
    G = torch.zeros(D + 1, D + 1, dtype=torch.float64); b = torch.zeros(D + 1, Ymat.shape[1], dtype=torch.float64)
    for i in range(0, len(rows), 50000):
        r = rows[i:i + 50000]; x = torch.cat([feat(r), torch.ones(len(r), 1)], 1).double(); ww = torch.from_numpy(w[i:i + 50000]).double()[:, None]
        G += x.T @ (x * ww); b += x.T @ (torch.from_numpy(Ymat[i:i + 50000]).double() * ww)
    return G, b
def solve(G, b, lam):
    R = torch.eye(D + 1, dtype=torch.float64) * lam; R[D, D] = 0
    return torch.linalg.solve(G + R, b)
def predict(rows, beta):
    out = np.empty((len(rows), beta.shape[1]), np.float32)
    for i in range(0, len(rows), 100000):
        r = rows[i:i + 100000]; out[i:i + 100000] = (torch.cat([feat(r), torch.ones(len(r), 1)], 1).double() @ beta).float().numpy()
    return out
def spearman(a, b):
    ra = np.argsort(np.argsort(a)); rb = np.argsort(np.argsort(b)); return float(np.corrcoef(ra, rb)[0, 1])
LAMS = [1e-3, 1e-2, 1e-1, 1.0]            # times the trace of the Gram matrix / D
allrows = np.arange(N); info = {'traits': TR, 'n_sheets': int(N), 'ridge': {}, 'mlp': {}, 'B': {}}
cols, P = [], []

# Instrument A, ridge: one model per trait (rows with a flora value), weight 1 / sheets of the species
for j, t in enumerate(TR[:3]):
    has = ~np.isnan(Yz[sp, j]); pred = np.full(N, np.nan, np.float32)
    GF = []
    for f in range(5):
        rows = allrows[has & (fold == f)]; GF.append(gram(rows, (1.0 / nsheet[sp[rows]]).astype(np.float64), Yz[sp[rows], j:j + 1].astype(np.float64)))
    for f in range(5):
        v = (f + 1) % 5; inner = [g for g in range(5) if g not in (f, v)]
        Gi = sum(GF[g][0] for g in inner); bi = sum(GF[g][1] for g in inner); sc = float(torch.trace(Gi)) / D
        vrows = allrows[has & (fold == v)]; best = None
        for lam in LAMS:
            pv = predict(vrows, solve(Gi, bi, lam * sc))[:, 0]
            m = np.bincount(sp[vrows], pv, S) / np.maximum(np.bincount(sp[vrows], minlength=S), 1); k = np.bincount(sp[vrows], minlength=S) > 0
            r = spearman(m[k], Yz[k, j]);  best = (r, lam) if best is None or r > best[0] else best
        Go = Gi + GF[v][0]; bo = bi + GF[v][1]
        pred[fold == f] = predict(allrows[fold == f], solve(Go, bo, best[1] * float(torch.trace(Go)) / D))[:, 0]
        info['ridge'][f'{t}/fold{f}'] = {'lambda': best[1], 'inner_spearman': best[0]}
    m = np.bincount(sp, pred, S) / np.maximum(nsheet, 1); k = (nsheet > 0) & ~np.isnan(Yz[:, j])
    info['ridge'][t] = {'species': int(k.sum()), 'spearman_species_mean': spearman(m[k], Yz[k, j])}
    log('ridge', t, info['ridge'][t]); cols.append('A_ridge_' + t); P.append(pred * ysd[j] + ymu[j])

# Instrument A, MLP (paper's head: one hidden layer of 1024, GELU, dropout 0.1; all sizes as outputs, masked loss)
R = len(TR); hasany = ~np.isnan(Yz[sp]).all(1); predm = np.full((N, R), np.nan, np.float32)
Yt = torch.from_numpy(np.nan_to_num(Yz)); Mt = torch.from_numpy(~np.isnan(Yz))
for f in range(5):
    rows = allrows[hasany & (fold != f)]; w = torch.from_numpy((1.0 / nsheet[sp[rows]]).astype(np.float32)); spr = torch.from_numpy(sp[rows])
    net = torch.nn.Sequential(torch.nn.Linear(D, 1024), torch.nn.GELU(), torch.nn.Dropout(0.1), torch.nn.Linear(1024, R))
    EP, BS = 8, 4096; opt = torch.optim.AdamW(net.parameters(), lr=1e-3, weight_decay=1e-4)
    sched = torch.optim.lr_scheduler.OneCycleLR(opt, max_lr=1e-3, total_steps=EP * (len(rows) // BS + 1))
    for ep in range(EP):
        perm = torch.randperm(len(rows)); net.train(); tot = 0.0
        for i in range(0, len(rows), BS):
            b = perm[i:i + BS]; bs = np.sort(rows[b.numpy()]); bb = torch.from_numpy(np.searchsorted(rows, bs))
            out = net(feat(bs)); m = Mt[spr[bb]].float(); loss = (((out - Yt[spr[bb]]) ** 2) * m * w[bb][:, None]).sum() / (m * w[bb][:, None]).sum()
            opt.zero_grad(); loss.backward(); opt.step(); sched.step(); tot += float(loss)
        log('mlp fold', f, 'epoch', ep, 'loss', round(tot / (len(rows) // BS + 1), 4))
    net.eval(); te = allrows[fold == f]
    with torch.no_grad():
        for i in range(0, len(te), 100000): predm[te[i:i + 100000]] = net(feat(te[i:i + 100000])).numpy()
for j, t in enumerate(TR):
    m = np.bincount(sp, predm[:, j], S) / np.maximum(nsheet, 1); k = (nsheet > 0) & ~np.isnan(Yz[:, j])
    info['mlp'][t] = {'species': int(k.sum()), 'spearman_species_mean': spearman(m[k], Yz[k, j])}
    log('mlp', t, info['mlp'][t]); cols.append('A_mlp_' + t); P.append(predm[:, j] * ysd[j] + ymu[j])

# Instrument B: ridge on LM3 per-sheet medians (sheets with at least 3 measured leaves); genus held out
pos = {g: i for i, g in enumerate(ids.tolist())}
for key in ('len', 'wid', 'area', 'lw', 'blen_px'):
    gl = [g for g in per if g in pos and len(per[g][key]) >= 3]
    rows = np.array(sorted(pos[g] for g in gl)); yv = np.array([np.median(per[int(ids[r])][key]) for r in rows]); ym, ys = yv.mean(), yv.std(); yz = (yv - ym) / ys
    pred = np.full(N, np.nan, np.float32); fr = fold[rows]
    GF = [gram(rows[fr == f], np.ones((fr == f).sum()), yz[fr == f][:, None]) for f in range(5)]
    for f in range(5):
        v = (f + 1) % 5; inner = [g for g in range(5) if g not in (f, v)]
        Gi = sum(GF[g][0] for g in inner); bi = sum(GF[g][1] for g in inner); sc = float(torch.trace(Gi)) / D; best = None
        for lam in LAMS + [10.0]:
            pv = predict(rows[fr == v], solve(Gi, bi, lam * sc))[:, 0]; r = float(np.corrcoef(pv, yz[fr == v])[0, 1]); best = (r, lam) if best is None or r > best[0] else best
        Go = Gi + GF[v][0]; bo = bi + GF[v][1]
        pred[fold == f] = predict(allrows[fold == f], solve(Go, bo, best[1] * float(torch.trace(Go)) / D))[:, 0]
        info['B'][f'{key}/fold{f}'] = {'lambda': best[1], 'inner_r': best[0]}
    info['B'][key] = {'sheets': int(len(rows)), 'pearson_sheets_heldout_genus': float(np.corrcoef(pred[rows], yz)[0, 1])}
    log('B', key, info['B'][key]); cols.append('B_ridge_' + key); P.append(pred * ys + ym)

np.savez(O + '/pred.npz', ids=ids, fold=fold.astype(np.int8), cols=np.array(cols), P=np.stack(P, 1).astype(np.float32))
json.dump(info, open(O + '/s1.json', 'w'), indent=1); log('done')
