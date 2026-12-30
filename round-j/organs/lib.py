"""Shared code: data, Newick reader, products of standardised values over pairs of records from different floras, by rank and by tree node."""
import numpy as np, pandas as pd, re, os
W = '/mnt/data1/leechuck/paper-j/organs/'
# floras that copy each other (atlas table cross_pairs.tsv, more than 20% of shared size ranges identical): never paired
COPYSETS = [['ftea', 'powo-fz', 'africa-tree-db', 'powo-fsom', 'flora-zimbabwe', 'eflora-fop', 'powo-fwta', 'powo-fiq'], ['fdac', 'flora-gabon', 'korup-flora'], ['eflora-foc', 'plants-tibet'],
            ['eflora-fna', 'eflora-fom'], ['usda-plants', 'feis-plants', 'silvics-na']]

def load(indep=True, coarse=False):
    R = pd.read_parquet(W + 'data/rec.parquet')
    g = {f: f for f in R.flora.unique()}
    for s in COPYSETS:
        for f in s: g[f] = s[0]
    R['grp'] = R.flora.map(g)
    for c in ('species', 'genus', 'family', 'order', 'flora', 'grp'): R[c + '_c'] = pd.factorize(R[c])[0]
    T = pd.read_csv(W + 'data/traits.tsv', sep='\t', index_col=0)
    B = pd.read_parquet(W + 'data/bin.parquet'); U = pd.read_parquet(W + ('data/uni_coarse.parquet' if coarse else 'data/uni.parquet')); N = pd.read_parquet(W + 'data/num.parquet')
    pos = {t: d.r.values for t, d in B.groupby('trait')}; uni = {c: d.r.values for c, d in U.groupby('char')}; num = {t: (d.r.values, d.v.values) for t, d in N.groupby('trait')}
    return R, T, pos, uni, num

def trait_values(t, T, pos, uni, num, coarse=False):
    """records and raw values of a trait"""
    if t in num: return num[t]
    r = uni[T.at[t, 'char_coarse' if coarse else 'char']]; y = np.isin(r, pos[t]).astype(float); return r, y

def standardise(y, flora, within=True, minn=20):
    """centre within flora (or overall), scale by the pooled sd; returns z and keep mask"""
    if within:
        nf = flora.max() + 1; cnt = np.bincount(flora, minlength=nf); keep = cnt[flora] >= minn; m = np.bincount(flora, y, nf) / np.maximum(cnt, 1); z = y - m[flora]
    else:
        keep = np.ones(len(y), bool); z = y - y.mean()
    z = z[keep]; sd = np.sqrt((z ** 2).mean()); return (z / sd if sd > 0 else z), keep

def A_of(z, code, grp, ncode, ngrp):
    """per group of 'code': sum of products over ordered pairs of records from different flora groups; and number of such pairs"""
    S = np.bincount(code, z, ncode); n = np.bincount(code, minlength=ncode).astype(float); key = code.astype(np.int64) * ngrp + grp
    u, inv = np.unique(key, return_inverse=True); s2 = np.bincount(inv, z); c2 = np.bincount(inv).astype(float); cu = (u // ngrp).astype(int)
    return S ** 2 - np.bincount(cu, s2 ** 2, ncode), n ** 2 - np.bincount(cu, c2 ** 2, ncode)

def rank_products(z, sp, ge, fa, od, grp):
    """exact-level sums per family: columns XS NS WS VS XG NG WG VG XF NF WF VF (X products, N pairs, W = sum of sqrt(N)*mean product, V = sum sqrt(N));
    per order XO NO; rest X0 N0. Codes must be nested."""
    ngrp = grp.max() + 1; nsp, nge, nfa, nod = sp.max() + 1, ge.max() + 1, fa.max() + 1, od.max() + 1
    g_of_s = np.zeros(nsp, int); g_of_s[sp] = ge; f_of_g = np.zeros(nge, int); f_of_g[ge] = fa; o_of_f = np.zeros(nfa, int); o_of_f[fa] = od
    Xs, Ns = A_of(z, sp, grp, nsp, ngrp); Xg, Ng = A_of(z, ge, grp, nge, ngrp); Xf, Nf = A_of(z, fa, grp, nfa, ngrp); Xo, No = A_of(z, od, grp, nod, ngrp)
    Xa = z.sum() ** 2 - (np.bincount(grp, z, ngrp) ** 2).sum(); Na = float(len(z)) ** 2 - (np.bincount(grp, minlength=ngrp).astype(float) ** 2).sum()
    eg = Xg - np.bincount(g_of_s, Xs, nge), Ng - np.bincount(g_of_s, Ns, nge); ef = Xf - np.bincount(f_of_g, Xg, nfa), Nf - np.bincount(f_of_g, Ng, nfa)
    eo = Xo - np.bincount(o_of_f, Xf, nod), No - np.bincount(o_of_f, Nf, nod)
    f_of_s = f_of_g[g_of_s]; out = np.zeros((nfa, 12))
    def put(j, X, N, idx):
        ok = N > 0; w = np.sqrt(np.where(ok, N, 0)); mp = np.where(ok, X / np.where(ok, N, 1), 0)
        out[:, j] = np.bincount(idx, X * ok, nfa); out[:, j + 1] = np.bincount(idx, N * ok, nfa); out[:, j + 2] = np.bincount(idx, w * mp, nfa); out[:, j + 3] = np.bincount(idx, w, nfa)
    put(0, Xs, Ns, f_of_s); put(4, eg[0], eg[1], f_of_g); put(8, ef[0], ef[1], np.arange(nfa))
    return out, np.column_stack(eo), (Xa - Xo.sum(), Na - No.sum())

def rhos(F, w=None, weighted=True):
    """similarities r_S, r_G, r_F from the per-family table (optionally with family multiplicities w)"""
    if w is None: w = np.ones(len(F))
    a = (2, 3) if weighted else (0, 1)
    return [(w @ F[:, j + a[0]]) / max(w @ F[:, j + a[1]], 1e-12) for j in (0, 4, 8)]

# ---------------- trees
def read_newick(path):
    """-> dict(parent, length, label, children order arrays). Iterative; quoted labels allowed."""
    s = open(path).read().strip(); parent = []; length = []; label = []; cur = -1; i = 0; n = len(s); stack = []
    def new(p): parent.append(p); length.append(0.0); label.append(''); return len(parent) - 1
    cur = new(-1); node = cur
    while i < n:
        c = s[i]
        if c == '(':
            stack.append(node); node = new(node); i += 1
        elif c == ',':
            node = new(stack[-1]); i += 1
        elif c == ')':
            node = stack.pop(); i += 1
        elif c == ';': break
        elif c == ':':
            j = i + 1
            while j < n and s[j] not in ',();': j += 1
            try: length[node] = float(s[i + 1:j])
            except ValueError: length[node] = np.nan
            i = j
        elif c == "'":
            j = s.index("'", i + 1); label[node] = s[i + 1:j]; i = j + 1
        elif c == '[':
            i = s.index(']', i) + 1
        else:
            j = i
            while j < n and s[j] not in ',():;[': j += 1
            label[node] = s[i:j].strip(); i = j
    return np.array(parent), np.nan_to_num(np.array(length)), label

class Tree:
    def __init__(self, parent, length, label, keep=None, rename=None):
        """prune to tips with keep[label] (set) and rename tips; nodes with one child are removed"""
        n = len(parent); nch = np.bincount(parent[parent >= 0], minlength=n); istip = nch == 0
        name = [rename(l) if (rename and istip[i]) else l for i, l in enumerate(label)]
        alive = np.array([istip[i] and (keep is None or name[i] in keep) for i in range(n)])
        seen = set()
        for i in range(n):  # one tip per name
            if alive[i]:
                if name[i] in seen: alive[i] = False
                seen.add(name[i])
        cnt = alive.astype(int).copy()
        for i in range(n - 1, 0, -1): cnt[parent[i]] += cnt[i]          # children come after parents in reading order
        nlive = np.zeros(n, int)
        for i in range(1, n):
            if cnt[i] > 0: nlive[parent[i]] += 1
        keepn = (cnt > 0) & (alive | (nlive >= 2)); depth = np.zeros(n)
        for i in range(1, n): depth[i] = depth[parent[i]] + length[i]
        newid = -np.ones(n, int); newid[keepn] = np.arange(keepn.sum()); anc = -np.ones(n, int)  # nearest kept ancestor
        for i in range(1, n): p = parent[i]; anc[i] = p if keepn[p] else anc[p]
        ids = np.flatnonzero(keepn); self.parent = np.array([newid[anc[i]] if anc[i] >= 0 else -1 for i in ids]); self.depth = depth[ids]; self.n = len(ids)
        self.tip = alive[ids]; self.name = [name[i] for i in ids]; self.length = self.depth - np.where(self.parent >= 0, self.depth[self.parent], 0)
        # reading order is preorder: tips of a node are contiguous
        self.ntip = int(self.tip.sum()); tipno = np.cumsum(self.tip) - 1; self.lo = np.where(self.tip, tipno, self.ntip); self.hi = np.where(self.tip, tipno + 1, 0)
        for i in range(self.n - 1, 0, -1):
            p = self.parent[i]; self.lo[p] = min(self.lo[p], self.lo[i]); self.hi[p] = max(self.hi[p], self.hi[i])
        self.tipnames = [self.name[i] for i in np.flatnonzero(self.tip)]; self.tipindex = {t: k for k, t in enumerate(self.tipnames)}
        self.age = self.depth[self.tip].max() - self.depth; self.age[self.tip] = 0.0
        self.internal = np.flatnonzero(~self.tip)

def tree_products(z, tipc, grp, tr):
    """per node: products over ordered pairs of records from different flora groups whose common ancestor is that node (tips: same tip)."""
    ngrp = (grp.max() + 1) if len(grp) else 1; M = np.zeros((tr.ntip + 1, ngrp)); C = np.zeros((tr.ntip + 1, ngrp)); np.add.at(M, (tipc + 1, grp), z); np.add.at(C, (tipc + 1, grp), 1.0)
    M = np.cumsum(M, 0); C = np.cumsum(C, 0); S = M[tr.hi] - M[tr.lo]; K = C[tr.hi] - C[tr.lo]
    X = S.sum(1) ** 2 - (S ** 2).sum(1); N = K.sum(1) ** 2 - (K ** 2).sum(1); ch = tr.parent >= 0
    return X - np.bincount(tr.parent[ch], X[ch], tr.n), N - np.bincount(tr.parent[ch], N[ch], tr.n)

def wmean(X, N, sel):
    ok = sel & (N > 0); w = np.sqrt(N[ok]); return ((w * X[ok] / N[ok]).sum() / w.sum() if ok.any() else np.nan), N[ok].sum() / 2

# ---------------- D of Fritz and Purvis (2010)
def sister_sum(tr, X):
    """sum of absolute sister-clade differences; X = tips x P matrix of tip values (tip order of tr). Nodal values as in independent contrasts."""
    P = X.shape[1]; x = np.zeros((tr.n, P)); x[tr.tip] = X; v = np.zeros(tr.n); has = np.zeros(tr.n, bool); tot = np.zeros(P); par = tr.parent; L = np.maximum(tr.length, 1e-6)
    for i in range(tr.n - 1, 0, -1):
        p = par[i]; vb = L[i] + v[i]
        if not has[p]: x[p] = x[i]; v[p] = vb; has[p] = True
        else:
            va = v[p]; tot += np.abs(x[p] - x[i]); x[p] = (x[p] * vb + x[i] * va) / (va + vb); v[p] = va * vb / (va + vb)
    return tot

def sim_bm(tr, P, rng, length=None):
    L = tr.length if length is None else length; x = np.zeros((tr.n, P)); par = tr.parent; e = rng.standard_normal((tr.n, P)) * np.sqrt(np.maximum(L, 0))[:, None]
    for i in range(1, tr.n): x[i] = x[par[i]] + e[i]
    return x[tr.tip]

def fp_D(tr, y, rng, P=40):
    """D: 0 = as clumped as a Brownian threshold trait, 1 = random. y = 0/1 per tip."""
    y = np.asarray(y, float); obs = sister_sum(tr, y[:, None])[0]; R_ = np.column_stack([rng.permutation(y) for _ in range(P)]); r = sister_sum(tr, R_).mean()
    B = sim_bm(tr, P, rng); k = int(round(y.sum())); thr = np.sort(B, 0)[len(y) - k - 1] if k < len(y) else -np.inf; b = sister_sum(tr, (B > thr).astype(float)).mean()
    return (obs - b) / (r - b)
