"""D of Fritz and Purvis for each binary trait state on the species tree with sequences (GBMB); one flora record per species, chosen at random. -> out/D.tsv"""
import numpy as np, pandas as pd, pickle
from multiprocessing import Pool
from lib import *
R, T, pos, uni, num = load(); R = R[R.indep]; tr = pickle.load(open(W + 'data/trees.pkl', 'rb'))['gbmb']; R = R[R.species.isin(tr.tipindex)].reset_index(drop=True)
posn = -np.ones(R.r.max() + 1, int); posn[R.r.values] = np.arange(len(R)); S = pd.read_csv(W + 'out/signal_main.tsv', sep='\t', index_col=0)
todo = [t for t in S.index[(S.pairs_S >= 300) & (S.r_S >= 0.15)] if t.startswith('bin:')]
def one(t):
    rng = np.random.default_rng(abs(hash(t)) % 2 ** 31); r, y = trait_values(t, T, pos, uni, num); ok = r < len(posn); p = posn[r[ok]]; y = y[ok][p >= 0]; p = p[p >= 0]
    d = pd.DataFrame({'species': R.species.values[p], 'y': y, 'u': rng.random(len(p))}).sort_values('u').drop_duplicates('species')
    if len(d) < 300 or d.y.sum() < 20 or (1 - d.y).sum() < 20: return None
    t2 = Tree(tr.parent, tr.length, tr.name, keep=set(d.species)); yv = d.set_index('species').y.reindex(t2.tipnames).values
    return dict(trait=t, D=fp_D(t2, yv, rng, P=30), n_tips=len(yv), freq_tips=yv.mean())
if __name__ == '__main__':
    with Pool(6) as p: res = [x for x in p.imap_unordered(one, todo, chunksize=4) if x]
    pd.DataFrame(res).to_csv(W + 'out/D.tsv', sep='\t', index=False, float_format='%.4g'); print(len(res))
