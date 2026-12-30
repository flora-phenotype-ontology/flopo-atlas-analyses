"""Read the two trees, prune to the genera / species with records, save as pickles. Prints coverage."""
import numpy as np, pandas as pd, pickle, sys
sys.setrecursionlimit(10000); from lib import *
R = pd.read_parquet(W + 'data/rec.parquet'); R = R[R.indep]
p, l, lab = read_newick(W + 'trees/Trees/4_young_tree_smoothing_10_pruned_for_diversification_analyses.tre')
gz = Tree(p, l, lab, keep=set(R.genus), rename=lambda s: s.split('_')[2] if s.count('_') >= 2 else s)
print('Zuntini genus tree: tips kept', gz.ntip, 'of genera with records', R.genus.nunique(), 'records covered', R.genus.isin(gz.tipindex).mean().round(3), 'root age', gz.age.max().round(1))
p, l, lab = read_newick(W + 'trees/Trees/4_old_tree_smoothing_10_pruned_for_diversification_analyses.tre')
go = Tree(p, l, lab, keep=set(R.genus), rename=lambda s: s.split('_')[2] if s.count('_') >= 2 else s); print('old calibration root age', go.age.max().round(1))
p, l, lab = read_newick(W + 'trees/v0.1/GBMB.tre')
sb = Tree(p, l, lab, keep=set(R.species), rename=lambda s: s.replace('_', ' '))
print('Smith-Brown GBMB: tips kept', sb.ntip, 'of species with records', R.species.nunique(), 'records covered', R.species.isin(sb.tipindex).mean().round(3), 'root age', sb.age.max().round(1))
nch = np.bincount(sb.parent[sb.parent >= 0], minlength=sb.n); print('GBMB nodes with more than two children', (nch > 2).sum(), 'zero-length internal branches', ((sb.length <= 1e-9) & ~sb.tip).sum())
pickle.dump(dict(zuntini=gz, zuntini_old=go, gbmb=sb), open(W + 'data/trees.pkl', 'wb'))
