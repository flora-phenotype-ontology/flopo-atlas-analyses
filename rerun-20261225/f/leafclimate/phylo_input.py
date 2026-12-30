"""data/phylo_input.tsv for 09_phylo.R: woody and herbaceous dicots with a flora leaf margin and a range MAT whose name is a tip of ALLMB (v0.1).
usage: phylo_input.py SPECIES_PARQUET OUT"""
import re, sys, pandas as pd
sys.path.insert(0, '.')
tips = set(re.findall(r"[(,]'?([A-Za-z][^:,()'\[\];]*)", open('/mnt/data1/leechuck/paper-g/repo/local-corpora/trait-vision/applications/phylo/v0.1/ALLMB.tre').read()))
M = pd.read_parquet(sys.argv[1]); M = M[M.dicot.astype(bool) & M.fl_untoothed.isin([0, 1]) & M.mat.notna() & M.woody.notna()]
d = pd.DataFrame({'tip': M.index.str.replace(' ', '_'), 'y': M.fl_untoothed.astype(int).values, 'mat': M.mat.values, 'woody': (M.woody == 1).astype(int).values,
                  'tree': ((M.tree == 1) & (M.woody == 1)).astype(int).values, 'herb': (M.woody == 0).astype(int).values, 'family': M.family.values})
d = d[d.tip.isin(tips)]; d.to_csv(sys.argv[2], sep='\t', index=False); print(len(d))
