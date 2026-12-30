"""labels-v6 and measure-labels-v4 on release 20261225-1900: python labels_v6_run.py OUTFOLDER   (run from the repository root)"""
import sys; from pathlib import Path
sys.path.insert(0, '/mnt/data2/leechuck/flopoontology')
from flopo2.traitvision import bench_refs as B, labels_v6 as V
B.ATLAS_TSV = V.REL; B.SCRATCH = V.SCR; assert 'paper-g' in str(B.ATLAS_TSV) and 'paper-g' in str(B.SCRATCH), (B.ATLAS_TSV, B.SCRATCH)
V.main('all', sys.argv[1])
