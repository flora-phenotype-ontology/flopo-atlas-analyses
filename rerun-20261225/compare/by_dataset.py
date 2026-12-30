"""Find TRY datasets that copy flora values: at least 10% of their size values (n >= 50) equal an
atlas bound exactly. Usage: python by_dataset.py TRY_TRAITS.tsv.gz ATLAS_DIR OUT_LIST.txt
The list feeds compare_try.py (4th argument) for the comparison with measured values only."""
import csv, gzip, sys
from collections import Counter, defaultdict
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
import compare, compare_try as ct
csv.field_size_limit(10**9)
compare.HERE = Path(sys.argv[2])
anum, _c, _r = compare.atlas()
tot, exact, names = Counter(), Counter(), {}
with gzip.open(sys.argv[1], "rt", encoding="latin-1") as f:
    r = csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE); next(r)
    for row in r:
        ds, name, tid, *_ = row; dn, std, unit, dup = row[5], row[9], row[10], row[11]
        if dup or tid not in ct.TID2NUM: continue
        sp = compare.binomial(name); c = ct.TID2NUM[tid]
        a = anum.get((c, sp)); fu = compare.TO.get(unit)
        if not sp or not a or not fu: continue
        try: v = float(std) * fu
        except ValueError: continue
        k = (ds, c); tot[k] += 1
        if any(abs(v - x) <= 1e-6 * max(x, 1e-9) for x in a if x != float("inf")): exact[k] += 1
flora = sorted({k[0] for k, n in tot.items() if n >= 50 and exact[k] / n >= 0.10}, key=int)
Path(sys.argv[3]).write_text("\n".join(flora) + "\n")
for k, n in tot.most_common():
    if k[0] in flora:
        print(f"{k[0]:>6} {k[1]:14} {n:7d} exact {exact[k]/n:5.0%}")
