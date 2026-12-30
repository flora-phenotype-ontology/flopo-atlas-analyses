import csv, gzip
import numpy as np
import pandas as pd

P_path = "/mnt/data2/leechuck/flopoontology/local-corpora/saudi-flora/predicted/download/predicted-traits.tsv.gz"
with gzip.open(P_path, "rt") as f:
    header = f.readline().strip().split("\t")
print("Columns of release predicted-traits.tsv.gz:", header)

P = pd.read_csv(P_path, sep="\t", usecols=["taxon", "trait", "value", "evidence", "expected_accuracy", "flora_value"] if "flora_value" in header else ["taxon", "trait", "value", "evidence", "expected_accuracy"], low_memory=False)
if "flora_value" in P.columns:
    P_nofl = P[P["flora_value"].isna() | (P["flora_value"].astype(str).str.strip() == "")].copy()
    print(f"Total rows={len(P)}, no-flora rows={len(P_nofl)}, no-flora species={P_nofl['taxon'].nunique()}")
    print("No-flora evidence counts:\n", P_nofl["evidence"].value_counts().to_string())
else:
    P_nofl = P.copy()
    print("No flora_value column")

P_nofl["value"] = P_nofl["value"].str.lower().str.replace(r"[\s\-]+", "_", regex=True)

R = "/mnt/data2/leechuck/flopoontology/local-corpora/trait-vision/bench-v1/refs/"
AL = {"plant_height": "height", "lifespan": "life_span", "life_form": "habit", "growth_form": "habit"}
rr = []
for name, f in [("austraits", "austraits.tsv.gz"), ("gift", "gift.tsv.gz"), ("try", "try7.tsv.gz"), ("westafrica", "west-africa.tsv")]:
    q = pd.read_csv(R + f, sep="\t", quoting=3, low_memory=False)
    q = q[q.kind == "cat"]
    q["trait"] = q.trait.str.lower().replace(AL)
    q["set"] = name
    q["ref"] = q.value.str.lower().str.replace(r"[ \-]+", "_", regex=True)
    rr.append(q[["taxon", "trait", "set", "ref"]])
refs = pd.concat(rr)

m = P_nofl.merge(refs, on=["taxon", "trait"])
m["hit"] = [float(v in r.split(";")) for v, r in zip(m.value, m.ref)]
print(f"\nNO-FLORA RELEASE merged with curated refs: pairs={len(m)}, species={m['taxon'].nunique()}")
print(f"OVERALL: expected={m['expected_accuracy'].mean():.4f}, observed={m['hit'].mean():.4f}, gap={m['hit'].mean() - m['expected_accuracy'].mean():+.4f}")
for ev, g in m.groupby("evidence"):
    print(f"  evidence={ev:8s}: pairs={len(g):6d}, species={g['taxon'].nunique():6d}, expected={g['expected_accuracy'].mean():.4f}, observed={g['hit'].mean():.4f}, gap={g['hit'].mean() - g['expected_accuracy'].mean():+.4f}")
for s, g in m.groupby("set"):
    print(f"  ref={s:11s}: pairs={len(g):6d}, expected={g['expected_accuracy'].mean():.4f}, observed={g['hit'].mean():.4f}, gap={g['hit'].mean() - g['expected_accuracy'].mean():+.4f}")
print("\nBy trait (no-flora release, sorted by gap):")
for t, g in sorted(m.groupby("trait"), key=lambda kv: kv[1]["hit"].mean() - kv[1]["expected_accuracy"].mean()):
    if len(g) >= 200:
        print(f"  {t:18s}: n={len(g):6d}, exp={g['expected_accuracy'].mean():.3f}, obs={g['hit'].mean():.3f}, gap={g['hit'].mean()-g['expected_accuracy'].mean():+.3f}")

# Also check sizes file
S_path = "/mnt/data2/leechuck/flopoontology/local-corpora/saudi-flora/predicted/download/predicted-sizes.tsv.gz"
with gzip.open(S_path, "rt") as f:
    sh = f.readline().strip().split("\t")
print("\nColumns of release predicted-sizes.tsv.gz:", sh)
PS = pd.read_csv(S_path, sep="\t", usecols=["taxon", "trait", "evidence"] + (["flora_value"] if "flora_value" in sh else []), low_memory=False)
if "flora_value" in PS.columns:
    ps_nf = PS[PS["flora_value"].isna() | (PS["flora_value"].astype(str).str.strip() == "")]
    print(f"predicted-sizes: total={len(PS)}, no-flora={len(ps_nf)}, no-flora species={ps_nf['taxon'].nunique()}")
else:
    print(f"predicted-sizes: total={len(PS)}, species={PS['taxon'].nunique()}")
