"""Compare the FLOPO Trait Atlas with TRY 7 (data request 54720, public data).

Usage: python -I compare_try.py TRY_TRAITS.tsv.gz ATLAS_DIR OUT_DIR
TRY_TRAITS: the trait rows of 54720.txt (columns DatasetID, AccSpeciesName, TraitID, TraitName,
DataID, DataName, OrigValueStr, OrigUnitStr, ValueKindName, StdValue, UnitName, OrigObsDataID,
ErrorRisk, StdValueStr). ATLAS_DIR holds atlas-slim.tsv.gz (see tools/trait_comparison/compare.py).
Duplicates (OrigObsDataID set) and outliers (ErrorRisk > 4) are left out.
"""
import csv, gzip, json, math, re, statistics, sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import compare  # noqa: E402

csv.field_size_limit(10**9)
NUM = {"plant height": {"3106", "3107"}, "leaf length": {"144", "940"}, "leaf width": {"145"},
       "seed length": {"27"}, "fruit length": {"918"}, "fruit width": {"917"}}
TID2NUM = {t: c for c, ts in NUM.items() for t in ts}
CAT = {"42": "growth form", "38": "woodiness", "59": "life cycle", "37": "deciduousness",
       "99": "fruit type"}


def catval(c, v):
    """Map one TRY original value to the atlas value space; None when absent or ambiguous.

    Bare codes whose meaning depends on the dataset (0/1, yes/no, y/n) are left out, and so are
    values that name two classes ("shrub/tree", "non-woody/woody", "deciduous/evergreen").
    """
    v = v.strip().lower()
    out = set()
    if c == "growth form":
        if re.search(r"\btree|^t$", v):
            out.add("tree")
        if re.search(r"shrub|^s$", v):
            out.add("shrub")
        if re.search(r"\bherb|forb|grass|graminoid|^h$", v):
            out.add("herb")
    elif c == "woodiness":
        if re.search(r"non[- ]?woody|not woody|herbaceous|^herb|^h$", v):
            out.add("non-woody")
        if re.search(r"(?<!non-)(?<!non )(?<!not )\bwoody$|^woody|^w$", v):
            out.add("woody")
    elif c == "life cycle":
        if re.search(r"biennial|^b$", v):
            out.add("biennial")
        if re.search(r"\bannuals?\b|^a$", v):
            out.add("annual")
        if re.search(r"perennial|^p$|^per$", v):
            out.add("perennial")
    elif c == "deciduousness":
        if re.search(r"semi|brevi|briefly", v):
            return None
        if re.search(r"deciduous|summer.?green|aestival|^d$", v):
            out.add("deciduous")
        if re.search(r"(?<!non)evergreen|^e$|^ev$", v):
            out.add("evergreen")
    elif c == "fruit type":
        for k in ("capsule", "berry", "drupe", "legume"):
            if k in v and "aggregate" not in v:
                out.add(k)
        if v == "pod" or "loment" in v:
            out.add("legume")
    return out.pop() if len(out) == 1 else None


def read_try(path, skip=frozenset()):
    num = defaultdict(list)  # (concept, sp) -> [values in cm]
    cat = defaultdict(set)
    used = Counter()
    with gzip.open(path, "rt", encoding="latin-1") as f:
        r = csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        next(r)
        for row in r:
            ds, name, tid, _tn, _did, _dn, orig, _ou, _kind, std, unit, dup, risk, _ss = row[:14]
            if dup or ds in skip:
                continue
            try:
                if risk and float(risk) > 4:
                    continue
            except ValueError:
                pass
            sp = compare.binomial(name)
            if not sp:
                continue
            if tid in TID2NUM:
                dn = _dn.lower()
                if "categorical" in dn or (TID2NUM[tid].startswith("leaf") and "leaflet" in dn):
                    continue
                f_ = compare.TO.get(unit)
                try:
                    v = float(std) * f_ if f_ else None
                except ValueError:
                    v = None
                if v and v > 0:
                    num[(TID2NUM[tid], sp)].append(v)
                    used[TID2NUM[tid]] += 1
            elif tid in CAT:
                val = catval(CAT[tid], orig)
                if val:
                    cat[(CAT[tid], sp)].add(val)
                    used[CAT[tid]] += 1
    return num, cat, used


def main(try_path, atlas_dir, out_dir, skip_file=None, tag="try7"):
    out = Path(out_dir)
    compare.HERE = Path(atlas_dir)
    anum, acat, _ = compare.atlas()
    skip = frozenset(Path(skip_file).read_text().split()) if skip_file else frozenset()
    tnum, tcat, used = read_try(try_path, skip)
    report = {"try_records_used": dict(used), "datasets_left_out": sorted(skip, key=int)}
    lines = ["| Trait | Atlas species | TRY species | Both | Atlas only | Agreement on shared species |",
             "|---|---|---|---|---|---|"]
    pairs = {}
    for c in NUM:
        ours = {sp: v for (cc, sp), v in anum.items() if cc == c and v[1] > 0}
        theirs = {sp: v for (cc, sp), v in tnum.items() if cc == c}
        both = sorted(set(ours) & set(theirs))
        x = [math.log10(ours[s][1]) for s in both]
        y = [math.log10(max(theirs[s])) for s in both]
        ratio = [10 ** (a - b) for a, b in zip(x, y)]
        w2 = sum(0.5 - 1e-9 <= q <= 2 + 1e-9 for q in ratio) / len(ratio) if ratio else float("nan")
        rho = compare.spearman(x, y) if len(x) > 2 else float("nan")
        med = statistics.median(ratio) if ratio else float("nan")
        # share of species whose TRY median lies inside the atlas range [min, max]
        inside = sum(ours[s][0] * (1 - 1e-9) <= statistics.median(theirs[s]) <= ours[s][1] * (1 + 1e-9)
                     for s in both) / len(both) if both else float("nan")
        pairs[c] = (both, [ours[s][1] for s in both], [max(theirs[s]) for s in both])
        lines.append(f"| {c} (max) | {len(ours):,} | {len(theirs):,} | {len(both):,} | "
                     f"{len(set(ours) - set(theirs)):,} | Spearman {rho:.2f}; {w2:.0%} within a factor of 2; "
                     f"median ratio {med:.2f}; TRY median inside atlas range {inside:.0%} |")
        report[c] = {"atlas": len(ours), "try": len(theirs), "both": len(both), "rho": rho,
                     "within2": w2, "median_ratio": med, "try_median_in_atlas_range": inside}
    for c in dict.fromkeys(CAT.values()):
        ours = {sp: v for (cc, sp), v in acat.items() if cc == c}
        theirs = {sp: v for (cc, sp), v in tcat.items() if cc == c}
        both = [s for s in ours if s in theirs]
        agree = sum(bool(ours[s] & theirs[s]) for s in both)
        conflict = Counter((tuple(sorted(ours[s])), tuple(sorted(theirs[s]))) for s in both
                           if not ours[s] & theirs[s])
        share = agree / len(both) if both else float("nan")
        lines.append(f"| {c} | {len(ours):,} | {len(theirs):,} | {len(both):,} | "
                     f"{len(set(ours) - set(theirs)):,} | {share:.0%} agree |")
        report[c] = {"atlas": len(ours), "try": len(theirs), "both": len(both), "agree": share,
                     "top_conflicts": [[list(a), list(b), n] for (a, b), n in conflict.most_common(5)]}
    (out / f"comparison-{tag}.md").write_text("\n".join(lines) + "\n")
    (out / f"comparison-{tag}.json").write_text(json.dumps(report, indent=1))
    with gzip.open(out / f"pairs-{tag}.json.gz", "wt") as f:
        json.dump(pairs, f)
    print("\n".join(lines))
    for c in dict.fromkeys(CAT.values()):
        print(c, report[c]["top_conflicts"][:3])


if __name__ == "__main__":
    main(*sys.argv[1:6])
