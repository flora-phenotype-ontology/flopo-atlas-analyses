"""Compare FLOPO Trait Atlas coverage and values with GIFT (Global Inventory of Floras and Traits).

Inputs: atlas-slim.tsv.gz (extract.py, release 20261202-0900, blocked records left out) and
gift/*.json (fetch_gift.py, GIFT API, biasref=1, biasderiv=1). Species are matched on the
binomial (first two words of the name, lower case).
"""
import csv, gzip, json, math, re, statistics
from collections import defaultdict, Counter
from pathlib import Path

HERE = Path(__file__).parent
csv.field_size_limit(10**9)
TO = {"mm": 0.1, "cm": 1.0, "m": 100.0, "µm": 1e-4, "μm": 1e-4, "um": 1e-4}  # -> cm


def binomial(name):
    w = re.sub(r"[×x] ", "", (name or "").strip()).split()
    return f"{w[0]} {w[1]}".lower() if len(w) >= 2 and w[1][:1].islower() else None


LEAF = {"PO:0020039", "PO:0025034"}
NUMERIC = {  # concept: (entities, quality, gift max trait, gift min trait, gift unit in cm)
    "plant height": ({"PO:0000003", "PO:0009047"}, "PATO:0000119", "1.6.2", "1.6.1", 100.0),
    "leaf length": (LEAF, "PATO:0000122", "4.6.2", "4.6.1", 1.0),
    "leaf width": (LEAF, "PATO:0000921", "4.7.2", "4.7.1", 1.0),
    "seed length": ({"PO:0009010"}, "PATO:0000122", "3.10.2", "3.10.1", 0.1),
    "fruit length": ({"PO:0009001"}, "PATO:0000122", "3.13.2", "3.13.1", 1.0),
    "fruit width": ({"PO:0009001"}, "PATO:0000921", "3.14.2", "3.14.1", 1.0),
}
WHOLE = "PO:0000003"
CAT_RULES = {  # concept: (gift trait, {(entity or None, quality id): our value})
    "woodiness": ("1.1.1", {(WHOLE, "PATO:0002352"): "non-woody", (WHOLE, "FLOPO:0987001"): "woody",
                            (WHOLE, "FLOPO:0987002"): "woody", (WHOLE, "PATO:0002348"): "woody",
                            (WHOLE, "FLOPO:0991412"): "woody"}),
    "growth form": ("1.2.1", {(WHOLE, "PATO:0002352"): "herb", (WHOLE, "FLOPO:0987002"): "shrub",
                              (WHOLE, "FLOPO:0987001"): "tree"}),
    "life cycle": ("2.1.1", {(WHOLE, "PATO:0104360"): "annual", (WHOLE, "PATO:0104367"): "biennial",
                             (WHOLE, "PATO:0104361"): "perennial"}),
    "climber": ("1.4.1", {(WHOLE, "FLOPO:0991108"): "climber", (WHOLE, "FLOPO:0991412"): "climber",
                          (WHOLE, "FLOPO:0991411"): "climber"}),
    "epiphyte": ("1.3.1", {(WHOLE, "FLOPO:0991110"): "epiphyte", (WHOLE, "FLOPO:0991111"): "terrestrial"}),
    "sexual system": ("3.4.1", {(WHOLE, "FLOPO:0991072"): "dioecious", (WHOLE, "FLOPO:0991071"): "monoecious"}),
    "deciduousness": ("2.4.1", {(WHOLE, "PATO:0001731"): "deciduous", (WHOLE, "PATO:0001733"): "evergreen",
                                ("PO:0025034", "PATO:0001730"): "deciduous",
                                ("PO:0025034", "PATO:0001732"): "evergreen",
                                ("PO:0025034", "PATO:0001733"): "evergreen"}),
}
FRUIT_TYPES = {"PO:0030091": "capsule", "PO:0030108": "berry", "PO:0030103": "drupe", "PO:0030100": "legume"}
GIFT_MAP = {  # GIFT value -> our value space
    "climber": {"obligatory": "climber", "facultative": "climber", "self-supporting": "not climber"},
    "epiphyte": {"obligatory": "epiphyte", "facultative": "epiphyte", "terrestrial": "terrestrial"},
    "sexual system": {"dioecious": "dioecious", "monoecious": "monoecious", "bisexual": "bisexual"},
}


def atlas():
    num = defaultdict(lambda: [math.inf, 0.0])  # (concept, sp) -> [min, max] in cm
    cat = defaultdict(set)
    rows = Counter()
    with gzip.open(HERE / "atlas-slim.tsv.gz", "rt", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE, escapechar="\\"):
            if r["negated"] == "true":
                continue
            sp = binomial(r["taxon_name"])
            if not sp:
                continue
            e, qs = r["entity_id"], r["quality_id"].split("|")
            if r["low"]:
                f_ = TO.get(r["unit_symbol"])
                if f_ is None:
                    continue
                for c, (ents, q, *_rest) in NUMERIC.items():
                    if e in ents and q in qs:
                        lo = float(r["low"]) * f_
                        hi = float(r["high"] or r["low"]) * f_
                        if r["max_extreme"]:
                            hi = max(hi, float(r["max_extreme"]) * f_)
                        v = num[(c, sp)]
                        v[0], v[1] = min(v[0], lo), max(v[1], hi)
                        rows[c] += 1
                continue
            if len(qs) > 1:  # "A or B" records stay out of the categorical comparison
                continue
            for c, (_t, rules) in CAT_RULES.items():
                val = rules.get((e, qs[0]))
                if val:
                    cat[(c, sp)].add(val)
            if e in FRUIT_TYPES and qs[0] == "PATO:0000467":
                cat[("fruit type", sp)].add(FRUIT_TYPES[e])
    return num, cat, rows


def gift():
    names = {s["work_ID"]: binomial(s["work_species"]) for s in json.load(open(HERE / "gift/species.json"))}
    out = {}
    for f in (HERE / "gift").glob("trait-*.json"):
        t = f.stem[len("trait-"):]
        d = {}
        for row in json.load(open(f)):
            sp = names.get(row["work_ID"])
            if sp and row["trait_value"] not in (None, ""):
                d[sp] = row["trait_value"]
        out[t] = d
    return out


def try2012():
    out = defaultdict(dict)
    cols = {"growth form": "PlantGrowthForm", "woodiness": "Woodiness", "climber": "climber",
            "epiphyte": "Epiphyte", "deciduousness": "LeafPhenology"}
    with open(HERE / "try2012.tsv", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            sp = binomial(r["AccSpeciesName"])
            if not sp:
                continue
            for c, col in cols.items():
                v = (r.get(col) or "").strip()
                if not v:
                    continue
                vals = {p.strip() for p in v.split("/")}
                if c == "growth form":
                    vals = {"herb" if x == "graminoid" else x for x in vals} & {"herb", "shrub", "tree"}
                if c == "epiphyte":
                    vals = {"epiphyte"} if v.lower().startswith(("epiphyt", "yes")) else set()
                if vals:
                    out[c][sp] = vals
    return out


def spearman(x, y):
    def rank(v):
        order = sorted(range(len(v)), key=v.__getitem__)
        r = [0.0] * len(v)
        i = 0
        while i < len(v):
            j = i
            while j + 1 < len(v) and v[order[j + 1]] == v[order[i]]:
                j += 1
            for k in range(i, j + 1):
                r[order[k]] = (i + j) / 2
            i = j + 1
        return r
    rx, ry = rank(x), rank(y)
    return statistics.correlation(rx, ry)


def main():
    num, cat, rows = atlas()
    g = gift()
    gift_species = set(json_names for d in g.values() for json_names in d)
    atlas_species = {sp for (_c, sp) in list(num) + list(cat)}
    report = {"atlas_species_with_compared_traits": len(atlas_species),
              "gift_species_with_any_trait": len(gift_species)}
    lines = ["| Trait | Atlas species | GIFT species | Both | Atlas only | Agreement on shared species |",
             "|---|---|---|---|---|---|"]
    for c, (_e, _q, tmax, tmin, gunit) in NUMERIC.items():
        ours = {sp: v for (cc, sp), v in num.items() if cc == c and v[1] > 0}
        theirs = {}
        for sp, val in g.get(tmax, {}).items():
            try:
                theirs[sp] = float(val) * gunit
            except ValueError:
                pass
        both = sorted(set(ours) & set(theirs))
        x = [math.log10(ours[s][1]) for s in both if theirs[s] > 0]
        y = [math.log10(theirs[s]) for s in both if theirs[s] > 0]
        ratio = [10 ** (a - b) for a, b in zip(x, y)]
        within2 = sum(0.5 - 1e-9 <= r <= 2 + 1e-9 for r in ratio) / len(ratio) if ratio else float("nan")
        rho = spearman(x, y) if len(x) > 2 else float("nan")
        med = statistics.median(ratio) if ratio else float("nan")
        lines.append(f"| {c} (max) | {len(ours):,} | {len(theirs):,} | {len(both):,} | {len(set(ours) - set(theirs)):,} | "
                     f"Spearman {rho:.2f}; {within2:.0%} within a factor of 2; median ratio {med:.2f} |")
        report[c] = {"atlas": len(ours), "gift": len(theirs), "both": len(both), "rho": rho,
                     "within2": within2, "median_ratio": med}
    for c in list(CAT_RULES) + ["fruit type"]:
        tid = CAT_RULES[c][0] if c in CAT_RULES else "3.16.1"
        ours = {sp: v for (cc, sp), v in cat.items() if cc == c}
        theirs = {}
        for sp, val in g.get(tid, {}).items():
            vals = {GIFT_MAP.get(c, {}).get(p.strip(), p.strip()) for p in re.split(r"[/,;]", str(val))}
            if c == "fruit type":
                vals = {"berry" if v in ("baccate", "berry") else "legume" if v == "pod" else v for v in vals}
            theirs[sp] = vals
        both = [s for s in ours if s in theirs]
        if c == "climber":  # we only state climbing; GIFT "not climber" against ours is a disagreement
            agree = sum(bool(ours[s] & theirs[s]) for s in both)
        else:
            agree = sum(bool(ours[s] & theirs[s]) for s in both)
        conflict = Counter()
        for s in both:
            if not ours[s] & theirs[s]:
                conflict[(tuple(sorted(ours[s])), tuple(sorted(theirs[s])))] += 1
        share = agree / len(both) if both else float("nan")
        lines.append(f"| {c} | {len(ours):,} | {len(theirs):,} | {len(both):,} | {len(set(ours) - set(theirs)):,} | "
                     f"{share:.0%} agree |")
        report[c] = {"atlas": len(ours), "gift": len(theirs), "both": len(both), "agree": share,
                     "top_conflicts": [[list(a), list(b), n] for (a, b), n in conflict.most_common(5)]}
    t = try2012()
    lines += ["", "TRY categorical look-up table (2012 test release)", "",
              "| Trait | Atlas species | TRY species | Both | Atlas only | Agreement on shared species |",
              "|---|---|---|---|---|---|"]
    for c, theirs in t.items():
        ours = {sp: v for (cc, sp), v in cat.items() if cc == c}
        both = [s_ for s_ in ours if s_ in theirs]
        agree = sum(bool(ours[s_] & theirs[s_]) for s_ in both)
        share = agree / len(both) if both else float("nan")
        lines.append(f"| {c} | {len(ours):,} | {len(theirs):,} | {len(both):,} | {len(set(ours) - set(theirs)):,} | {share:.0%} agree |")
        report["try2012 " + c] = {"atlas": len(ours), "try": len(theirs), "both": len(both), "agree": share}
    (HERE / "comparison.md").write_text("\n".join(lines) + "\n")
    (HERE / "comparison.json").write_text(json.dumps(report, indent=1))
    print("\n".join(lines))
    print(json.dumps({k: v for k, v in report.items() if not isinstance(v, dict)}))
    for c in list(CAT_RULES) + ["fruit type"]:
        print(c, report[c]["top_conflicts"][:3])


if __name__ == "__main__":
    main()
