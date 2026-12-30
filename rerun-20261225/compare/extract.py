import gzip, csv, sys
src = "/mnt/data1/leechuck/paper-g/tsv/traits-all.tsv.gz"
keep = ["source","taxon_name","family","ipni_id","status","negated","entity_id","entity_label","quality_id","quality_label","value_operator","attribute_id","attribute_label","low","high","unit_id","unit_symbol","min_extreme","max_extreme","stage_label","scope_label"]
csv.field_size_limit(10**9)
with gzip.open(src, "rt", encoding="utf-8", newline="") as f, gzip.open("atlas-slim.tsv.gz", "wt", encoding="utf-8", newline="") as o:
    r = csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
    w = csv.writer(o, delimiter="\t", quoting=csv.QUOTE_NONE, escapechar="\\", lineterminator="\n")
    w.writerow(keep); n = 0
    for row in r:
        if row["status"] == "blocked": continue
        w.writerow([(row.get(k) or "").replace("\t", " ") for k in keep]); n += 1
print("rows", n)
