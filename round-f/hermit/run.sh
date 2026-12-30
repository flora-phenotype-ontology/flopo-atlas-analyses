#!/bin/bash
# HermiT consistency of every taxon of every flora with annotated statements; reports only, nothing is marked
cd /mnt/data2/leechuck/flopoontology
export PATH=$HOME/.cache/flopo-venv/bin:$PATH
O=/mnt/data1/leechuck/paper-f/hermit
for f in local-corpora/*/derived/*-annotated.jsonl; do
  s=$(basename "$f" -annotated.jsonl); d=$(basename "$(dirname "$(dirname "$f")")")
  [ "$s" = "$d" ] || continue
  [ -s "$O/$s/done" ] && continue
  mkdir -p "$O/$s"
  /usr/bin/time -f "%e s" python -m flopo2.verify.annotation_class_check "$s" --complete --annotated "$f" --derived "$O/$s" > "$O/$s/result.json" 2> "$O/$s/log.txt" && echo ok > "$O/$s/done"
  echo "$s $(tail -c 300 "$O/$s/result.json")"
done
echo ALLDONE
