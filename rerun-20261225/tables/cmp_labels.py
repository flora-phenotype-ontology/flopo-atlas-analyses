"""Old against new labels: per trait, species gained, lost, changed. cmp_labels.py OLD NEW"""
import csv, sys, collections
def load(p): return {(r['taxon'], r['trait']): r['allowed'] for r in csv.DictReader(open(p), delimiter='\t')}
a, b = load(sys.argv[1]), load(sys.argv[2]); c = collections.defaultdict(collections.Counter)
for k in a.keys() | b.keys():
    c[k[1]]['same' if a.get(k) == b.get(k) else 'gained' if k not in a else 'lost' if k not in b else 'changed'] += 1
print('trait\tsame\tchanged\tgained\tlost')
for t, x in sorted(c.items(), key=lambda i: -(i[1]['changed'] + i[1]['gained'] + i[1]['lost']) / sum(i[1].values())):
    print(t, x['same'], x['changed'], x['gained'], x['lost'], sep='\t')
s = sum(c.values(), collections.Counter()); print('ALL', s['same'], s['changed'], s['gained'], s['lost'], sep='\t')
