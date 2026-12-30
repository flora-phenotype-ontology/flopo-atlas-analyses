"""Organ of each trait from the Plant Ontology (is_a and part_of ancestors of the bearer), quality type from the atlas group. -> data/trait_organ.tsv"""
import numpy as np, pandas as pd, re, collections
from lib import W
par = collections.defaultdict(set); name = {}; cur = None
for line in open('/mnt/data2/leechuck/flopoontology/ont/plant_ontology.obo', encoding='utf-8'):
    line = line.rstrip('\n')
    if line.startswith('id: '): cur = line[4:]
    elif line.startswith('name: ') and cur: name[cur] = line[6:]
    elif line.startswith('is_a: ') and cur: par[cur].add(line[6:].split(' ')[0])
    elif line.startswith('relationship: part_of ') and cur: par[cur].add(line.split(' ')[2])
    elif line.startswith('[Typedef]'): cur = None
def anc(c, seen=None):
    seen = seen or set()
    for p in par.get(c, ()):
        if p not in seen: seen.add(p); anc(p, seen)
    return seen
# first match in this order wins (most specific first)
ORG = [('gynoecium', ['PO:0009062', 'PO:0009030']), ('androecium', ['PO:0009061', 'PO:0009029']), ('corolla', ['PO:0009059', 'PO:0009032']), ('calyx', ['PO:0009060', 'PO:0009031']),
       ('seed', ['PO:0009010']), ('fruit', ['PO:0009001']), ('flower', ['PO:0009046', 'PO:0009058', 'PO:0009033']), ('inflorescence', ['PO:0009049']),
       ('leaf', ['PO:0025034']), ('root', ['PO:0009005', 'PO:0025025']), ('stem', ['PO:0009047', 'PO:0025029']), ('whole plant', ['PO:0000003'])]
OVER = {'pedicel': ('inflorescence', 'manual'), 'bracteole': ('inflorescence', 'manual'), 'lenticel': ('stem', 'manual'), 'plant spore': ('other', 'manual'), 'spore capsule operculum': ('other', 'manual'), 'non-vascular leaf': ('other', 'manual')}
for o, ids in ORG: print(o, [name.get(i) for i in ids])
T = pd.read_csv(W + 'data/traits.tsv', sep='\t', index_col=0); rows = {}
LAB = [('gynoecium', r'ovary|style|stigma|carpel|ovule|pistil|gynoec|placenta'), ('androecium', r'stamen|anther|filament|pollen|androec|staminode'), ('corolla', r'petal|corolla'), ('calyx', r'sepal|calyx'),
       ('seed', r'seed|aril'), ('fruit', r'fruit|capsule|berry|drupe|achene|pod|legume|nut|pericarp|follicle|samara|silique|caryopsis|pappus'), ('flower', r'flower|tepal|perianth|floral|pedicel|corona|hypanthium|receptacle|nectar|labellum|floret|lemma|palea|glume|lodicule'),
       ('inflorescence', r'inflorescence|peduncle|bract|raceme|panicle|cyme|umbel|spike|capitulum|involucr|phyllar|rachis|scape|spathe|cyathium|awn|rachilla'),
       ('leaf', r'leaf|leaflet|petiol|stipul|lamina|pinna|midrib|vein|frond|sheath|ligule|phyllode|tendril|cotyledon'), ('root', r'root|rhizome|tuber|bulb|corm|stolon'), ('stem', r'stem|branch|bark|trunk|twig|shoot|culm|node|spine|thorn|bud|wood|prickle|caudex'), ('whole plant', r'whole plant|plant')]
for e, lab in T[['entity_id', 'entity']].drop_duplicates().values:
    a = anc(e) | {e}; o = next((o for o, ids in ORG if a & set(ids)), None); how = 'PO'
    if o is None: o = next((o for o, rx in LAB if re.search(rx, str(lab))), 'other'); how = 'label'
    o, how = OVER.get(lab, (o, how))
    rows[e] = (o, how, lab)
E_ = pd.DataFrame.from_dict(rows, orient='index', columns=['organ', 'how', 'entity']); print(E_.groupby(['organ', 'how']).size().unstack(fill_value=0)); print(E_[E_.how == 'label'].sort_values('organ').to_string())
T['organ'] = T.entity_id.map(E_.organ); T['organ_how'] = T.entity_id.map(E_.how)
QT = {'trait-shape': 'shape', 'trait-surface': 'surface', 'trait-colour': 'colour', 'trait-position': 'position', 'trait-structure': 'structure', 'trait-size': 'size word', 'trait-other': 'other',
      'trait-presence': 'presence/type', 'trait-habit': 'habit', 'trait-scent': 'other', 'size': 'size', 'count': 'count'}
T['qtype'] = T.kind.map(QT); T['repro'] = T.organ.isin(['gynoecium', 'androecium', 'corolla', 'calyx', 'seed', 'fruit', 'flower', 'inflorescence']).astype(float)
T.loc[T.organ == 'other', 'repro'] = np.nan
T.to_csv(W + 'data/trait_organ.tsv', sep='\t'); print(pd.crosstab(T.organ, T.qtype).to_string())
for o, d in E_.groupby('organ'): print(o, '|', '; '.join(sorted(set(map(str, d.entity)))[:60]))
