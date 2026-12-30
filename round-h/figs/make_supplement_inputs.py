"""Write suppl-table-s1-sources.tex (sources with counts of the release) and suppl-prompt.txt (the transcription prompt).
Run from the repository root: python paper/flopovision/make_supplement_inputs.py RELEASE_DIR"""
import json, sys, pathlib
sys.path.insert(0, '.')
from flopo2.ingest.external import FLORA_SOURCES
from flopo2.ingest import flora_llm
rel = pathlib.Path(sys.argv[1]); s = json.load(open(rel / 'web' / 'summary.json')); out = pathlib.Path(__file__).parent
extra = {'ncvc': ('Plants of Saudi Arabia, National Center for Vegetation Cover field guide', 'en'), 'collenette': ('Collenette S, An illustrated guide to the flowers of Saudi Arabia', 'en')}
esc = lambda t: t.replace('&', r'\&').replace('%', r'\%').replace('_', r'\_').replace('#', r'\#')
rows = []
for k, v in s.items():
    if not isinstance(v, dict) or 'assertions' not in v: continue
    title, lang = (FLORA_SOURCES[k]['title'], FLORA_SOURCES[k]['language']) if k in FLORA_SOURCES else extra.get(k, (k, ''))
    rows.append((v['assertions'], f"{esc(title)} & {lang} & {v.get('phenotype_rows', 0):,} & {v['assertions']:,} & {v.get('pending', 0):,} \\\\"))
rows.sort(reverse=True)
(out / 'suppl-table-s1-sources.tex').write_text('\n'.join(r for _, r in rows) + '\n'); print(len(rows), 'sources', sum(a for a, _ in rows), 'annotations')
(out / 'suppl-prompt.txt').write_text(flora_llm.INSTRUCTIONS_EN)
