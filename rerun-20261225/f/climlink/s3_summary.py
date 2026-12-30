#!/usr/bin/env python
"""Applies the decision rules of hypotheses.md to the ORIX outputs in out/. -> out/summary.txt, out/s1_table.tsv"""
import glob, numpy as np, pandas as pd
from scipy import stats
pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 46); pd.set_option('display.max_rows', 200)
def bh(p):
    p = np.asarray(p, float); o = np.argsort(p); q = np.empty(len(p)); c = p[o] * len(p) / np.arange(1, len(p) + 1); q[o] = np.minimum.accumulate(c[::-1])[::-1]; return np.minimum(q, 1)
L = lambda v: pd.read_csv(f'out/scan_{v}.tsv', sep='\t')
out = []; P = lambda *a: (print(*a), out.append(' '.join(str(x) for x in a)))
m = L('photo_onset'); m['q'] = np.nan
for kind in ('flopo', 'label', 'pred'): i = m.kind == kind; m.loc[i, 'q'] = bh(m.p[i])
key = ['kind', 'cls']
for v, tag in (('photo_onset_family', 'fam'), ('photo_onset_NAm', 'nam'), ('photo_onset_Eur', 'eur'), ('sheet_day', 'sheet'), ('sheet_day_family', 'sheetfam'), ('photo_end', 'end'), ('photo_median', 'med')):
    r = L(v)[key + ['est', 'se', 'p']].rename(columns={'est': 'est_' + tag, 'se': 'se_' + tag, 'p': 'p_' + tag}); m = m.merge(r, on=key, how='left')
same = lambda t: (np.sign(m['est_' + t]) == np.sign(m.est))
m['discovery'] = m.q < 0.05
m['confirmed'] = m.discovery & same('fam') & (m.p_fam < 0.05) & ((same('sheet') & (m.p_sheet < 0.05)) | (same('nam') & same('eur') & (m.p_nam < 0.1) & (m.p_eur < 0.1)))
m.to_csv('out/s1_table.tsv', sep='\t', index=False, float_format='%.5g')
P('== S1 onset scan, photographs 30-65 N: units', m.units.iloc[0], 'species', m.species.iloc[0])
for kind in ('flopo', 'label', 'pred'):
    k = m[m.kind == kind]; P(f'{kind}: classes scanned {len(k)}; discoveries (BH 5%) {int(k.discovery.sum())}; confirmed {int(k.confirmed.sum())}; p<0.05 {int((k.p < .05).sum())} (expected {0.05 * len(k):.0f}); median se {k.se.median():.2f}; share of classes with se<0.25: {(k.se < .25).mean():.2f}')
pl = [pd.read_csv(f, sep='\t') for f in sorted(glob.glob('out/scan_photo_placebo_*.tsv'))]
if pl:
    d = [int((bh(x.p[x.kind == 'flopo']) < 0.05).sum()) for x in pl]; n05 = [int((x.p[x.kind == 'flopo'] < .05).sum()) for x in pl]
    P('placebo (temperature shuffled among years), FLOPO classes: discoveries per draw', d, '; p<0.05 per draw', n05)
cols = ['kind', 'cls', 'label', 'n_has', 'n_ref', 'est', 'se', 'q', 'est_fam', 'p_fam', 'est_nam', 'est_eur', 'est_sheet', 'p_sheet', 'confirmed']
P('-- discoveries'); P(m[m.discovery].sort_values('p')[cols].round(3).to_string())
P('-- confirmed'); P(m[m.confirmed].sort_values('p')[cols].round(3).to_string())
# independence of the discoveries: how many distinct species sets
# bounded null: classes whose 95% interval lies within +-1 day per degree
k = m[m.kind == 'flopo']; P('FLOPO classes with the whole 95% interval inside +-1 day per degree:', int(((k.est - 1.96 * k.se > -1) & (k.est + 1.96 * k.se < 1)).sum()), 'of', len(k), '; inside +-0.5:', int(((k.est - 1.96 * k.se > -.5) & (k.est + 1.96 * k.se < .5)).sum()))
for v in ('photo_end', 'photo_median', 'photo_winter', 'photo_rain_dry', 'sheet_day'):
    r = L(v); 
    for kind in ('flopo', 'label'):
        x = r[r.kind == kind].copy(); x['q'] = bh(x.p); P(f'== {v} {kind}: classes {len(x)}, units {x.units.iloc[0]}, species {x.species.iloc[0]}; discoveries {int((x.q < .05).sum())}; p<0.05 {int((x.p < .05).sum())} (expected {0.05 * len(x):.0f})')
        if (x.q < .05).any(): P(x[x.q < .05].sort_values('p').head(25)[['cls', 'label', 'n_has', 'n_ref', 'est', 'se', 'q']].round(3).to_string())
# agreement photographs / sheets across classes
k = m[(m.kind == 'flopo') & m.est_sheet.notna()]; w = 1 / (k.se ** 2 + k.se_sheet ** 2)
P('== photographs against sheets over', len(k), 'FLOPO classes: correlation of contrasts', round(np.corrcoef(k.est, k.est_sheet)[0, 1], 3), '; among classes with p<0.05 in photographs: same sign on sheets', round((np.sign(k.est) == np.sign(k.est_sheet))[k.p < .05].mean(), 3), 'of', int((k.p < .05).sum()))
# S2: predictions against flora labels
a = m[m.kind == 'label'][['cls', 'est', 'se', 'n_has']].merge(m[m.kind == 'pred'][['cls', 'est', 'se', 'n_has']], on='cls', suffixes=('_label', '_pred'))
if len(a) > 3:
    r = np.corrcoef(a.est_label, a.est_pred)[0, 1]; rng = np.random.default_rng(1); bs = [np.corrcoef(a.est_label.values[i], a.est_pred.values[i])[0, 1] for i in (rng.integers(0, len(a), len(a)) for _ in range(2000))]
    rel = 1 - (a.se_label ** 2).mean() / a.est_label.var()
    P(f'== S2 trait values with both a flora-label and a predicted contrast: {len(a)}; correlation {r:.2f} ({np.percentile(bs, 2.5):.2f} to {np.percentile(bs, 97.5):.2f}); slope pred on label {np.polyfit(a.est_label, a.est_pred, 1)[0]:.2f}; share of the variance of label contrasts that is signal {rel:.2f}')
    P(a.round(2).to_string())
# S3
c = pd.read_csv('out/climate_scan.tsv', sep='\t')
for v, nm in (('T', 'temperature'), ('P', 'rainfall')):
    c['q' + v] = bh(c['p' + v]); c['conf' + v] = (c['q' + v] < .05) & (np.sign(c[f'b{v}_new']) == np.sign(c['b' + v])) & (np.sign(c[f'b{v}_old']) == np.sign(c['b' + v])) & (c[f'p{v}_new'] < .05) & (c[f'p{v}_old'] < .05)
    P(f'== S3 {nm}: classes {len(c)}; discoveries {int((c["q" + v] < .05).sum())}; confirmed in both the Old and the New World {int(c["conf" + v].sum())}; tested in both {int(c[f"b{v}_new"].notna().sum())}')
    t = c[c['conf' + v]].assign(z=lambda d: d['b' + v] / d['se' + v]); t['rel'] = t['b' + v] / (t.share * (1 - t.share)).clip(lower=1e-6)
    P(t.reindex(t.z.abs().sort_values(ascending=False).index).head(40)[['cls', 'label', 'n_has', 'share', 'b' + v, 'se' + v, f'b{v}_new', f'b{v}_old']].round(4).to_string())
pc = c[c.label.fillna('').str.contains(r'spin|thorn|prickl|succulent|fleshy|margin entire|leaf margin|annual|evergreen|deciduous', regex=True)]
P('-- positive controls and related classes'); P(pc.sort_values('n_has', ascending=False).head(40)[['cls', 'label', 'n_has', 'share', 'bT', 'seT', 'qT', 'bP', 'seP', 'qP', 'confT', 'confP']].round(4).to_string())
lp = pd.read_csv('out/climate_labels_pred.tsv', sep='\t')
for v in ('T', 'P'): P(f'S3 labels against predictions ({len(lp)} trait values), {v}: correlation {np.corrcoef(lp[f"b{v}_label"], lp[f"b{v}_pred"])[0, 1]:.2f}, slope {np.polyfit(lp[f"b{v}_label"], lp[f"b{v}_pred"], 1)[0]:.2f}, same sign {(np.sign(lp[f"b{v}_label"]) == np.sign(lp[f"b{v}_pred"])).mean():.2f}')
f = pd.read_csv('out/fti_tests.tsv', sep='\t'); P('== S4'); P(f.drop(columns=['alphas'], errors='ignore').round(4).to_string())
open('out/summary.txt', 'w').write('\n'.join(out))
