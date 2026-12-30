"""Runs the dependent analyses in order, at most N at a time. One line per step in log/dag.tsv; a failed step stops only its dependants.
usage: dag.py N [step prefix ...]"""
import os, subprocess, sys, time
W = '/mnt/data2/leechuck/paper-g'; A = '/mnt/data1/leechuck/paper-g/atlas'; R = '/mnt/data2/leechuck/flopoontology'; N = int(sys.argv[1]); want = sys.argv[2:]
PY = os.path.expanduser('~/tmp/paper-d/flowering/venv/bin/python'); S = {}
def add(tag, cwd, cmd, *deps): S[tag] = (cwd, cmd, deps)
def chain(name, cwd, scripts, first=()):
    prev = tuple(first)
    for s in scripts:
        t = f"{name}/{s.split('.')[0].split()[0]}" + ('_r' if 'state_r' in s else ''); env = 'FORM_STATE=state_r ' if s.endswith(' state_r') else ''; s = s.replace(' state_r', '')
        add(t, cwd, f"{env}{'Rscript' if s.endswith('.R') else '$PY'} {s}", *prev); prev = (t,)
    return prev
add('atlas/02', A, '$PY 02_slim.py ../tsv/traits-all.tsv.gz slim/all.parquet'); add('atlas/04', A, '$PY 04_traits.py', 'atlas/02')
for k in ('06_ranges', '07_crossflora', '08_disagree'): add('atlas/' + k[:2], A, f'$PY {k}.py', 'atlas/04')
add('atlas/12', A, '$PY 12_cross_mark.py', 'atlas/07'); add('atlas/09', A, '$PY 09_coverage.py', 'atlas/04'); add('atlas/10', A, '$PY 10_ontology.py', 'atlas/02')
add('atlas/13', A, '$PY 13_figure.py', 'atlas/06', 'atlas/07', 'atlas/08', 'atlas/09', 'atlas/12')
add('labels', R, 'ATLAS_TSV=/mnt/data1/leechuck/paper-g/tsv LABELS_SCRATCH=/mnt/data1/leechuck/paper-g/labels-scratch ~/.cache/flopo-venv/bin/python /mnt/data1/leechuck/paper-g/labels_v6_run.py /mnt/data1/leechuck/paper-g/repo/local-corpora/trait-vision')
add('macro/01_build', W + '/e/macro', '$PY 01_build.py', 'labels')
for s in ('02_patterns', '03_coverage', '04_shrinkage', '05_spectrum', '07_weight_sensitivity'): add('macro/' + s, W + '/e/macro', f'$PY {s}.py', 'macro/01_build')
add('macro/06_figure', W + '/e/macro', '$PY 06_figure.py', 'macro/02_patterns', 'macro/03_coverage')
v = ('labels',); v = chain('vision', W + '/e/vision', ['01_build.py', '02_species.py'], v)
for s in ('03_sanity', '04_where', '05_factors', '06_bias', '07_calib', '08_photo_sheet', '09_gate'): add('vision/' + s, W + '/e/vision', f'$PY {s}.py', *v)
for s in ('10_fig', '11_note_tables'): add('vision/' + s, W + '/e/vision', f'$PY {s}.py', 'vision/04_where', 'vision/06_bias', 'vision/07_calib')
f = chain('fruit', W + '/e/fruit', ['07_traits.py', '09_who.py', '10_figure.py'], ('labels',))
y = chain('synd', W + '/f/syndromes', ['01_build.py'], ('labels', 'macro/01_build')); sy = W + '/f/syndromes'
for s in ('03_island', '04_herbivores', '06_colour', '06d_pairs_posthoc', '07_island_checks', '07b_contisl_flora', '08_herb_extra', '10_herb_checks', '11_herb_refit', '12_herb_r4', '06c_perm'): add('synd/' + s, sy, f'$PY {s}.py', 'synd/01_build')
add('synd/04c_perm', sy, '$PY 04c_perm.py', 'synd/04_herbivores'); add('synd/09_figure', sy, '$PY 09_figure.py', *['synd/' + s for s in ('04_herbivores', '08_herb_extra', '10_herb_checks', '11_herb_refit')])
m = W + '/f/morphospace'; add('morph/01', m, '$PY 01_build.py', 'labels'); add('morph/01b', m, '$PY 01b_random_state.py', 'morph/01'); add('morph/02', m, '$PY 02_axes.py', 'morph/01b'); add('morph/02b', m, '$PY 02b_axes_calib.py', 'morph/02')
for s in ('03_pairs', '04_combos', '05_saturation', '06_packing', '07_convergence', '06b_distance', '06c_within', '10_family_matched'):
    add('morph/' + s, m, f'$PY {s}.py', 'morph/01b')
    if s in ('04_combos', '05_saturation', '06_packing', '07_convergence'): add(f'morph/{s}_r', m, f'FORM_STATE=state_r $PY {s}.py', 'morph/01b')
add('morph/03b', m, '$PY 03b_forbidden.py', 'morph/03_pairs'); add('morph/08', m, '$PY 08_calib.py', 'morph/03_pairs'); add('morph/08b', m, '$PY 08b_combos_match.py', 'morph/08')
add('morph/09', m, '$PY 09_figure.py', 'morph/08b', 'morph/06_packing', 'morph/07_convergence')
c = chain('leaf', W + '/f/leafclimate', ['02_species.py', '03_feasibility.py', '04_country_P.py'], ('macro/01_build',)); lf = W + '/f/leafclimate'
for s in ('05_regional', '07_composition', '08_traits', '10_checks', '12_benchmark', '14_south_units', '16_south_landmass', '17_dependence', '18_dependence_reference'): add('leaf/' + s, lf, f'$PY {s}.py', *c)
add('leaf/06_species', lf, '$PY 06_species.py', *c); add('leaf/11_composition2', lf, '$PY 11_composition2.py', 'leaf/07_composition'); add('leaf/09_phylo', lf, 'Rscript 09_phylo.R', 'leaf/06_species'); add('leaf/15', lf, '$PY 15_weights_sharing.py', 'leaf/14_south_units')
add('leaf/13', lf, '$PY 13_figure.py', 'leaf/10_checks', 'leaf/05_regional', 'leaf/11_composition2')
t = W + '/f/traitsens'; H = ' data/herb_species.tsv data/traits_herb.tsv'
add('tsens/01', t, '$PY 01_traits.py', 'atlas/02', 'labels'); add('tsens/01h', t, '$PY 01_traits.py' + H, 'atlas/02', 'labels'); add('tsens/02', t, '$PY 02_coverage.py', 'tsens/01')
for s in ('03_main', '04_winter', '05_pairs', '07_followup'): add('tsens/' + s, t, f'$PY {s}.py', 'tsens/01', 'tsens/01h')
for s in ('06_herb', '07b_followup_sheets'): add('tsens/' + s, t, f'$PY {s}.py', 'tsens/01', 'tsens/01h')
add('tsens/08', t, '$PY 08_figure.py', 'tsens/03_main', 'tsens/05_pairs', 'tsens/06_herb', 'tsens/07_followup', 'tsens/07b_followup_sheets')
k = W + '/f/climlink'; add('clim/b1', k, '$PY b1_build.py', 'atlas/02'); add('clim/b2', k, '$PY b2_units.py', 'clim/b1', 'tsens/01', 'tsens/01h', 'macro/01_build')
V = ['photo_onset', 'photo_onset_family', 'photo_onset_NAm', 'photo_onset_Eur', 'photo_end', 'photo_median', 'photo_winter', 'photo_rain_dry', 'sheet_day', 'sheet_day_family']
for x in V: add('clim/s1_' + x, k, f'$PY -u orix/s1_scan.py data out {x}', 'clim/b2')
for q in range(1, 11): add(f'clim/pl{q}', k, f'PSEED={q} $PY -u orix/s1_scan.py data out photo_placebo', 'clim/b2')
add('clim/s2', k, '$PY -u orix/s2_climate.py data out', 'clim/b2'); add('clim/s3', k, '$PY s3_summary.py', 'clim/s2', *['clim/s1_' + x for x in V], *[f'clim/pl{q}' for q in range(1, 11)])
o = W + '/f/sort'; add('sort/a2', o, '$PY a2_index.py', 'clim/s2'); add('sort/a3', o, '$PY a3_fit.py', 'sort/a2'); add('sort/b1', o, '$PY b1_species.py', 'sort/a2'); add('sort/a4', o, '$PY a4_classes.py', 'sort/a3')
add('sort/c1', o, '$PY c1_edge.py', 'sort/b1'); add('sort/c1scan', o, '$PY c1_edge.py scan', 'sort/c1')
for s in ('c2_robust', 'c3_species', 'c5_leaf', 'f1_form', 'g1_timing'): add('sort/' + s[:2], o, f'$PY {s}.py', 'sort/b1')
add('sort/c4', o, '$PY c4_perm.py', 'sort/c3'); add('sort/zc4b', o, '$PY c4b_adaptive.py', 'sort/c4'); add('sort/d1', o, '$PY d1_trend.py', 'sort/a3'); add('sort/c6', o, '$PY c6_trend.py', 'sort/c5', 'sort/c1'); add('sort/h1', o, '$PY h1_trend_form.py', 'sort/a3', 'sort/b1')
rs = W + '/resource'; X = '/mnt/data2/leechuck/paper-g/Eroot'
add('res/height', rs, f'$PY height.py {X}', 'macro/01_build', 'atlas/02', 'macro/02_patterns', 'macro/03_coverage', 'macro/07_weight_sensitivity')
add('res/vision', rs, f'$PY vision.py {X} /mnt/data1/leechuck/paper-g/repo/local-corpora/trait-vision', 'vision/02_species', 'vision/06_bias', 'vision/07_calib')
add('res/ontology', rs, f'$PY ontology.py {X}', 'atlas/08', 'atlas/07')
if __name__ == '__main__':
    bad = [(t, d) for t, (_, _, ds) in S.items() for d in ds if d not in S]; assert not bad, bad
    if want == ['list']: print(len(S)); sys.exit()
    todo = {t for t in S if not want or any(t.startswith(p) for p in want)}; done, fail, run = {t for t in S if t not in todo}, set(), {}
    log = open(W + '/log/dag.tsv', 'a')
    while todo or run:
        for t in [t for t in todo if any(d in fail for d in S[t][2])]: todo.discard(t); fail.add(t); print(t, 'skipped', file=log, sep='\t', flush=True)
        free = 1e9
        for t in list(S):
            if t in todo and len(run) < N and all(d in done for d in S[t][2]):
                m = {l.split(':')[0]: int(l.split()[1]) for l in open('/proc/meminfo')}
                if run and (m['CommitLimit'] - m['Committed_AS'] < 14e6 or m['MemAvailable'] < 25e6): break
                cwd, cmd, _ = S[t]; os.makedirs(cwd + '/tmp', exist_ok=True); env = dict(os.environ, PY=PY, PYTHONDONTWRITEBYTECODE='1', OPENBLAS_NUM_THREADS='4', OMP_NUM_THREADS='4', MKL_NUM_THREADS='4', ARROW_IO_THREADS='2', TMPDIR=cwd + '/tmp', MPLCONFIGDIR=cwd + '/tmp')
                run[t] = (subprocess.Popen(['bash', '-c', cmd], cwd=cwd, env=env, stdout=open(f"{W}/log/{t.replace('/', '-')}.log", 'w'), stderr=subprocess.STDOUT), time.time()); todo.discard(t)
        for t, (p, s) in list(run.items()):
            if p.poll() is not None: del run[t]; (done if p.returncode == 0 else fail).add(t); print(t, p.returncode, f'{time.time() - s:.0f}s', file=log, sep='\t', flush=True)
        time.sleep(1)
    print('done', len(done), 'failed or skipped', sorted(fail), file=log, flush=True); print('failed or skipped', sorted(fail))
