# Analyses of the FLOPO Trait Atlas paper

Scripts, run logs and small result tables behind the figures, the table and the Supplementary Notes of
"the FLOPO Trait Atlas" manuscript (plant traits extracted from floras with the Flora Phenotype Ontology, image models
trained on them, and the analyses of plant form, climate and flowering time).

The analyses were run on atlas release **20261225-2100** (doi:10.5281/zenodo.25644412) and FLOPO 2026-12-24.

Related repositories of the same organisation:

- [flopoontology](https://github.com/flora-phenotype-ontology/flopoontology): ontology, extraction pipeline, atlas build
- [FLOPOVision](https://github.com/flora-phenotype-ontology/FLOPOVision): the image models, training and inference
- [flopo-extract](https://github.com/flora-phenotype-ontology/flopo-extract), [flopo-model](https://github.com/flora-phenotype-ontology/flopo-model), [flopo-atlas](https://github.com/flora-phenotype-ontology/flopo-atlas)

## Layout

The work was done in rounds; each round is one folder, each analysis one subfolder with its scripts, a `report.md`
(question, data, method, results, controls) where one was written, `hypotheses.md` where the plan was written before the
results, and the small result tables (`out/`, `results/`, `tables/`).

| Folder | Content |
|---|---|
| `round-d` | further tests of climate and interactions |
| `round-e` | atlas checks, image models, global patterns, flowering, fruiting, insects, birds |
| `round-f` | leaf form, spines, form space, traits within species, scan over FLOPO classes |
| `round-h` | introduced plants; scripts of the main figures |
| `round-i`, `round-j` | form and what is known about a species; cultivated plants; human use |
| `rerun-20261225` | rerun of rounds D to F on the analysed release, with the comparison to the earlier results |

`rerun-20261225` holds the scripts as they ran on the analysed release (`dag.py` runs them in order of dependence;
`CHANGES/` lists what moved). Where a folder exists in a round and in the rerun, the numbers of the paper are those of
the rerun.

## From display item to folder

| Item | Folder |
|---|---|
| Table 1, Notes S2 to S4 | `rerun-20261225/compare`, `rerun-20261225/validate`, `rerun-20261225/atlas`, `round-e/atlas`; reasoner check in `round-f/hermit` |
| Fig. 1 | `round-h/figs/fig_overview.py` |
| Fig. 2, Notes S5 to S7, S10 | `rerun-20261225/e/vision` (calibration of the released file: `07b_calib_release.py`), `round-e/vision`, `round-h/figs/fig_vision.py` |
| Notes S8, S9, S19 | `round-e/herb` |
| Fig. 3, Note S16 | `round-h/intro` (figure: `new/fig_intro.py`) |
| Fig. 4, Note S16 (cultivated species, source floras held fixed, photograph index) | `round-j/garden` (figure: `i_fig.py`; `k_*.py`) |
| Note S11 | `rerun-20261225/e/macro`, `rerun-20261225/resource`, `round-i`, `round-j/people` |
| Note S13 | `rerun-20261225/f/leafclimate` |
| Notes S12, S14 | `rerun-20261225/f/syndromes` |
| Note S15 | `rerun-20261225/f/morphospace` |
| Note S17 | `round-f/within` |
| Fig. 5, Note S18 | `rerun-20261225/e/sens`, `round-e/figs/fig_flowering.py`, shared functions in `round-e/flowering-lib` |
| Note S20 | `rerun-20261225/f/winners`, `rerun-20261225/f/climlink` |
| Note S21 | `rerun-20261225/e/fruit` |
| Note S22 | `rerun-20261225/e/offseason` |
| Note S23 | `round-e/insects` |
| Note S24 | `round-e/birds` |
| Note S25 | `rerun-20261225/f/sort` |
| Note S26 | `round-d`, `rerun-20261225/d` |
| Note S27 | `rerun-20261225/f/traitsens`, `rerun-20261225/f/shrink`, `round-f/tropics`, `round-f/community` |

The tables of Supplementary Tables S1 and the transcription prompt are written by `round-h/figs/make_supplement_inputs.py`,
which runs inside the `flopoontology` repository. The notes inside the round folders carry the note numbers of earlier
drafts; the table above has the numbers of the manuscript.

## Inputs and paths

The scripts were run on one workstation and name their inputs by absolute path at the top of each file
(`/mnt/data1/leechuck/paper-e`, `/mnt/data1/leechuck/paper-f`, `/mnt/data2/leechuck/paper-g`, `~/tmp/paper-d` and the
like). To rerun a script, set these prefixes to the folder that holds the inputs named in its docstring or in the
`report.md` beside it. Working data are not in this repository:

- the atlas release (trait tables, predicted traits, ontology): https://flopo.phenomebrowser.net/downloads and the Zenodo
  record above; `rerun-20261225/tables/make_tsv2.py` builds the trait tables from the release's N-Quads
- iNaturalist observations and photographs, herbarium sheets through GBIF (download DOIs in the reports)
- WCVP, CRU TS 4.10, WorldClim, PHYLACINE, GloBI, USA-NPN, and the trait databases GIFT, TRY and AusTraits, each from
  its own provider under its own terms

Python 3 with numpy, pandas, scipy, statsmodels, scikit-learn, pyarrow and matplotlib; R with ape, phylolm and survival.

## Licence

BSD 3-clause for the code (`LICENSE`). Result tables are derived from the atlas release (CC0 for the annotations) and the
sources named above.
