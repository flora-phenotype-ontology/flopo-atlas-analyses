# Rerun of the paper analyses on release 20261225-1900 (FLOPO 2026-12-24), against the earlier results

One file per analysis (`cmp.py` output): for each result table, how many numbers moved, how many by more than 5%, and every
interval that changed its side of zero. Old results: `/mnt/data1/leechuck/paper-e|f/<name>`. New results:
`/mnt/data2/leechuck/paper-g/e|f/<name>`, `/mnt/data1/leechuck/paper-g/atlas`, `/mnt/data2/leechuck/paper-g/resource/results`.
"0 moved" next to "paired 0 of N" means the table holds text cells and was not compared: read both files.

## What holds
- Climate, warm years (`sort`): home range alone 0.0048 -> 0.0048 (z by block 6.2); described form alone -0.0004 -> -0.0005 (z -0.9 -> -1.2).
  With both in the model form is -0.0011 (z -2.5; was -0.0009, z -2.1). Trend and year-to-year parts keep sign and significance.
- Scan of flowering response (`climlink`): FLOPO classes scanned 1,397 -> 1,390, discoveries 0 -> 0. Among predicted traits 1 -> 2 discoveries,
  confirmed 1 -> 1 (capsule).
- Height gradient and bias of databases (`macro`, `resource`): height numbers unchanged.
- Leaf margin (`leafclimate`): slopes, family shares and southern offsets within rounding. Phylogenetic regression, woody 0.092 -> 0.085,
  trees 0.141 -> 0.182, herbs -0.029 -> -0.029 per degree. Its input table had no script and was still the old one in the first rerun;
  `phylo_input.py` now makes it and reproduces the old table exactly from the old data.
- Hierarchy queries (`atlas/tables/onto_recall.tsv`, old -> new): leaf with hairs 53,250 -> 53,260 taxa; toothed margin 21,831 -> 22,021;
  pinnate leaf 6,174 -> 7,082 (imparipinnate and paripinnate have classes of their own now).

## Weaker than before: do not state as significant
- Rhizome among perennial herbs, stronger response of flowering (`traitsens` main, herb): five of the listed models now include zero.
- Annual against perennial herbs (`traitsens`): flora-label model M1 now includes zero (-0.003 to 1.21); the WCVP within-family model now excludes
  it by a hair (0.001 to 0.861). Borderline either way.
- Fewer spiny species on oceanic islands (`syndromes` island_checks): with rainfall and temperature in the model the estimate from flora statements (species with five or more vegetative statements) now includes zero.
- Hairy leaves at the warm edge (`sort`): Europe (e2), the narrower definition of the edge (R4) and the model with four classes (R8) now include zero.

## Not regenerated, on purpose
- Image models and every score of photographs or sheets: the models were trained on the annotations of the release of 2 December 2026.
  Say so in Methods. Label differences to the new release: 0.6% of species-trait pairs (posture +7% species, growth form +3%).
- `within`, `birds`, `insects`, `herb`, `community`: not part of this rerun. `insects` and `birds` use traits of the animals (LepTraits, AVONET),
  not plant traits of the floras, so the new annotations do not reach them. `herb/e6_bench.py` (accuracy of sheet heads) and
  `tropics/02b_species.py` read the old plant labels.
- macro, leafclimate, vision, traitsens and fruit read the local prediction table of 13 December (species without a flora value then).

## Herbivores and spines (`syndromes`), final 26 Dec 2026, 03:15
- Models, shuffle test and figure data are new (`04a_models.py` = 04_herbivores.py without its slow last part, started without its old output file;
  the script keeps models it finds there, so the first rerun had returned the old numbers).
- All species, flora statements, rainfall and temperature in the model: OR per SD of natural herbivore richness 0.784 to 0.999 (was 0.791 to 1.005).
  Shuffling herbivores among countries: p = 0.099 (was 0.119). Not distinguishable from chance, as before; the sign is still negative
  (fewer spiny species where there are more large herbivores).
- Woody species, legacy model: the current-richness term now excludes 1 (0.737 to 0.986), the lost-species term no longer does (0.709 to 1.002).
- Photograph-read and curated spines: shuffle test unchanged.

## Ratios
`ratios.txt` lists every ratio (OR, share ratio) whose interval changed its side of 1; the other files test only against 0.
Most are in `morphospace` (trait combinations, `combos*`, `calib_combos*`, `pack_ratio*`, `sat_new_forms*`): values within a few per cent of 1 that cross
it in both directions. Read that section before quoting a single trait set. `offseason`: climbers in the late season (1.000 to 1.080) now 0.988 to 1.066.

## Trait space (`morphospace` H4): conclusion unchanged
Species described after 1950, rate of new trait combinations against expectation within family and source, main coding / random-state coding:
4 traits 1.44 (1.07 to 2.21) / 0.85 (0.58 to 1.57); 6 traits 1.12 (0.97 to 1.34) / 0.98 (0.89 to 1.09); 8 traits 1.18 (1.08 to 1.28) / 1.00 (0.96 to 1.04).
The excess of the main coding is the artefact described in report.md; it does not appear under the random-state coding. Do not report it as a finding.

## State
All tables are final. `winners` posthoc (growth form) had been missed in the first pass and is rerun (2 of 260 numbers moved by more than 5%).
