# Agent `community`: does warming rearrange the flowering sequence of a flora? (20 Dec 2026)

Folder `/mnt/data1/leechuck/paper-f/community/`; `hypotheses.md` was saved 12:58, the first outcome script ran 13:00.

## Data and design
Units of round E (species x 2-degree cell x season year, seasonal species). North 30-65 N: 264,261 units, 5,484 species,
520 cells, 114 six-degree blocks; south 23-60 S: 23,951 units, 2,162 species. Onset and end = 10th and 90th
percentile of flowering photographs. Cell-year temperature T: mean of the units' own preseason anomalies ("community
preseason") and the January-June anomaly (July-December in the south). Earliness of a species in a cell = its mean onset
day in the other half of the years (odd/even). Intervals: clustered by 6-degree block x year. Placebo: temperature permuted
among the years of a cell. Observer controls: log photographs, observer timing of the cell, dates from 10 random photographs
per unit ("equal numbers"). Daily minimum temperature: NOAA CPC Global Unified Temperature, 0.5 degree,
2007-2025 (downloads.psl.noaa.gov/Datasets/cpc_global_temp, no login); frost day = share of the cell's pixels below 0 C.

## Verdicts

**H1. Early species advance more than late species of the same cell and year: REJECTED.**
Onset ~ species x cell and cell-year effects + T x earliness (per 30 days). January-June anomaly: -0.19 days per C per 30
days (-0.55 to 0.16; 260,723 units, 5,442 species; placebo -0.20 to 0.20). Community preseason: -0.74 (-1.12 to -0.36),
i.e. late species advanced slightly MORE (North America -0.76, Europe -0.80, equal numbers -0.62). South: +0.88 (-0.32 to
2.09) and +0.90 (0.36 to 1.44); the hemispheres disagree. On each species' own preseason, sensitivity did not vary with
earliness (0.01, -0.26 to 0.28). Balanced panel (species present in all of 2019-2025; 180 cells, 3,150 species): the
spread of onsets among species did not widen (SD -0.61 days per C, -1.11 to -0.11; January-June -0.03).

**Post hoc 1: the sequence stretches at the back; the response of the END of flowering changes sign along the season.
Robust in the north; not replicated in the south.**
- Cell-year design: T x earliness for season length +1.06 days per C per 30 days (0.76 to 1.36); equal numbers +1.01;
  North America +1.11, Europe +0.96; three periods +0.84, +0.75, +0.42; placebo -0.24 to 0.20.
- Balanced panel: the spread of end dates among species grew by 1.36 days per C (0.72 to 2.01), and the community season
  (onset of the earliest tenth of species to end of the latest tenth) by 2.4 days per C (0.6 to 4.2): front -3.5 days,
  back -1.1 (-2.4 to 0.1).
- By class of mean onset date (cross-fitted; each species on its own three-month windows; figure a, b): warmth in the
  three months before the mean end moved the end by -4.2 days per C (-4.7 to
  -3.6; 1,564 species) for species that start before April, -3.0, -2.7, -1.8 and -0.3 for April to July starters, and +0.8
  (0.0 to 1.7; 500 species) and +1.1 (0.1 to 2.0; 234 species) for species that start in August or later. With both windows
  one degree warmer, season length changed by -1.1 days (-2.3 to 0.0) before April, -0.5, 0.0, +0.6, +0.5, and +2.1 (1.0 to
  3.2) for August starters. Same gradient in North America (-3.8 ... +1.0) and Europe (-4.5 ... +0.5), in 2008-2021 and
  2022-2025, with observer timing (-3.5 ... +1.5), rain, classes by end date, and cell-year effects (-2.2 ... +0.9).
  Gradient 0.77 per 30 days (0.60 to 0.94); placebo -0.09 to 0.12. Lineage: with family-specific slopes absorbed (154
  families) 0.66 (0.47 to 0.85), with genus-specific slopes (1,433 genera) 0.32 (0.06 to 0.58); for season length 0.98,
  0.98 and 0.75 (0.43 to 1.07). The gradient holds among relatives.
- South: 0.42 (-0.02 to 0.85), and -0.04 (-0.51 to 0.44) with cell-year effects. Not replicated; 33 blocks.

**H2. Overlap between co-occurring species rises in warm years: SUPPORTED, small; weak at continent level.**
1,178,585 northern pairs (mean medians within 45 days; >= 5 shared years; at most 200 species per cell). Overlap of the
10-90% windows rose by 0.66 days per C (0.21 to 1.12) on a mean of 29.9 days; equal numbers 0.59 (0.19 to 0.99);
January-June anomaly 0.45 (0.14 to 0.76); placebo -0.25 to 0.24. The distance between medians did not change (0.09, -0.10
to 0.29): seasons lengthened, species did not converge. North America 0.27 (-0.29 to 0.83), Europe 0.71 (-0.04 to 1.46);
south -0.39 (-3.2 to 2.5). Sides with Austin 2024 against Park 2025 and Fisogni 2022, at about 2% per degree.
- **H2b (pollinators): no difference once season length is in the model (as predicted).** Pairs with many shared visitors
  (bees and hoverflies in GloBI, Jaccard >= 0.1; 323,730 pairs) gained 1.18 days per C against 0.08 for pairs with none
  (31,090 pairs); difference 0.57 (0.09 to 1.04) with cell-year effects. But sharing pairs flower longer (63 against 48
  days); with T x season length and T x date the difference was -0.04 (-0.40 to 0.31) (post hoc control); their medians moved
  apart by 0.21 days per C more (0.05 to 0.38), too little to matter.
- **H2c (congeners): weakly supported.** The spread of pair-level changes of the distance between medians (sampling
  variance subtracted) was 2.2 days per C (1.0 to 3.1; 5,103 congener pairs) against 3.4 (2.9 to 3.8; 583,532
  pairs of different families); intervals nearly touch. Mean distance of congeners did not grow (0.24, -0.07 to 0.54),
  so no moving apart as predicted by Park 2022; their overlap rose by 1.06 days per C (0.54 to 1.58).

**H3. The order of flowering is conserved: SUPPORTED by the pre-set margin, with a small real increase of reversals.**
Pairs whose onsets lie 5 to 30 days apart in the other half of the years (1,438,396 pair-halves): 9.7% are reversed in a
given year; a degree added 0.55 reversals per 100 pairs (0.34 to 0.76; placebo -0.14 to 0.12; North America 0.46,
Europe 0.74; January-June anomaly 0.23). South: 0.47 (-1.2 to 2.2). One degree reorders about one pair in
180.

**H4. A mid-season gap or second peak in warm years: REJECTED.**
Weekly share of photographs with flowers; 283 northern cells, 1,948 cell-years (>= 2,000 plant photographs, 2016-2025).
Dip index (middle third against early and late thirds): +0.3% per C of the middle period (-0.3 to 0.95); placebo -0.8
to 0.9; North America -0.5%, Europe +1.7%. Width of the display: -0.01 days per C
(-0.13 to 0.12). Cell-years with two peaks: -0.2 points per C (-1.5 to 1.0). Composition fixed: dip +0.3% (-0.7 to 1.3). The display moves as a block (centre -0.8 days per C).
- Autumn tail (extends Note 16): the flowering share of the late third fell by 2.5% per C of the middle period (-3.2 to
  -1.7; fixed composition -2.7%; North America -2.3%, Europe -2.8%) and did not rise with the late period's own
  temperature (-1.2%, -2.4 to 0.0). At community level autumn flowering does not expand: the earlier end of the many
  spring and summer species outweighs the lengthening of late species.

**H5 (risk). "Earlier onset does not bring more frost; exposure falls": REJECTED for year-to-year variation.**
Frost-exposed units (on average >= 1 frost day in the 30 days after the mean onset date): 60,908 units, 1,842 species,
mean 4.7 frost days.
- Minimum temperature of the 14 days after onset did not change with the preseason anomaly: 0.00 C per C (-0.10 to 0.11;
  CRU monthly tmn at the onset day +0.09, 0.00 to 0.17). At an unchanged date it would have been 0.5 C warmer (0.42 to
  0.59); the advance (3.1 days per C) consumed all of it. North America -0.12, Europe +0.14.
- Frost days in the 30 days after onset rose by 0.23 per C (0.07 to 0.38; +5%); at an unchanged date they would have
  fallen by 0.49 (-0.63 to -0.36). Equal numbers 0.24; observer onset as covariate 0.22; onset predicted from temperature
  instead of measured 0.17 (0.03 to 0.32); onsets permuted among years: cost 0.00. North America +0.43 (0.26 to 0.60);
  **Europe +0.01 (-0.24 to 0.27)**; without 2023 or 2025 the interval reaches zero. The margin between last frost and
  onset shrank by 2.6 days per C (1.6 to 3.6).
- Post hoc decomposition (preseason anomaly and minimum temperature of the 30 days after the mean onset date jointly;
  figure c): if the weeks after onset warm as much as the preseason, frost days fall by 0.53 per C (0.40 to 0.66); with
  the date unchanged, by 1.47 (1.34 to 1.59). The advance gives back 0.94 (0.84 to 1.04), 64% of the relief: North
  America 79% (net -0.27), Europe 48% (net -0.97).
- South (378 species): frost days fell (-0.47); the onset slope of these units is not different from zero.

## Post hoc note on the paper's central number
With cell-year effects (identified only from the different windows of species in one cell and year) the northern advance
was 2.15 days per C (1.87 to 2.44) against 3.13 on the same units: a lower bound that shared observer behaviour cannot
explain, not evidence of bias (warm months outside a species' window are absorbed too).

## Surprise and novelty
Searched: 11 web searches, 35 Crossref queries (`literature.md`). Closest prior work: Sherry 2007 (12 species, warming
experiment: early species advance, late species delay), Austin 2024 (68 species, one community: late species end later),
Park 2025 (1,848 Californian species, sheet models: ends move with onsets), Ramirez-Parada 2025 (2,837 US species,
models), Forrest 2010 (four species), Park 2021 (frost risk fell in 66% of 1,653 North American species over decades).
None observes the same species in the same places in warm against cool years on two continents, counts reversals, or
splits frost exposure into weather and advance.
- The sign change of the end-of-flowering response along the season is known in kind (Sherry, Austin) and new in scale;
  it contradicts Park 2025's "termination advances in unison with onset". Plausible to a specialist, not startling.
- The frost result is nearest to a surprise: a warm spring buys no warmer conditions after onset, and the advance returns
  about two thirds of the frost relief of a uniform degree. It qualifies Park 2021 without contradicting it.
- The rest are clean negatives: no front stretch, no gap, no second peak, order conserved, pollinator sharing irrelevant.
None of this is a Nature-level surprise.

## For the main text
1. Warming stretches the flowering sequence at its end, not its start: between 30 and 65 N, a degree of warmth late in the
   season moved the end of flowering 4.2 days earlier in species that start before April and 0.8 to 1.1 days later in
   species that start from August; in a uniformly warmer year the season of early species shortened by 1.1 days and that
   of late-summer species lengthened by 2.1 days per degree (5,442 species; North America and Europe; not the south).
   **Moderate; extends** Sherry 2007 and Austin 2024; refines the paper's "+1.3 days per degree".
2. Earlier flowering consumed the warmth that caused it: minimum temperature in the two weeks after onset did not change
   with spring temperature (0.00 C per degree, -0.10 to 0.11; 1,842 frost-exposed species), and for a uniform degree the
   advance returned 0.94 of the 1.47 frost days that warming would otherwise remove from the month after onset. **Moderate;
   new as a decomposition, extends** Park 2021. The year-to-year rise of frost days (+0.23 per degree) holds in North
   America, not in Europe.

## What remains confounded
- Post hoc 1 and the frost decomposition came after seeing data; replication is by continent and period only.
- End of flowering is the 90th percentile of photographs; observers stay out longer in warm autumns. Covariates, equal
  numbers and cell-year effects did not remove the gradient, but a share-based end date was not built.
- "Uniform degree" adds the coefficients of two overlapping, correlated windows.
- Lineage: family and genus slopes, no tree; growth form not tested.
- Frost: CPC is a 0.5-degree station interpolation, not the plant's site. Year-to-year variation is not a climate trend;
  the uniform-degree figure extrapolates from about ten years, most units from 2019-2025.
- Pairs share species; GloBI covers bees and hoverflies of well-studied plants.
- South: 33 blocks; every southern estimate is under-powered, and two (H1, post hoc 1) differ from the north.

Files: `results/h1_*.tsv` to `h5_*.tsv`, `figs/fig_community.pdf|png` (183 mm), `scripts/`.
