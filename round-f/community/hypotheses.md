# Hypotheses, written before any outcome was computed (agent `community`, 20 Dec 2026, file saved 12:58; first outcome script started 13:00)

Seen so far: the round-E reports (`sens`, `offseason`, `fruit`, `insects`), the paper, table schemas. Not yet computed: any
quantity below. Everything added later is marked "post hoc" in report.md.

## Common definitions
- Units: species x 2-degree cell x season year of `/mnt/data1/leechuck/paper-e/sens/data/units.parquet` (>= 10 flowering
  photographs, >= 5 years per species and cell), seasonal species (concentration >= 0.5). Onset, median, end = 10th, 50th,
  90th percentile; absolute season day = season centre + percentile.
- Primary region 30-65 N. Replication: 23-60 S; North America against Europe within the north; 2008-2019 against 2020-2025.
- Cell-year temperature T: (i) primary, mean of the units' own preseason anomalies in the cell and year ("community
  preseason", the quantity behind the paper's 3.4 days per degree); (ii) calendar anomaly of January-June (north) or
  July-December (south). Both are reported for every test.
- Earliness E of a species in a cell: mean onset season day of that species and cell in all OTHER years (leave one year
  out), so that the noise of the year under test is not in the classifier (regression to the mean).
- Intervals: clustered by 6-degree block x year. Placebo: T permuted among the years of a cell (>= 200 draws).
- Observer controls: log photographs of each species, the cell's observer onset/median/end (10th/50th/90th percentile of
  all plant photographs), and onsets from exactly 10 random flowering photographs per unit (equal numbers).
- Composition fixed: all models carry species x cell (or pair x cell) fixed effects; a balanced-panel version uses only
  species present in every analysed year of the cell.

## H1. In a warm year the early species of a cell advance more than its late species (the sequence stretches at the front)
- Textbook expectation (Menzel 2006, Wolkovich 2012). Prediction: yes, but weaker than the textbook suggests, because
  round E found equal sensitivities per degree of each species' own window.
- Test: onset deviation (from the species x cell mean) ~ cell-year fixed effects + b x T x E, plus E x year, E x observer
  onset, log n. b > 0 = stretch (late species lag behind early ones in warm years). Unit: species x cell x year.
- Also the direct community statistic: spread (SD and 10-90% range) of onset days over a fixed species panel, per degree.
- Support: b > 0, interval excludes 0, same sign in the south or in both northern continents, placebo centred on 0, survives
  equal numbers. Rejection: interval within +-0.3 days per degree per 30 days of earliness, or b < 0.
- Why it matters: decides whether the community season lengthens through its front; a negative or zero b contradicts the
  textbook.

## H2. Flowering overlap between co-occurring species rises in warm years (settles Austin 2024 against Park 2025 / Fisogni 2022)
- Prediction: overlap rises by 0.5 to 1 day per degree, because each species' season lengthens by 1.3 days per degree and
  onsets move nearly in parallel. Park 2025 and Fisogni 2022 predict a fall.
- Test: pairs of species in a cell with >= 5 shared years and mean distance between medians <= 45 days. Outcome: overlap
  days = max(0, min(end) - max(onset)); second outcome: distance between medians. Model: pair x cell fixed effects, T, year,
  log n of both, observer season width. Equal-number version (10 photographs each) as the main control, because a window
  from more photographs is wider.
- H2b (pollinators): the change of overlap per degree is the same for pairs that share flower visitors in GloBI and for
  pairs (both with GloBI records) that share none. Prediction: no difference (weather, not partners, sets the dates).
  A difference of either sign would be new.
- H2c (congeners): congeners keep their distance better than unrelated pairs: the absolute change of the distance between
  medians per degree is smaller for congeners than for pairs of different families (sensitivity has phylogenetic signal).
  Park 2022 predicts that close relatives move apart. Test: pair-level slopes of the signed distance; compare their
  variance between classes after subtracting sampling variance; and mean change of overlap for congeners.
- Support for H2: overlap slope > 0 in the equal-number version, north and replication. Rejection: slope <= 0, or positive
  only where window width follows photograph numbers.

## H3. The order of flowering is conserved: warm years do not add rank reversals
- Prediction: fewer than 1 extra reversal per 100 species pairs per degree. (If H1 holds, reversals fall in warm years.)
- Test: (a) pairs whose mean onsets (other years) lie 5 to 30 days apart: indicator that the order in year y is reversed,
  linear probability model with pair x cell effects on T and on |T - cell mean|; (b) cell-year Kendall tau between the
  onset order of a fixed panel (>= 10 species) and its order in the other years, on T with cell effects.
- Support: interval within +-1 reversal per 100 pairs per degree. Rejection: a change beyond that, replicated.
- Why: a count of reversals per degree does not exist; "communities reshuffle" is asserted from single sites.

## H4. In warm years the community display gains a mid-season gap (Aldridge 2011, Sherry 2007) and a longer autumn tail
- Display: share of photographs with flowers (score >= 0.5) among all plant photographs of a cell, in two-week bins; this
  is what a visitor meets and it divides out observer numbers.
- Test: early, middle and late period fixed per cell (terciles of the cell's all-year flowering-photograph dates). Outcome
  1: log of middle share over the geometric mean of early and late share ("dip index"). Outcome 2: share-weighted spread
  (SD) of the display. Outcome 3: late share. Regress on T (and jointly on the anomalies of the early and the middle
  months) with cell effects and year; cell-years with >= 2,000 plant photographs. Composition-fixed version: each species'
  photographs reweighted to its mean annual number.
- Prediction: dip index falls with a warm middle period (gap), by a few percent per degree; late share rises with a warm
  late period (extends Supplementary Note 16, not new).
- Support: negative slope of the dip index, interval excludes 0, both northern continents, composition-fixed version
  agrees, placebo null. Rejection: interval within +-2% per degree.

## H5 (risk). Earlier onset in warm years does NOT bring more frost after onset; exposure falls
- Contradicts the false-spring expectation (Inouye 2008, Augspurger 2013); in line with the decadal sheet result of Park
  2021. Reason for the prediction: 3.4 days of advance times a spring gradient of 0.1-0.3 C per day is less than the degree
  of warming that caused it.
- Data: a daily minimum temperature product without login (NOAA CPC global 0.5 degree, if reachable); CRU monthly tmn
  interpolated to the onset date as the fallback and second measure.
- Test: units of 30-65 N in cells where frost occurs after the mean onset date in at least some years. Outcomes: frost
  days (< 0 C; hard < -2.2 C) in the 30 days from onset; mean minimum temperature of the 14 days from onset; margin = onset
  minus last spring frost. Model as in the paper (species x cell effects, preseason anomaly, rain, year, log n, effort).
  Decomposition: the same outcomes at the species' mean onset date (no shift) against the actual date; the difference is
  what the advance costs.
- Reduced form on temperature only: regressing frost on the measured onset date would be biased towards "early = cold" by
  measurement error in onset.
- Support: frost days after onset fall per degree, interval excludes 0, and the cost of the advance is smaller than the
  gain from warming. Rejection: frost days rise.
