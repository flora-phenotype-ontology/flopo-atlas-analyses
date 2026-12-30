# Agent `tropics`: hypotheses, written before any outcome data were opened (20 Dec 2026)

State of knowledge when this was written: I had read the brief, the sens and climq reports (their tropical line: 259 seasonal
species, onset +6.1 days per degree, judged uninterpretable), the column names of the observation table, and the literature
in `literature.md`. I had not counted, tabulated or plotted any tropical flowering data.

## Common definitions (fixed here)
- Observation = one iNaturalist observation 2008-2025 with a flower score; flowering = score >= 0.5 (the paper's rule).
- Tropics = |latitude| < 23; subtropical belts 23-30 N and S are reported separately. Cell = 2 x 2 degrees.
- **Share** = flowering observations / all observations of the species in the cell and calendar month. All primary
  outcomes are shares, so the seasonal distribution of observers cancels as long as observers do not prefer flowering plants
  differently between months.
- Seasonality of a species in a cell: length of the mean vector of the 12 monthly shares (each month one vote,
  months with >= 3 observations, at least 10 such months, >= 60 observations and >= 20 flowering in total). Small samples
  inflate this index, so the primary measure is the **excess** over the mean index from 200 permutations of the flowering
  flag among the observations of the same species and cell. Also reported: the raw index, and the plain concentration of
  flowering dates (which carries observer seasonality).
- Flowering phase = direction of that mean vector (month of the year).
- Climate: CRU TS 4.10 at 2 degrees; rainfall seasonality = mean-vector length of the 1991-2020 monthly rainfall
  climatology; rain phase = its direction; anomalies against the 1991-2020 monthly mean. Cloud cover (CRU `cld`, open) as
  the proxy for irradiance if it can be downloaded. ENSO: NOAA Oceanic Nino Index (open).
- Growth form: woody against herbaceous from the atlas species tables (flora and curated values first; predicted values only
  as a second run, shown separately).
- Intervals: cross-sectional tests cluster errors by 6-degree block; year-to-year tests by 6-degree block x year; ENSO
  tests additionally by a permutation of whole years, because ENSO is one global series. Cross-species comparisons carry
  family fixed effects.
- Positive control: every year-to-year estimator is first run at 30-65 N, where the answer is known (about 3 days earlier
  per degree). An estimator that fails there is not interpreted in the tropics.

## H1. Rain sets the calendar: the flowering phase of a species follows the local rain phase from cell to cell
Dispute 1. Prediction: among cells of the same hemisphere, when the rainy season of cell B peaks x months later than that of
cell A, the same species flowers later in B by a fraction b of x. b = 1 means a rain (water) clock, b = 0 a solar clock
(same hemisphere, same day-length and insolation phase). I predict b between 0.5 and 1 for herbs and b clearly lower for
woody species (trees buffered by stored water, and the Barro Colorado evidence against rain for trees).
- Unit: pair of cells of one species, both |lat| < 23 in the same hemisphere, both with rainfall seasonality >= 0.2 and
  flowering excess seasonality > 0.1; restricted to pairs with rain phases 1 to 5 months apart (so direction is defined).
  Estimated as a within-species regression of the circular flowering-phase difference on the circular rain-phase difference
  (equivalently: species fixed effects on unwrapped phases relative to the species' circular mean).
- Controls: difference in the phase of the temperature cycle and in latitude (insolation amplitude) as covariates; errors
  clustered by species and by block; a permutation that reassigns rain phases among the cells of a species.
- Support: b > 0.5 with interval excluding 0 for herbs and b(woody) < b(herb) with interval excluding 0 difference.
  Rejection of the rain clock: b < 0.25. Rejection of the growth-form part: difference interval includes zero.
- Why it matters: a global, within-species number for "rain or sun" has never been given; b near 1 for trees would
  contradict Wright & Calderón 2018 as a general rule, b near 0 would contradict the dry-forest rehydration view.

## H2. Flowering stays seasonal at the equator (against the textbook; Borchert's claim)
Prediction: at fixed rainfall seasonality, excess seasonality of flowering does not fall towards the equator. Textbook
expectation: it falls, because day length varies by under 30 minutes within 5 degrees of the equator.
- Unit: species x cell, |lat| < 23. Model: excess seasonality ~ rainfall seasonality + |latitude| + temperature seasonality
  (annual range) + log observations, (a) with family fixed effects, (b) with species fixed effects (species spanning >= 3
  cells and >= 8 degrees of latitude). Errors clustered by 6-degree block. Separately for woody and herbaceous species.
- Also: the share of species x cell units with excess seasonality > 0.2 within 5 degrees of the equator in cells with
  rainfall seasonality < 0.2 ("aseasonal equatorial climate") against the permutation expectation.
- Support for the textbook: slope on |latitude| positive within species with interval excluding zero, at a size that matters
  (>= 0.05 of the index per 10 degrees). Support for Borchert: slope interval within +-0.03 per 10 degrees and a clear excess
  of seasonal units in aseasonal equatorial cells. Otherwise undetermined.

## H3. The effect of rain on flowering changes sign along the moisture gradient
Dispute 1, between years. Prediction: within species, cell and calendar month, a wetter-than-normal preceding three months
raises the flowering share where the climate is dry (annual rain < 1,000 mm) and lowers it where it is wet (> 2,000 mm),
where drought and the sunshine that comes with it are the trigger (Sakai 2006; Wright & van Schaik 1994). If cloud cover is
available: more cloud lowers the share in wet cells at fixed rain.
- Unit: species x cell x calendar month x year with >= 5 observations in that month-year, species-cell-months with >= 3
  years; outcome = share; fixed effects for species x cell x calendar month (demeaned linear probability model weighted by
  observations) plus year effects per continent; errors by block x year. Predictors: log rain anomaly of the 3 preceding
  months (ratio to normal), temperature anomaly, cloud anomaly.
- Placebo: climate shuffled among years within cell; and rain of the 3 months AFTER the month (should be near zero).
- Support: rain coefficient positive in dry and negative in wet cells, both intervals excluding zero, interaction with annual
  rainfall significant, placebo null. Rejection: same sign everywhere or interaction interval including zero.
- Why it matters: it would show at the scale of the tropics that "more rain" has opposite meanings for flowering in dry and
  wet biomes; forecasts of flowering under changing rainfall need that sign.

## H4. El Niño raises flowering in the wet tropics of Asia and of the Americas alike, through local drought
Dispute 3. Prediction: flowering share (same fixed effects) rises with the Oceanic Nino Index averaged over the preceding
six months in ever-wet Southeast Asia (Malesia, annual rain > 2,000 mm) and in the wet Neotropics; the effect shrinks by more
than half once local rain, temperature and cloud anomalies are in the model. Second prediction: in Malesian
Dipterocarpaceae the flowering share is several times higher in the 12 months after the El Niño peaks (2015-16, 2019,
2023-24) than otherwise.
- Units and errors as H3; inference also by permuting the ONI series over years (all cyclic shifts and 1,000 random year
  permutations), since only about four ENSO cycles fall in 2008-2025.
- Support: positive coefficient in both regions, year-permutation p < 0.05 each. Opposite signs with both p < 0.05 would
  support "regions differ in sign". Anything else: undetermined (expected, given four events).
- Synchrony: the between-species standard deviation of flowering phase is not tested (not identifiable per year).

## H5. Warmth does not advance flowering in the tropics
Dispute 4. Prediction: the timing response to temperature is zero or a delay within the tropics, and differs from the
temperate value.
- Estimator (share-based phase shift): if the seasonal share curve of a species in a cell moves by d days in a year, the
  share anomaly in a calendar month is -d x (slope of the curve in that month). I regress the share anomaly on (temperature
  anomaly of the 3 preceding months) x (slope of the curve, share per day, estimated from the other years), with the
  fixed effects of H3; the coefficient, with reversed sign, is days per degree. A second term (temperature anomaly alone)
  measures a change of the amount of flowering.
- Positive control: 30-65 N must give an advance (expected -2 to -4 days per degree; noise in the slope estimate will
  shrink it, so the tropical estimate is also given as a ratio to the northern one).
- Units: as H3, restricted to species x cell with excess seasonality > 0.1. Bands: 30-65 N, 23-30 N, 0-23 N, 0-23 S,
  23-30 S, 30-60 S. Errors by block x year; placebo with shuffled years.
- Support: tropical interval excludes the northern estimate and includes zero or lies above it. Rejection: tropical estimate
  negative and within the northern interval.

## H6. Woody and herbaceous species keep different calendars against the rain
Prediction (Janzen's dry-season flowering of trees, never quantified across the tropics): in cells with rainfall
seasonality >= 0.4, herbs flower 0 to 3 months after the rain peak and woody species lead the rain peak (flowering phase
in the dry season or at the first rains), so that the circular mean phase difference (flowering minus rain) differs by
at least two months between the two forms, within family.
- Unit: species x cell with excess seasonality > 0.1; outcome = flowering phase minus rain phase (circular); test =
  difference of circular means between forms with family fixed effects on the sine and cosine components, cluster bootstrap
  by block. Run with flora/curated growth form, then with predicted growth form.
- Support: difference >= 2 months, interval excluding zero, same sign in at least three of four continents. Rejection:
  difference under one month.

## Validation against ground series (not a hypothesis)
Monthly flowering of species at long-term sites from open archives (to be searched: Barro Colorado, Luquillo, Lopé, and
any tropical series on Dryad, Zenodo or EDI that downloads without login). Test: circular correlation between the ground
peak month and the photograph-share phase of the same species in cells within 500 km; and correlation of seasonality
indices. I will report which datasets were found, which could not be opened, and the result whatever it is.

---
## Addendum written AFTER the data were opened (nothing above this line was changed)
Feasibility showed two things that forced additions; all are marked post hoc in the report.
1. In 44% of tropical species-cells the mean flowering share exceeds 0.8 (the plant is photographed almost only in flower),
   so the share cannot vary and the pre-registered share index is near zero by construction. **Post hoc second definition
   ("rate")**: flowering photographs of the species per plant photograph of all species in the cell and calendar month;
   units with >= 30 flowering photographs in cells with >= 50 plant photographs in every calendar month; null = flowering
   photographs spread over months in proportion to effort. **Post hoc negative control**: the same index for the
   NON-flowering photographs of the same species and cell; "net" = flowering minus non-flowering excess.
2. H1 with the share definition had 9 usable pairs (6 species): not testable as registered; run with the rate definition.
3. Post hoc follow-ups: alignment of flowering between cell pairs by hemisphere and rain offset; within-species
   concentration on the solar and the rain calendar; H6 as the share of units flowering within three months of the rain
   peak; H5 by latitude band, with matched precision, by continent, period and annual temperature range; H3 in wet cells by
   continent and period; hemisphere difference of the temperate response.
