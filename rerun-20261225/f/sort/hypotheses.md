# Does the weather of a year sort species by form? Plan written 22 Dec 2026, before any count per cell and year was computed

Background. Among species, form follows climate (climlink S3; form alone predicts range temperature, r 0.50 with families held
out). Tested before and not repeated: trend of species shares 2015-2019 to 2022-2025 against the warming of the cell (climlink
S4: 0.011, -0.005 to 0.027); flowering dates against traits (traitsens, climlink S1); per-photograph scores within species
(within). New here: year-to-year changes of which species are photographed in a cell, against the weather of the year,
with the species described only by flora statements (no image score enters).

Data. Observations of `~/tmp/paper-d/flowering/data/obs.parquet` (iNaturalist plants 2008-2025). Count n(s,c,t,m): observations of species s in
2-degree cell c, year t, month m. Climate: CRU TS 4.10 at 2 degrees; anomaly of the mean temperature and log ratio of the rain
of the 12 months ending in month m, against the 1991-2020 values of the same 12-month window. Species descriptors: FTI (form
temperature index: range temperature predicted from FLOPO classes, family held out; climlink/out/fti.parquet); FRI built the
same way for log annual rainfall; RT and RR: mean annual temperature and log rainfall of the native range (pool.parquet).

Outcome. Per cell, year and month: the mean index of the photographed plants, M = sum n x index / sum n, over species with the index;
cell-months with 50 or more such observations, cells with 5 or more years.
Model. M ~ temperature anomaly + rain anomaly, cell-by-month effects, year effects; covariates: log number of observations and the mean
long-term temperature of the half-degree cells in which the observations of that cell, year and month lie (where inside the cell
people photographed). Errors clustered by 6-degree block x year. Weighted by nothing (primary), by sqrt n as a variant.

Predictions (sign fixed here).
Y1 Warm 12 months raise the mean FTI of the photographed plants of a cell (positive coefficient, interval excluding 0).
Y2 Wet 12 months raise the mean FRI (form typical of wet ranges). Stated risk: in dry regions wet years bring out annuals, which are
   a dry-climate form; the sign may be negative there. Reported for cells below and above 500 mm separately.
Y3 Form beyond range: with the mean RT (RR) of the photographed plants as a covariate-side competitor (same model with RT as
   outcome; and FTI residualised on RT across species as index), the residual form index still responds with the sign of Y1 (Y2).
Y4 Class by class: for every FLOPO class stated for 200 or more species with observations, the response b_k of the share of
   photographed described plants that have the class to the temperature anomaly correlates positively over classes with the
   among-species slope A_k of the class against range temperature (climlink/out/climate_scan.tsv). Support: r > 0.3, interval
   (resampling classes within organ groups is not available, so resampling classes) excluding 0. Same for rain.
Controls, fixed here.
C1 anomalies shuffled among the years of a cell (20 draws): coefficients centred on 0.
C2 the anomaly of the following 12 months entered jointly: the past year carries the effect.
C3 one count per observer, species, cell and year (repeated photographs of a superbloom by one person count once), if the
   observer is in the file; otherwise stated as not done.
C4 regions: North America, Europe, rest; same sign in two of three for support.
C5 flowering photographs only (score >= 0.5) and all others separately.
Size. Reported as a share of the change that the among-cell relation predicts (mean FTI of a cell against its long-term
temperature, across cells), i.e. how much of the spatial sorting one year of weather reproduces.
Reading. Support for Y1 and Y3 = in warm years plants of warm-climate form are seen more, which a flowering date cannot show
and which needs the flora traits. A null with a tight interval is reported as such. Everything is reported.

## Second part, written 22 Dec 2026 after Y1-Y4 (form index null; mean range temperature of the photographed plants rises 0.046 C per C, z 7.3) and before any of the following was computed
The range result is post hoc relative to Y1 (it was the planned competitor of Y3). It is now tested as its own claim with a design in which a species is compared with itself.
Unit: species x 2-degree cell x calendar year; y = log((n + 0.5) / N), N = all plant observations of the cell and year; species-cells with a mean of 10 or more observations per year over 5 or more years, cells with 10 or more such species.
Regressor: D x aT, D = range temperature of the species minus long-term temperature of the cell (positive = the cell is cold for the species), aT = temperature anomaly of the calendar year.
Models: Z-a species-by-cell and cell-by-year effects; Z-b plus species-by-year effects (a species in a year is compared across its cells: the cell at its cold edge against the cell at its warm edge). Errors clustered by 6-degree block x year.
Z1 Positive coefficient in Z-a and Z-b: in a warm year a species gains where the cell is cold for it and loses where the cell is warm for it. Controls: following year's anomaly jointly; years shuffled within cells; regions; flowering and other photographs.
Z2 Life span sets the speed (direction fixed here): coefficient annual > perennial herb > woody (WCVP life form; flora life span as second source). Support: annual minus woody positive with interval excluding 0 in Z-a, same sign in Z-b and in two of three regions.
Z3 Form adds nothing: FTI residual (form index minus its regression on range temperature) x aT, alongside D x aT; expected about 0 (Y3). Rain analogue with range rainfall and log rain ratio reported.
Z4 Timing is not the cause: with the species' flowering share of the year as covariate and on non-flowering photographs alone, Z1 keeps sign and at least half its size.
Size: change of the share per C of anomaly for a species 5 C from its range mean.

## Third part, written 22 Dec 2026 after Z1-Z4 (Z1 supported, 0.0048 per C per C; life span null; form residual slightly negative), before any of the following was computed
Same rows as Z (species x cell x year, log share), described species (10 or more statements) for the trait tests.
E1 Where: the coefficient of the anomaly by bins of D (cell minus range: < -4, -4 to -2, -2 to 2 as reference, 2 to 4, > 4 C), models A and B.
   Prediction: monotone; loss where the cell is warmer than the range (D < -2) and gain where it is colder. Asymmetry (loss at the warm edge larger than gain at the cold edge) is two-sided.
   Also by dryness of the cell (below and above 500 mm): the warm-edge loss is larger in dry cells (direction fixed).
E2 Buffering at the warm edge (named contrasts, direction fixed). Rows with D < -2 (the cell is warm for the species). Term: class x anomaly, with D x anomaly, effects of species by cell and cell by year.
   Expected to lose less in a warm year (positive): shoot axis ligneous (FLOPO:0900039), whole plant succulent, leaf succulent or stem succulent (0989008, 0989015, 0989077 pooled),
   storage organs (bulb 0002255, tuber 0000341, corm 0002487, rhizome 0000194 pooled), leaf coriaceous (0989004, 0980848, 0992702 pooled), leaf hairy (0002367, 0989175, 0003160 pooled), thorn present (0001761).
   Expected to lose more (negative): whole plant annual (0980071).
   Reference of each contrast: described species without the class and with a statement in the same organ group. Support of a contrast: sign as predicted, p < 0.05/7, same sign in two of three regions.
   The same contrasts on all rows (class x anomaly, any D) are reported as the comparison.
E3 Scan: every FLOPO class of climate_scan.tsv with 40 or more species with and without the class among the rows; terms class x anomaly and class x D x anomaly (does the class change the sorting by range), model A.
   Discovery: BH 5% per term. Confirmed: discovery, same sign with p < 0.05 in model B, and same sign in two of three regions. Reference for false discoveries: the same scan with years permuted within cells (3 draws).
   Expectation: few confirmed classes (as for flowering dates). Everything is reported.

## Fourth part, written 23 Dec 2026 after E1 and E2 were seen (woody axes +0.029, z 2.9; hairy leaves +0.016, z 2.7; thorns z 2.2; coriaceous z 1.8 at the warm edge). Post hoc checks of E2; none of them was computed when this was written
Contrasts checked: woody axes, hairy leaves, thorns, coriaceous leaves (the four with z > 1.5), warm edge D < -2, model A unless stated.
R1 Model B (adds species x year). R2 Anomaly of the following year in place of the year's own; expected about 0.
R3 Years permuted within cells, 200 draws; empirical two-sided p of the observed z.
R4 Thresholds D < -1, -2, -3, -4; expected same sign, growing.
R5 Flowering photographs and other photographs separately.
R6 Independent labels. Woody: WCVP life form (all species with a range, not only described ones); photograph habit from the held-out head (tree or shrub against herb). Thorns: photograph spines, held-out head.
R7 Relatives: effects of family x cell x year in place of cell x year (species compared with species of the same family in the same cell and year).
R8 The four classes in one model.
R9 Dry and wet years: the class x anomaly term in years with rain below and above the cell's normal. Direction for a water mechanism: larger in dry years.
R10 Each year left out in turn: range of the estimate.
Rule fixed here: a contrast is called robust if R1 keeps the sign with p < 0.05, R2 has |z| < 2, R3 gives p < 0.01, R7 keeps the sign, and (woody, thorns) R6 keeps the sign with p < 0.05 for at least one independent label. Anything less is reported as suggestive.

## Fifth part, written 23 Dec 2026 after the R checks (no E2 contrast met the rule), before the following was computed
T1 Slow against fast response. The anomaly of each unit is split into the cell's linear trend over its years (fitted per cell on the unit anomalies) and the remainder. Same model as Y1 (cell-month and year effects), both parts as predictors.
   Prediction: range temperature follows both parts; if form responds through slow turnover, the form temperature index follows the trend part (positive) while the remainder stays at 0. A null on both parts closes the question for these data.

## Sixth part, written 23 Dec 2026 after the E3 scan was read (660 discoveries for class x anomaly, 121 confirmed by the rule, 0 to 1 with permuted years; r with among-species temperature slopes 0.04). Post hoc
Concern: the scan's errors are clustered by block and year, while the class is a property of the species; species differ in their response to warm years for many reasons, and permuting years does not test that.
S1 Species as the unit. Stage 1: for each species its own slope of the share on the anomaly (log share with species x cell and cell x year effects removed; anomaly centred within species x cell), with weight = sum of squared centred anomaly. Stage 2: weighted regression of the species slopes on class membership (reference as in E3), errors clustered by family.
   Discovery: BH 5%. Confirmed: discovery, same sign with p < 0.05 with family effects (species compared within families), same sign in two of three regions (stage 1 by region).
   Reference: class labels permuted among the species of the comparison (5 draws per class pooled) and the scan with permuted years.
S2 If classes are confirmed: do they form a syndrome? Reported: the list, the share of positive signs, and whether the confirmed classes are those of warm or dry ranges among species (bT, and the rain slope).
Expectation written here: most of the 660 disappear; a short list (prostrate, thorns or spines, coriaceous leaves, leaf size) may remain.
Correction of S1, 23 Dec 2026, after its first run: errors clustered by family are invalid for classes held by few families (grass classes gave z up to 49; permuted labels gave 42 to 62 discoveries, permuted years 94 to 132). The first S1 list is discarded.
S1b The test is the within-family contrast (family effects, weights as before) with its null from permuting the class among the species of each family (300 draws; z = estimate / sd of the permuted estimates). Discovery: BH 5%. Confirmed: discovery and same sign in two of three regions.
   Reference: the same test on the species slopes from years permuted within cells (3 draws); it must give about the nominal number.

## Seventh part, written 23 Dec 2026 after S1b was read (calibrated: 0 discoveries with permuted years; 4 confirmed classes: whole plant evergreen z 4.7, corolla size, branch amount, leaf lamina coriaceous z 4.0; deciduous classes slightly negative). Post hoc; nothing below was computed when this was written
Reading to be tested: species with persistent, tough leaves gain share in warm years because they can use warm cold seasons. All tests: species slopes, within-family contrast, null by permuting the class within families (1,000 draws).
Contrasts. L1 evergreen (FLOPO:0005767, 0012404, 0993428 pooled) against deciduous (0989003, 0989016 pooled), species with both left out. L2 coriaceous lamina (0980848, 0992702, 0989004 pooled) against the organ-group reference. L3 evergreen against the organ-group reference.
V1 Main slopes: L1 positive. V2 Following year's anomaly: about 0. V3 Flowering and other photographs: reported.
V4 Season. Per species two slopes fitted together, on the anomaly of the three coldest months of the cell (months from October on taken from the year before in the north) and on that of the three warmest. Prediction of the mechanism: the contrast is positive for the cold season and larger than for the warm season.
V5 Cells colder and warmer than the median cell: larger in the colder cells (prediction of the mechanism).
V6 Woody species only (WCVP life form): L1 keeps its sign.
V7 Slopes within species and year (species x year effects removed, the equivalent of model B): L1 keeps its sign.
V8 Each year left out: range.
Rule: the leaf-habit result is called supported if V1 has p < 0.01, V2 has p > 0.05, V6 and V7 keep the sign, and it holds in two of three regions. The mechanism is called supported only if V4 comes out as predicted (cold-season contrast p < 0.05 and larger than warm-season).
V9 (added 23 Dec after V1-V8 were read: V7 gave 0, so the signal lies in years that were warm across a species' cells, which a time trend can imitate). Share and anomaly with a linear trend per species and cell removed; and with the anomaly replaced by the calendar year (a trend contrast). If L1 falls to about 0 with trends removed, or the year contrast is as strong as the anomaly contrast, the result is a trend in what is photographed.

## Eighth part, written 23 Dec 2026 after V1-V9 (leaf habit: mostly a time trend, 0 within species and year; not supported), before the following was computed
F1 Form in place of the range. D_form = form temperature index of the species (predicted from its described form by a model that never saw its family) minus the temperature of the cell. Term D_form x anomaly in the Z1 models A and B, alone and together with D x anomaly.
   Prediction: positive alone (form index and range temperature correlate at 0.5); with D in the model it falls to about 0 (Z3). A positive F1 alone would mean that the form written in floras says where a species gains in warm years, also for species whose range is unknown. Placebo: following year. Regions reported.

## Ninth part, written 23 Dec 2026 on the choice of "one more direction: seasonal timing traits", before any of the following was computed
FLOPO holds no statement of flowering season (the classes were searched; floras give months as free text that is not formalised). The timing traits are therefore measured: (a) season position of a species = circular mean month of its flowering photographs minus the warmest month of the cell, averaged over its cells (negative = flowers before the warmest month); (b) tracking = its change of flowering onset per degree (days per C, paper-d table, 2,465 northern species).
Outcome: the species slope of share on the temperature anomaly of the year, as in S1, with a linear trend per species and cell removed from share and anomaly (lesson of V9). Primary outcome uses photographs without flowers, so that a longer or earlier flowering season cannot produce the result by itself; all photographs and flowering photographs are reported.
P1 Season position: species that flower early in the season gain share in warm years against late ones (direction fixed: negative slope of gain on position). Tested as a linear term and as early third against late third.
P2 Tracking: species whose flowering advances more per degree gain more share in warm years (Willis et al. 2008; Cleland et al. 2012); direction fixed: negative slope of gain on days per C. Species with standard error of tracking below 3 days per C; weight = stage-1 weight.
Both within families, null from permuting the predictor among the species of a family (2,000 draws). Controls: anomaly of the following year; three regions (P1).
Rule: supported if the primary test has p < 0.01 in the fixed direction, the following-year control has p > 0.05, and (P1) two of three regions agree in sign. If supported, the next step is an independent label from flora text (flowering months).
