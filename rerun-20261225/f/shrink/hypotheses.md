# Hypotheses of agent `shrink`, written 20 Dec 2026 BEFORE any outcome data were read

State of knowledge when writing: I have read the reports of `paper-e/herb`, the code of the sheet model and the list of files on
IBEX. I have not computed or seen any per-sheet size prediction, any LeafMachine3 value, or any relation of a prediction to year
or temperature.

Instruments (fixed here):
- A. "Flora head": genus-held-out heads (the five md5 genus folds of the paper) fitted on the BioCLIP 2 whole-sheet + mean-tile
  embedding against the species' flora value (log10 m) of leaf length, leaf width, leaf area; ridge regression and, if torch is
  available on CPU, the paper's one-hidden-layer MLP. Every sheet is scored by the head that saw no species of its genus.
- B. "Ruler head" (declared now, as the alternative instrument): the same features regressed on the per-sheet LeafMachine3 leaf
  measurement (ruler-converted) of the about 15,000 sheets measured for the paper, genus-held-out. It is trained on sheets, not on
  species values, so it can learn within-species size.
The gate decides which instrument, if any, is used.

## H0 (gate). The per-sheet prediction varies with real leaf size within species
Test: on sheets measured by LeafMachine3 (LM3; per sheet the median and the 90th percentile of log leaf length, width, area over
detected whole leaves, sheets with a ruler conversion and at least 3 leaves), correlate the genus-held-out prediction with the
LM3 value after removing species means (species with at least 3 measured sheets). Unit: sheet; interval by species bootstrap.
Second check: the same within species x herbarium.
Support: within-species Pearson r at least 0.20 with the interval above 0.10 for leaf length (for either instrument; if only B
passes, only B is used). Rejection: r below 0.10 for both: report a clean negative and STOP; H1-H5 are then "undetermined
(no instrument)". Between 0.10 and 0.20: continue, call every result weak, and correct no slope for attenuation.
Also reported: the share of the within-species variance of the prediction explained by herbarium, image source (publisher
or GBIF cache), flowering score and day of year (how much is nuisance).

## H1. Leaves have become smaller within species over 1902-2024 (the animal "shrinking" claim applied to plants)
Direction predicted: negative trend of log leaf length and area with year. Textbook expectation contradicted if the trend is
positive or zero (Sheridan and Bickford 2011 predict shrinking; Li et al. 2019 found growth).
Test: sheet-level regression of the predicted log10 size on year, fixed effects species x 2-degree cell and herbarium;
covariates day of year (linear and quadratic, relative to the unit mean), flowering score of the sheet (detector), image source.
Errors clustered by 6-degree block x year. Units: species x cell with at least 5 dated, located sheets spanning at least 30 years.
Support: slope below 0 with interval excluding 0, the same sign with and without herbarium effects, within flowering and
within sterile sheets, and in North America and Australia separately. Rejection: interval excludes a decline of 0.5% per decade.
Why it matters: first test across thousands of species; either sign is reportable.

## H2. Leaves are smaller after warm growing seasons (plastic response), most in dry regions
Direction: negative slope of log leaf size on the temperature anomaly of the 6 months before collection (CRU, against 1961-1990),
year held in the model; more negative where annual rainfall is under 500 mm, positive in cold wet sites (energy balance, Wright
et al. 2017). Same fixed effects, covariates and clustering as H1; rainfall ratio of the same window as a covariate.
Placebos: (i) temperature anomaly of the same window one year AFTER collection (must be zero); (ii) anomalies shuffled among
years within unit (50 draws). Windows of 3 and 12 months are reported as well; 6 months is the primary one.
Support: interval excludes 0, placebo (i) includes 0 and is under half the estimate. Rejection: interval within +-0.5% per C.

## H3. The year-to-year temperature response does not equal the spatial cline (space-for-time fails for leaf size)
Textbook assumption tested: the within-species spatial relation forecasts the temporal one (Guerin et al. 2012; Blois et al. 2013).
Test (decomposition as Ramirez-Parada et al. 2024 for flowering): within species (species fixed effects, no cell effects), log size
on (a) the 1961-1990 mean temperature of the cell (spatial) and (b) the anomaly of the collection year (temporal), with the
1961-1990 rainfall, herbarium effects and the H1 covariates. Unit: sheet; species with sheets in at least 3 cells spanning at
least 3 C. Predicted: spatial slope larger in magnitude than temporal slope; difference interval excludes 0.
Rejection: the two slopes agree within intervals and both differ from 0. If both are 0: undetermined.
Note written in advance: the spatial slope is the one most exposed to lineage-like signal (regional look of collections, habitat
on the sheet); it is interpreted only if H0 also holds within herbarium.

## H4. Species differ in their response in a way traits predict
Predicted: annual and herbaceous species respond more strongly (larger |slope| in H2) than woody species; large-leaved species
more than small-leaved. Test: interaction of the anomaly with growth form (flora values only: woody / perennial herb / annual)
and with the species' flora leaf length; family-level random slopes (or family fixed interaction) to account for lineage; errors
as above. Support: interaction interval excludes 0 with family slopes in the model. Rejection: interaction within +-0.5% per C.

## H5. Leaves have become narrower relative to their length (Guerin et al. 2012; Wyatt et al. 2024), with year and with warm seasons
Test: H1 and H2 models with outcome log10(length) - log10(width) predicted per sheet. Gate for this outcome: within-species r
of predicted against LM3 length/width ratio at least 0.20; otherwise undetermined. Direction: positive (narrower).

Not planned: hairiness, flower pigment and other categorical traits per sheet. No independent per-sheet ground truth for them is
on this machine at the scale needed for a within-species gate (the Paris sheets cover 61 genera and are labelled per sheet, but
carry no dates in our tables); any such test would be an uncontrolled reading of lineage and collection look.

Replication planned for any positive: North America against Australia; before against after 1970; instrument A against B;
species of held-out families.
