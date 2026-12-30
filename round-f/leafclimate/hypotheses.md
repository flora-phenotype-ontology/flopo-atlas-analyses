# Hypotheses (agent `leafclimate`), written 20 Dec 2026 BEFORE any trait-against-climate table was computed

What I had seen at this point: counts of flora values per leaf trait (e.g. leaf margin: 13,465 toothed, 11,226 entire, 1,119
lobed, rest mixed; 28,567 species), the names of the columns of the species tables, the earlier project result on
iNaturalist cells (r = 0.78, 0.026 per degree), and the literature in `literature.md`. No regional or species-level relation
between a leaf trait and climate had been computed by me.

Definitions fixed in advance
- P = share of species with untoothed margins, scored as in leaf-margin analysis (Wilf 1997): entire = 1, toothed = 0,
  lobed without teeth = 1, a species with both states = 0.5.
- Woody dicot = tree, shrub or woody climber (flora habit; WCVP life form where the flora is silent), excluding monocots,
  gymnosperms, ferns and lycophytes by family. Herb = flora habit herb / WCVP herbaceous life form, dicots only.
- Regional unit = WCVP botanical country (level 3, 369 units; median area of the order of 10^5 km2). Climate = WorldClim 2.1
  mean over the unit's land cells (MAT, cold-month minimum, annual rainfall, their within-unit SD). Main regional analysis:
  units with at least 30 woody dicot species with a margin value; a restricted set with within-unit SD of MAT below 3 C.
- Species climate = mean over native botanical countries (as in paper-e/macro). Resolution is therefore coarse; all slopes
  per degree are attenuated by an unknown amount relative to site data, and this is stated with every estimate.
- Primary data layer: flora values. Predictions (image models, genus held out) only as a second layer and as replication.
- Intervals: regional fits by bootstrap over units and (for offsets) by leave-one-region-out; species fits by bootstrap over
  genera (families for family-level statements). Lineage: family and genus fixed effects; phylogenetic logistic regression
  (phyloglm, Smith & Brown tree) on a subsample as a check.

## H1. The margin-temperature rule holds across the regional floras of the world with one slope
Prediction: across botanical countries P of woody dicots rises with MAT, r > 0.7, slope 0.02 to 0.03 per degree C.
Test: weighted least squares of P on MAT over units (weights = number of species scored, capped), flora values.
Controls: rainfall, within-unit MAT heterogeneity, minimum species number 30 / 50 / 100, predicted layer as second estimate.
Support: slope positive with interval excluding zero and r > 0.7. Rejection: r < 0.5 or slope interval including zero.
Why: confirms known; the base for H2 to H5. Not surprising by itself.

## H2. Regional offsets exist and are a property of lineages, not of climate (settles an open dispute)
Prediction: at equal MAT the Southern Hemisphere extratropical units (Australia, New Zealand, southern Africa, temperate South
America) have P higher by at least 0.10 (equivalent to 3 C or more on the Wolfe scale). The dispute: is this evergreenness /
environment or lineage? My prediction: (a) the offset stays after rainfall, cold-month temperature and temperature seasonality
are added (climate does not explain it); (b) it shrinks by more than half when P is computed within families (each unit's P
standardised to a common family composition, or species-level model with family fixed effects), i.e. it is lineage composition.
Test: regional model P ~ MAT + region group (7 continental groups; and a Southern-extratropical indicator), then + climate
covariates; species-level linear probability model with and without family fixed effects, the Southern indicator's coefficient.
Support for "lineage": (b) true and (a) true. Support for "climate": offset falls by more than half with climate covariates.
Rejection of an offset: indicator below 0.05 with interval including zero.
Why it matters: the hemisphere offset is the main unexplained error of leaf-margin palaeothermometry.

## H3. Within genera the rule is much weaker than across the flora (contradicts the textbook adaptive reading)
Textbook: toothed margins are an adaptation to cold, evolving convergently (Viburnum). Prediction against it: the slope of
untoothed-probability on species MAT within genera (genus fixed effects) is less than one third of the slope across all woody
dicot species, and within families less than two thirds; most of the global relation is sorting of whole lineages.
Test: species-level linear probability model, woody dicots with flora margin: no effects / family effects / genus effects;
ratio of slopes with genus-bootstrap interval. Check with phyloglm. Check that the ratio is not an artefact of coarse ranges:
the same ratio for leaf area against rainfall (a trait known to respond within genera) as a positive control, and restriction
to genera whose species span at least 5 C of MAT.
Support: ratio (genus/overall) < 1/3 with upper interval < 1/2. Rejection: ratio > 2/3.
Why: tells palaeobotanists whether a fossil flora's margin share reads climate or lineage composition.

## H4. Herbs do not follow the rule
Prediction: among herbaceous dicots the regional slope of P on MAT is less than half the woody slope (Bailey & Sinnott 1916;
Royer 2012); a slope equal to the woody one would contradict the textbook restriction of the method to woody dicots.
Test: as H1 for herbs; difference of slopes with unit bootstrap; species-level model with growth form x MAT interaction.
Support: herb slope < 0.5 x woody slope, interval of the ratio below 1. Rejection: ratio interval includes 1.
Surprise if rejected: the method could be extended to herb-rich fossil floras; surprise if the sign reverses.

## H5. A whole-flora calibration moves palaeotemperature estimates by more than 1 C
Prediction: the inverse calibration (MAT as a function of P) from regional floras differs from Wolfe/Wing & Greenwood
(MAT = 30.6 P + 1.14) and from Peppe 2011 (MAT = 20.4 P + 4.6) by more than 1 C over P = 0.2 to 0.8, and regional calibrations
from the same data differ among themselves by more than 3 C at P = 0.5.
Test: ordinary and errors-in-variables (reduced major axis) regression of unit MAT on unit P, units with within-unit SD of
MAT < 3 C; predicted MAT at P = 0.2, 0.5, 0.8 with bootstrap intervals; the same per region group.
Support: difference > 1 C with interval excluding zero at two of the three P values. Rejection: all within 1 C.
Caveat fixed in advance: regional (gamma) floras against site (alpha) floras are not the same sampling unit; any difference
found is "regional floras against sites", and only the between-region differences within my own data are like for like.

## H6. Leaf margin is not the leaf trait with the most temperature information once lineage and growth form are fixed
Prediction: within families and growth forms (woody / herb), leaf size (log area) explains more of species MAT and of log
rainfall than margin does; compound leaves, acuminate apex ("drip tip"), hairy and leathery leaves each add less than margin.
Test: species-level regression of MAT (and log MAP) on each trait separately with family x growth-form fixed effects, on the
species that have all compared traits; partial R2 per trait with genus-bootstrap intervals; then all traits jointly.
Support: partial R2 of leaf area > partial R2 of margin for MAT, interval of the difference excluding zero. Rejection: margin
highest. Why: says which character a palaeobotanist or a trait-based climate model should weight.

## H7. Sign reversals: a leaf rule that holds in one region and reverses in another
Predictions (each rule's textbook sign in brackets): untoothed with MAT (+); leaf area with rainfall (+); leaf area with MAT
(+ where wet, - where dry: Wright 2017); acuminate apex with rainfall (+); compound with MAT (+) and with dryness (+);
hairy with dryness (+); leathery with dryness (+). I predict no rule except leaf area with MAT reverses sign between the
seven region groups; drip tips with rainfall hold in the tropics only.
Test: species-level slopes within families per region group (species assigned to the group that holds most of its range);
a "reversal" = two groups with opposite signs, both intervals excluding zero, after Holm correction over rules x groups.
Support for a reversal: as defined, and present in flora values alone. Otherwise: no reversal.
Why: a reversing rule would be the surprising class of result; a clean "none" bounds the claim.

## Feasibility questions to settle before the tests (not outcomes)
- Do floras state "entire" as readily as "toothed"? Check: share of woody dicots with a margin statement per flora source,
  and whether species without a statement are predicted (image layer) entire more often.
- Do coarse ranges attenuate slopes? Check: species confined to one botanical country against widespread ones.
- GBIF-derived species climate: use `obs_mat` of iNaturalist observations (already on disk) as the occurrence-based check.

## Addendum after the feasibility checks, written before any trait-climate relation was computed (20 Dec 2026)
Feasibility result (`out/feas_sources.tsv`, `out/feas_reporting.tsv`): floras state the margin for only 14 to 45% of the woody
dicots they describe, and an unstated margin is mostly an entire one. The photograph head (genus held out) calls 59% of woody
dicots with a stated margin untoothed and 84% of those in a flora without a statement (82% of those in no flora); within
families the difference is 0.09. Flora values alone therefore understate P in level, and the size of the bias may vary
between floras and hence with climate. AusTraits 7.0.0 holds an independent margin value for 12,300 Australian taxa.
Estimators fixed now, all reported:
- F: flora values only (as the brief requires). Level biased toward toothed; slope trusted only where the others agree.
- C: per botanical country, P = s x P(flora-stated species) + (1 - s) x P(unstated species), where s is the share of the
  country's woody dicots (WCVP) with a flora statement and P(unstated) is the share called untoothed by the photograph head
  among unstated species, corrected for misclassification (Rogan-Gladen, with the head's two error rates measured on species
  with flora values, genus held out). Assumes the error rates carry over to unstated species; checked by MAT band.
- C-d3: the same with the DINOv3 head. 
- A: AusTraits values for the Australian botanical countries, as an independent anchor for the Southern offset (H2).
- Species-level tests (H3, H6, H7): flora values; replicated with the photograph head on species without a flora value.
H5 (calibration) is the hypothesis most exposed to this bias: its verdict will rest on C, with F shown.
