# Form within species: across space and across years (written 21 Dec 2026, before any per-photograph score exists)

Data: 117 million iNaturalist photographs with BioCLIP 2 embeddings; 33 trait heads (each photograph scored by the head that never
saw its genus; head on all folds for genera outside training); sizes head; date and coordinates of each observation.
Unit: photograph. Outcome: probability of a trait value (or log size) of the photograph.

Three slopes per trait value k:
- A_k (among species): share of species with k against the mean annual temperature of the range, family effects (climlink S3, exists).
- S_k (within species, across space): outcome against the long-term mean temperature of the 2-degree cell, species fixed effects,
  year fixed effects, day-of-year terms, organ-in-view covariates (flowering score, fruiting score), clustered by cell.
- T_k (within species and cell, across years): outcome against the temperature anomaly of the cell in the 12 months to the end of
  the month of observation, species-by-cell fixed effects and year fixed effects (these absorb camera and platform drift), same covariates.
  Rainfall anomaly entered alongside.

Predictions (direction fixed here):
W1 Clines mirror rules: over trait values, S_k correlates positively with A_k (r > 0.3 = support; interval excluding 0).
W2 Plastic share: T_k correlates positively with S_k, with a slope below 1 (form follows the weather of the year in the direction of the cline, by less).
W3 Named contrasts, each as S and T:
   a toothed leaf margin: lower where and when warmer (Royer et al. 2009, within-species teeth);
   b leaf length and width (sizes head): smaller where hotter at low rainfall; larger in wetter years;
   c plant height: taller where warmer; taller in warmer years in cells with a mean below 5 C;
   d leaf hair: more where drier;
   e flower colour: pigmented (pink, purple, blue, red) against white: two-sided (literature mixed; Koski and Ashman 2015, Sullivan and Koski 2021).
Decision: a named contrast is supported when its sign is as predicted with p < 0.05 and it repeats with the same sign in two of three
regions (North America, Europe, rest). W1 and W2 by the correlation over all trait values with at least 0.5% mean probability,
interval by resampling cells.

Controls, fixed here:
P1 anomaly of the following year (lead) in place of the current one: T slopes should vanish.
P2 anomalies shuffled among years within cells.
P3 photographs restricted to the organ in view (flower traits: flowering score >= 0.4; leaf traits: all) and to one photograph per observation (position 0).
P4 observer fixed effects in place of nothing, for observers with >= 50 photographs (who photographs changes with place).
Validity: where an observation carries an observer annotation of the trait, the within-species agreement of score and annotation (if those annotations can be matched; otherwise stated as not checked).
Known weakness, stated in advance: scores of a head trained on species-level labels carry mainly species identity; within-species
differences may reflect how a plant is photographed. S slopes are therefore read as suggestive; the T design with species-by-cell and year effects is the test.
Everything is reported, also if nothing holds.

Post hoc, added 21 Dec after the first results (wet years and wet places: larger leaves, taller): the score may follow the scene
(lush background) instead of the plant. Check: the same fits on close-ups only (organ head: habit < 0.15 and other < 0.3) and on
leaf close-ups (leaf >= 0.5). If the leaf-size and height effects of rain keep sign and most of their size there, scene is the less likely reading.

## Validity check against TRY single measurements (added 22 Dec 2026, after the main results, before any TRY-by-cell value was computed)
TRY 7 single measurements (error risk <= 4) with coordinates of plant height (vegetative, generative), leaf length, leaf width and leaf area,
log scale, mean per species and 2-degree cell. Photograph size scores: mean per species and cell (cells with >= 5 photographs).
Test: species fixed effects, score mean on measured mean, weighted by nothing, clustered by species; species with >= 2 cells in both.
Pairs: height~height; leaf_length~leaf length; leaf_width~leaf width; leaf_length + leaf_width ~ leaf area.
Support: positive slope with p < 0.05 for height and for at least one leaf measure. Reported also as the within-species correlation.
A null here means the within-species results stay score differences without a measured counterpart.

Post hoc, added 22 Dec 2026 before the run (after a review found that scores of flower and fruit characters, which a plant
cannot change within a year, also respond to past-year rainfall, also on leaf close-ups; median |effect| 0.0023 within-group sd
against 0.0048 for leaf size, height, leaf hair, texture, margin and branching):
X1 specificity. Negative-control set R, fixed here: all values of corolla_shape, flower_colour, flower_position, fruit_colour,
fruit_shape, fruit_type, inflorescence, and size:fruit_length, fruit_width, seed_length, n_stamens, n_petals, n_sepals, n_seeds,
n_styles, n_carpels, n_ray_flowers. The first five principal components of the standardized R scores (from a random sample of
3 million photographs) enter the across-years model as covariates (variant T_fx; on leaf close-ups T_leaf_fx).
Reading, fixed here: if leaf length, leaf width and height keep the sign of their rainfall slope with p < 0.05 and at least half
of its size, part of the response is specific to these scores beyond the shift shared with fixed characters. If they lose more
than half, the response is reported as one shared shift of appearance and no single trait is named as responding.
Either outcome is reported.
