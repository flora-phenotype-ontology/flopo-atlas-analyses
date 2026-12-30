# Hypotheses (written 20 Dec 2026 before any outcome analysis)

Seen so far: the marginal counts of states per trait in the flora table (to know which traits exist), the earlier reports
(macro, climq), column names. No cross-tabulation, ordination, or regional comparison has been run.

Common definitions
- Species = accepted WCVP species with flora values. "Form" of a species = its states in the categorical traits of the
  flora table (26 traits; organ-absence rows used only where the absent state has at least 1,000 species: petiole, spines).
  Where a flora allows several states, the first analysis uses all allowed states (fuzzy coding); a check uses species with
  one state only.
- Missing values are not at random. Three treatments, all reported: (a) complete cases on fixed trait sets (several sets,
  chosen by coverage alone, fixed before results: the k traits with most species for k = 4, 6, 8); (b) pairwise-complete
  statistics; (c) within one flora source only (Flora of China; Flora of North America; World Flora Online texts), so that
  writing conventions are constant. Replication on a curated layer (GIFT, AusTraits) where a trait overlaps, and with the
  predicted layer only as a sensitivity check.
- Lineage: family (and genus where stated). Intervals: bootstrap over genera (families for between-family statistics).
- Climate zone of a species: the WCVP climate description (wet tropical, seasonally dry tropical, subtropical, temperate,
  desert or dry shrubland, subalpine or subarctic, montane tropical). Region: WCVP continents and level-2 regions (native).

## H1. Categorical morphology has more independent axes than the size spectrum, and one of them is reproductive
- Prediction: after the axis that coincides with plant size and woodiness, at least two further axes are stable and are
  not explained by height, leaf area and seed length (R2 below 0.2 each); at least one is carried by flower and fruit
  traits. Effective dimensionality (participation ratio of the eigenvalues of the association matrix) exceeds that of the
  size traits and exceeds a null in which each trait is permuted among species.
- Test: indicator matrix of states; correlation matrix from pairwise-complete species; eigen-decomposition (equivalent to
  MCA on pairwise-complete data); regularised iterative MCA (missMDA algorithm, own implementation) on species with at
  least 8 traits as a second method; number of axes above the 95th percentile of a permutation null (parallel analysis);
  stability = congruence of loadings across 200 genus bootstraps and between two halves of the families. Regression of
  species scores on log height, leaf area, seed length, flower size. Share of each axis that lies between families.
- Unit: species; n expected 50,000-100,000.
- Support: at least 3 axes above the null with split-half congruence above 0.8, of which at least one has R2 < 0.2 on the
  size traits and its top loadings on flower/fruit traits. Rejection: at most two stable axes, or all stable axes have
  R2 > 0.5 on sizes.
- Why it matters: the two-axis spectrum is the standard summary of plant diversity; regional work says flowers add an
  axis, never tested globally or on categorical form.

## H2. Vegetative and reproductive form combine freely within lineages (modularity); "forbidden forms" are almost all
within one organ system. Contradicts the whole-plant-strategy expectation that reproductive and vegetative traits are
coordinated.
- Prediction: within families, association between a vegetative trait and a reproductive trait (bias-corrected Cramer's
  V, permutation within family) is several times weaker than between two vegetative or two reproductive traits; the share
  of possible state pairs that are significantly under-represented (observed/expected below 0.5, FDR 5%, null = states of
  one trait permuted among species of the same family that have both traits recorded) is lower for cross-system pairs.
  The share of the possible combinations that is occupied is small overall (a few percent), but most of the emptiness is
  explained by the within-family null (occupied/expected under the null above 0.8).
- Test: all trait pairs; observed joint counts against 200 within-family permutations (and within-genus as a stricter
  null); number of distinct full combinations on complete-case sets against the same null and against a null permuting
  across all species. List the forbidden pairs; replicate each in a second source (split: Flora of China against all other
  sources; species disjoint) and in the curated layer where both traits exist.
- Unit: species pairs of traits; species with both traits recorded.
- Support for modularity: median within-family V of cross-system pairs at most one third of within-system pairs, interval
  excluding equality, in both source halves. Rejection: ratio above two thirds.
  Support for "constraint beyond lineage": occupied combinations below 0.8 of the within-family null expectation with an
  interval excluding 1, replicated. Rejection: at or above 0.95.
- Why: if form space is the product of independent organ modules, the low dimension of the functional spectrum is not a
  property of plant form in general.

## H3. Unrelated families shift their form in the same direction in the same climate (convergence), but the shift is
small against lineage
- Prediction: for families present in two or more climate zones, the deviation of a family's state frequencies in a zone
  from the family's own mean correlates positively between different families in the same zone (mean r > 0) and
  negatively or not at all between different zones. Lineage explains several times more variance of form than climate
  zone. Textbook expectation (Schimper; Cody and Mooney): strong convergence. My expectation: mean same-zone r between
  0.05 and 0.3; variance share of zone below one fifth of that of family.
- Test: family x zone units with at least 20 species per trait; vectors of state frequencies, centred within family;
  convergence index = mean correlation of centred vectors between different families in the same zone minus the same
  between zones; permutation of zone labels within family (1,000); bootstrap of families. Controls: within one flora
  source (Flora of China alone; World Flora Online alone), because a flora's wording is confounded with its region;
  growth form fixed (woody only; herbs only), because zone changes the growth-form mix; replicate in two halves of the
  families, and in the Old World against the New World (convergence between hemispheres: family A in zone X in the Old
  World against family B in zone X in the New World). Variance partition by a linear probability model per state with
  family and zone.
- Support: index > 0 with permutation p < 0.01 in each single-source analysis and between hemispheres. Rejection: interval
  includes 0 within sources.
- Why: a single number for how repeatable plant form is across the flora does not exist.

## H4. The space of forms is saturated: newly described and narrow-ranged species fall inside it
- Prediction: species described after 1950 (year of the basionym in WCVP) carry no more new trait combinations, and are
  no farther from their nearest earlier-described neighbour, than a random species of the same family with the same
  recorded traits in the same source. The accumulation of distinct forms with number of species follows a concave curve;
  the true order of description lies ABOVE the random order early on (distinct forms were described first) and the rate
  of new forms among species described after 2000 is at or below that of random species. Same for single-country
  species against widespread ones.
- Test: complete-case trait sets (k = 4, 6, 8); novelty of a species = 1 if no earlier-described species has its
  combination; null = year permuted within family x source (500 permutations); logistic model of novelty on description
  decade with family and source fixed effects; nearest-neighbour Hamming distance to earlier species. Range size: number
  of WCVP level-3 areas (1 against 5 or more), same family and source.
- Support for saturation: ratio of new-form rate (after 1950, against the permutation null) between 0.9 and 1.1 or below.
  Rejection: above 1.2 with interval excluding 1, in two sources.
- Why: about 2,000 plant species are described each year; whether they are new forms or more of the same is unknown.

## H5. Tropical floras pack more species into the same form space (packing, not expansion)
- Prediction: at equal numbers of species (rarefaction to the same n), the number of distinct forms and the mean pairwise
  distance of form are no higher in wet tropical species than in temperate species (ratio 0.9-1.1 or below), although
  the wet tropics hold several times more species. The alternative, that tropical diversity extends the space (ratio
  above 1.2), is what a niche-expansion view predicts. Lamanna et al. found packing for trees with three traits.
- Test: species by WCVP climate zone and by continent; rarefaction (500 draws) of distinct combinations on the fixed
  complete-case sets and of mean pairwise Gower distance on pairwise-complete traits; the same for sizes (hull volume of
  height, leaf area, fruit length). Controls: within one source (Flora of China spans tropical to alpine; World Flora
  Online alone); within growth form; rarefaction of genera and of families (one species per genus) to separate packing
  within lineages from number of lineages; curated layer replicate (GIFT) on its traits. Estimate of total packing =
  species per occupied form at the full (unrarefied) flora, by zone, with coverage stated.
- Support for packing: rarefied ratio tropical/temperate at or below 1.1 in every single-source analysis. Expansion:
  above 1.2 in every one. Otherwise undetermined.
- Why: whether the latitudinal diversity gradient is a gradient of form at all is unsettled.
