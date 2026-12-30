# Hypotheses (written 20 Dec 2026 before any outcome was looked at)

What I had seen when writing this: numbers of species per trait in the flora table, the columns of the species tables, the
earlier island summary (`island.json`: about 200 island endemics; height, growth, annual differences) and Supplementary
Note 12. No island, herbivore or latitude result on spines or flower colour.

Common definitions (fixed now):
- Species range = native WCVP botanical countries (not introduced, extinct or doubtful).
- Oceanic islands (never joined to a continent or isolated for tens of millions of years with a disharmonic flora): the list
  O in `01_build.py` (Hawaii, Galapagos, Canaries, Madeira, Azores, Cape Verde, Mascarenes, Seychelles are kept apart as
  continental fragments, Juan Fernandez, Polynesia, Micronesia, Fiji-Samoa-Tonga, Norfolk, Lord Howe, Kermadec, subantarctic
  islands, St Helena, Ascension, Tristan, Bermuda, Socotra kept apart as continental). Large old fragments (Madagascar,
  New Zealand, New Caledonia) are a second class "fragment". Continental-shelf and other islands (Britain, Japan, Borneo,
  Sri Lanka, Taiwan, Tasmania, the Antilles, ...) are a third class "continental island". Mainland = no island unit at all.
- Island endemic = all native botanical countries in one island class. Mainland species = none of its countries an island.
- Lineage control: contrasts within genus (primary) and within family (secondary). Intervals: bootstrap over genera (or
  families when the contrast is within family).
- Flora control: for traits that floras state only when marked (spines), the outcome is "a positive statement" among
  species that the same source describes (at least 5 statements on vegetative organs), with source as a stratum and the
  number of statements of the species as a covariate. Results are given first with flora values, then with curated
  values (GIFT, AusTraits, TRY) and with image predictions as separate replications, never pooled into the first.
- Placebo for island tests: the same contrast for a trait with no island expectation (leaf arrangement or leaf apex) and a
  permutation of the island label within genus.

## H1. Island plants have lost spines (textbook; disputed)
Prediction: endemics of oceanic islands are spinescent less often than mainland congeners; weaker or absent on
continental islands, which had large herbivores.
Test: within-genus difference in the share of spinescent species (island minus mainland), genera with both; conditional
(Mantel-Haenszel) odds ratio stratified by genus and source; the same within family.
Support: odds ratio below 1 with the 95% interval excluding 1, in flora values, and the same sign in one other layer.
Rejection: interval inside 0.67 to 1.5 (no loss larger than a third), or above 1.
Why it matters: the loss of defence is the most cited part of the island syndrome and the reason given for the
vulnerability of island floras to introduced herbivores; the two largest tests disagree and neither controlled lineage.

## H2. Insular woodiness (positive control)
Prediction: within genera, oceanic-island endemics are woody (shrub or tree) more often than mainland congeners.
Test and criteria as H1 with habit. If this fails, the island contrasts here cannot detect a known effect and H1, H3 and H4
are undetermined rather than rejected.

## H3. Island flowers are white or green, small and radially symmetric
Prediction: within genera, oceanic-island endemics have white or green flowers more often, blue or purple flowers less
often, smaller flowers (diameter or petal length) and no more red flowers than mainland congeners (alternative: more red,
because birds and lizards replace insects on islands).
Test: within-genus differences in colour shares (a species counts for a colour if the flora allows it), log10 flower size;
conditional odds ratios. Colour from flora values first; photograph predictions as replication.
Support: white-or-green odds ratio above 1 and blue-or-purple below 1, intervals excluding 1. Rejection: intervals inside
0.8 to 1.25. Size: difference below 0 with interval excluding 0; rejection if the interval lies within +-0.05 log10 (12%).
Why: Hetherington-Rauth & Johnson found no general size reduction on Pacific islands; colour has no global test.

## H4. Island plants have larger seeds and more fleshy fruits
Prediction: within genera, seed length is larger in oceanic-island endemics (Kavanagh & Burns: 40 pairs); fleshy fruits
are more frequent within families (bird dispersal as a filter; contrast within family because fruit type rarely varies
within genera).
Support: seed-length difference above 0, interval excluding 0. Rejection: interval within +-0.03 log10 (7%).

## H5. Spinescence follows large mammal herbivores, and extinct faunas better than living ones
Prediction: a species is spinescent more often the more large herbivore species (PHYLACINE 1.2, herbivores of 10 kg or more;
megaherbivores of 1,000 kg or more separately) its native botanical countries hold, with family, flora source, number of
statements, growth form where known, aridity (log rainfall) and temperature in the model. Legacy: present-natural richness
(ranges without human-caused extinctions) predicts better than current richness, and the richness lost (present-natural
minus current) has a positive effect of its own at fixed current richness.
Test: logistic regression with family and source fixed effects, errors clustered by genus; region-level check: share of
spinescent species per botanical country (within-family standardised) against herbivore richness, with a continent
block bootstrap. Replication: Old World against New World plus Australia separately (the faunas that survived against those
that were lost); curated spinescence as second layer.
Support: positive coefficient of present-natural richness with interval excluding 0 on both hemispheres' subsets, and
lost richness positive at fixed current richness. Rejection of the legacy: lost richness coefficient at or below 0 with an
interval excluding the size of the current-richness coefficient. Rejection of the whole: richness coefficient at 0 once
rainfall and family are in the model.
Why: tested on African woody plants, Neotropical trees and one legume clade (2,686 species); never across all families.
A failure at whole-flora scale, or a legacy outside the Neotropics, would both be news.

## H6. Flower colour and form follow the pollinator climate
(a) White or yellow flowers become more frequent with latitude within families (fly pollination at high latitude):
logistic regression of white, yellow (each) on absolute latitude with family and source fixed effects and rainfall
(Note 12 showed white with wet and yellow with dry ranges, so rainfall is held fixed); blue or purple as the bee
counterpart. Support: positive latitude coefficient for white and for yellow with intervals excluding 0, on at least
two continents separately. Textbook expectation contradicted if blue or purple, not white or yellow, rise with latitude.
(b) Red and tubular flowers are more frequent where specialised flower birds are rich: within family, red (and tubular
corolla) against the number of hummingbird, sunbird and honeyeater species recorded in the country (GBIF species counts
per country, an open proxy), and the contrast New World against Europe and temperate Asia within genera shared by both.
Support: positive coefficient, interval excluding 0, and red share in shared genera higher in North America than in
Europe. Rejection: interval inside +-10% of the odds.
Why: both are textbook statements built on regional floras of hundreds of species.

## Order of work
Build tables; H2 first (control); then H1, H3, H4; then H5 (needs PHYLACINE download); then H6. Every test is reported.

## Notes added after the tests started (nothing above was changed)
- The island sentence above is garbled. The lists in `01_build.py` are what was used: oceanic = volcanic islands and atolls
  never joined to a continent (Hawaii, Galapagos, Macaronesia, Mascarenes, Comoros, Polynesia, Micronesia, Fiji to Vanuatu,
  Juan Fernandez, St Helena, Ascension, Tristan, Bermuda, Norfolk and Lord Howe, Kermadec, subantarctic islands, Gulf of
  Guinea islands and others); fragment = Madagascar, New Zealand with Chatham and Antipodes, New Caledonia, Seychelles,
  Socotra; continental island = shelf and other islands. The lists were written before the outcome tables existed.
- Flower symmetry was dropped from H3: the flora statements give it for under 1,500 species, and Wang et al. 2023 covered it.
- Errors in H5 and H6 are clustered by WCVP level-2 region (52 regions), which is wider than the genus clustering written
  above because herbivore and bird richness vary by region; genus-clustered errors are kept in the tables.
- Post hoc additions are marked "post hoc" in the scripts and the report: Africa alone and South America alone for H5;
  islands with and without native large browsers; the error rates of the photograph head by island class and continent.
