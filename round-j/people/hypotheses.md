# People and flower size: tests fixed before new outcomes (27 Dec 2026, 23:10)

Known when this was written: the pilot tables `../out/j8.tsv`, `../out/j8b.tsv` and the size rows of `../out/j9.tsv`
(the categorical rows of j9.tsv were not inspected), the paper-i attention results (hypotheses.md there), the literature
summaries. Not yet looked at: any attention measure joined to use, Duke, the food checklist, Grossenbacher's data against
our traits, areas, latitudinal extent, islands, printed low/high values, any tree-based contrast.

Common model unless said otherwise: species is the unit; genus fixed effects (genera with >= 2 species in the test);
controls native botanical countries (log2, squared), absolute latitude (and squared), mean annual temperature, log
precipitation, source-flora dummies (floras with > 500 species), WCVP life-form dummies (> 300 species); errors clustered
by family. Sizes per doubling. "Holds" = same sign and |z| >= 3; "weak" = 2 <= |z| < 3; "absent" = |z| < 2.
All effects on a 0/1 outcome are given as a share of the mean rate of the outcome.

## A. Use (World Checklist of Useful Plant Species 2020)

A0 (artefact of printed values, both A and B). Floras print a range (low to high); the species value is built from
it. If well-known or widespread species simply get wider printed ranges, the effect should sit in the upper value
only. Test: repeat with the printed low value and the printed high value separately, and with the number of statements
in the model. Rule: the result stands only if the low value alone gives the same sign with |z| >= 3.

A1 Attention. (a) Add specimens (log2 n+1, and squared), photographs (same), Wikipedia languages (log2 n+1; 0 when no
entry), year of description, tip in the GenBank tree. Size effect on any use and on medicine, before and after.
Rule: "use is attention" if every size effect falls below |z| 2 or loses more than two thirds of its size;
"use beyond attention" if height, fruit length and petal length keep |z| >= 3 and more than half of the effect.
(b) Reverse: effect of size on photographs and on specimens with and without the use flags (10 categories) in the model.
Caveat fixed now: attention is partly a consequence of use (crops are collected and photographed), so (a) over-corrects
and (b) under-corrects; the two bound the answer.
(c) Stratum with no attention: species with zero photographs and species with <= 5 specimens; is size still related to use?

A2 Abundance and availability. Specimens as the abundance proxy (in A1), plus summed area of native countries and
latitudinal extent instead of the country count. Also: the effect within species of one botanical country only.
Rule as A1.

A3 Utility: sharp contrasts, fixed now. An organ is "relevant" if it is plausibly the thing used, "irrelevant" if not.
- S1 flower size (petal length; flower diameter second) -> medicine, among species with no environmental (ornamental) use recorded.
- S2 flower size -> materials, same exclusion.
- S3 flower size -> poison, same exclusion.
- S4 leaf length -> human food, in species whose flora fruit type is fleshy (berry, drupe, pome), where the fruit is the likely food.
- S5 all organs jointly (height, leaf length, fruit length, petal length in one model, common species): does petal
  length keep an effect on medicine at equal height, leaf and fruit? This separates "conspicuous flower" from "large plant".
- Relevant pairs for comparison: height -> materials, fruit length -> human food, petal -> environmental use.
Rule: apparency (people use what is conspicuous) is supported only if S1 and S5 hold (|z| >= 3). If the irrelevant
pairs are absent while the relevant ones hold, the pattern is utility. If S1 holds but S5 does not, it is plant size.

A4 Continents and categories. Species native to one continent only (WCVP level 1); 7 size traits x 10 use categories + any
use, and the 5 main sizes x continents for any use and medicine. Report number of tests, number beyond |z| 3 and 2,
number expected by chance, number with the pilot sign. Placebo fixed now: all states of leaf apex and of leaf base with
>= 800 species (no plausible bearing on use or on conspicuousness). Rule: placebo passes if its share of |z| >= 3 is
no more than 3 times chance and far below the share for sizes; if the placebo states show effects as often as sizes,
the model is leaking (some uncontrolled difference between used and unused species).

A5 Categorical traits. All states with >= 800 species, any use and medicine, full model with and without attention.
Benjamini-Hochberg at 5% over all state x outcome tests. Named in advance: flower colour (coloured against green/brown),
spines, leaf and stem hairs, fruit type (fleshy against dry), life span, habit. No latex trait exists in the table.

A6 Phylogeny. Smith & Brown tree (GBMB), independent species pairs within genera (pairs of tips paired from the tips
upward, so no branch is used twice); within pairs, difference in use against difference in size, with the difference in
log range as covariate; sign test and regression through the origin. Rule: holds if same sign and |z| >= 3 for height,
weak accepted for flower traits (fewer pairs).

A7 Independent lists. (a) Medicine: Duke's ethnobotanical database (USDA, CC0; compiled from other books than MPNS):
species with an ethnomedical record. Test in all species, and in species that WCUP does NOT list as medicinal
(pure replication; small). (b) Food: World Checklist of Food Plants 2026, species that came from Food Plants
International and are absent from WCUP 2020, against congeners in neither list. Rule: replication if height and fruit
length have the pilot sign with |z| >= 3 in the new-species tests; petal length weak or better.
(c) Dose: among used species, number of use categories against size (expected positive if the same force).

## B. Flower size and range

B0 = A0 for range: low and high printed value separately; number of statements and sources in the model. Widespread
species should get wider printed ranges (high up, low down); if petal low value alone still goes with smaller range the
result is not a printing artefact. Also all sizes: does the printed span (high - low) rise with range?

B1 Is small flower a proxy of selfing here? Grossenbacher 2015 mating systems (20 genera; s, o, mixed). (Moeller 2017
Dryad file could not be downloaded: needs a token; not done unless obtained otherwise.)
(a) within their genera, selfers have smaller petals in our table (expected; rule z <= -2 given few species; else the proxy is unsupported).
(b) with our range measures, selfers have more native countries than outcrossers within genus (their result). 
(c) in their genera, petal length against range in our data: sign negative.
(d) if another open table of selfing ability is obtained (e.g. Razanajatovo 2016 supplement), same (a) and (b).
Rule: "proxy of selfing" may be written only if (a) holds. If (a) fails, B is reported as a flower-size result with
no mating-system reading.

B2 Range measures: native countries (pilot), summed area of native countries (WGSRPD level-3 polygons), latitudinal
extent (span of centroids of native countries, degrees; and log of span+1), number of level-2 regions. Rule: robust if
petal length negative with |z| >= 3 on countries and area and at least weak on extent.

B3 Simple explanations.
- size scaling: petal with height and leaf length in the model (pilot: stronger). Relative flower size reported too.
- life span from floras (annual against perennial) and life form in the model; within annuals; within perennials.
- hybrid-rich or apomictic genera removed (fixed list: Taraxacum, Hieracium, Pilosella, Rubus, Alchemilla, Sorbus,
  Crataegus, Cotoneaster, Amelanchier, Limonium, Potentilla, Poa, Antennaria, Boechera, Calamagrostis, Erigeron,
  Ranunculus, Rosa, Salix, Quercus, Citrus).
- wind-pollinated families as control (Poaceae, Cyperaceae, Juncaceae, Fagaceae, Betulaceae, Juglandaceae,
  Casuarinaceae, Myricaceae, Nothofagaceae, Typhaceae, Restionaceae, Pinaceae and other conifers if present):
  expected no effect of "petal length" on range; reported with its n, a null on few species decides nothing.
- floras: effect per source flora with a test of heterogeneity; Flora of China and Flora of Central Africa nulls:
  check (i) share of single-country species and spread of range within genera in each flora, (ii) whether China's
  botanical countries are unusually large (range coarse), (iii) effect for FoC species on area instead of count.
  No explanation will be written unless one of these shows a clear difference.
- number of flowers: Goodwillie 2010 says display = size x number carries outcrossing. Test petal x number: both in
  the model; expected petal negative, number positive (pilot) -> display does NOT behave as one variable. Reported as is.

B4 Latitude and islands. (a) interaction petal x absolute latitude (linear, centred), one test; pilot bands suggest
strongest > 40 degrees but not monotone; rule |z| >= 3 for "steepens with latitude". (b) Island endemics (all native
countries in a hand list of island units fixed in `b0_islands.txt` before the outcome) against mainland congeners:
Baker's law predicts smaller flowers on islands. Outcome petal length; controls latitude, climate, life form, source.
(c) species that reach islands and mainland against mainland-only congeners at equal mainland range.

B5 Phylogeny as A6: difference in log range against difference in petal length within independent pairs.

B6 Link to attention. Within genera: effect of petal length on photographs with and without range in the model
(total and direct effect); product of (petal -> range) and (range -> photographs) = the part of attention lost
through small range. Plain statement: in genera, top against bottom fifth of flower size: mean countries, share
photographed, photographs per country. Question fixed: are the species with most photographs per unit range the
small-ranged ones? Rule: reported as numbers, no threshold.

## Number of tests
Primary tests: A1a (3 sizes x 2 outcomes), S1-S5, A7a, A7b, B0 (petal low), B1a, B2 (3 measures), B4a, B4b, B5 = about
22. Everything else is descriptive and is counted in the tables.
