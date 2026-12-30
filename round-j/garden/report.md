# Planting or climate: which step rebuilds the form-temperature relation of introduced plants

Garden round of paper-j, 27 Dec 2026. Plan written first: `hypotheses.md` (the additions made while building tables are
marked there). Every number below names its table in `out/`. Units are botanical countries ("regions") and species;
intervals are 95% from resampling whole regions or whole WCVP level-2 regions ("blocks"), never records.

## Finding in one sentence
Among alien species that people grow in a region, those that have established there follow the regional temperature in
their form as steeply as the native flora, while those that stay in gardens follow it about three fifths as steeply; so
planting supplies most of the rebuilt relation and establishment adds the rest, and within one species establishment is
more likely where the regional temperature is closer to the temperature its form predicts.

## What changed against the pilot
The pilot counted the species of a list that spans several botanical countries (whole USA, Brazil, Australia) in each of
them. Such lists made up more than half of the pilot's species-by-region pairs (483,628 against 226,360 pairs without
them; `log/b_h1.log`) and flattened the grown-only slope by construction. With lists of one botanical country only, the
grown-only slope rises from 0.100 to 0.137 and the planting share from one half to three fifths (`out/h1_slopes.tsv`, rows 1-2).
The pilot's "half and half" does not stand; "planting about three fifths to two thirds, establishment the rest" does.

## Verdict per hypothesis

| Hypothesis | Verdict | Key numbers (slope of regional mean form index per C) | Table |
|---|---|---|---|
| Base case, 187 regions | gap holds | grown only 0.137, grown and established 0.227, native 0.212; gap 0.090 (blocks 0.055 to 0.121) | `h1_slopes.tsv` |
| H1a indoor growing explains it | not supported | botanic gardens removed: 0.158 against 0.241, gap 0.083 (0.047 to 0.119), 167 regions; garden, farm and lawn surveys only: gap 0.108 (0.064 to 0.151), 41 regions; tropical-biome species in regions below 12 C dropped: gap 0.079 (0.048 to 0.105) | `h1_slopes.tsv` |
| H1a, weakest source type | mixed | floras and checklists only: gap 0.041 (0.008 to 0.076), below the 0.05 set in advance; these sources often include naturalised plants | `h1_slopes.tsv` |
| H1b lists explain it | not supported, one weak cell | 3-10 lists: 0.094; more than 10 lists: 0.114; species on 2+ lists: 0.096; equal numbers: 0.082; regions with 1-2 lists: 0.028 (-0.017 to 0.116), 30 regions | `h1_slopes.tsv` |
| H1b temperature at the list's own coordinates | gap holds | 892 list locations in 135 regions: 0.184 against 0.277, gap 0.093 (regions resampled 0.073 to 0.115) | `h1b_points.tsv` |
| H1c status in WCVP is the cause | not supported; dose-response | GloNAF naturalised against no alien record in either source: gap 0.105 (0.072 to 0.140), 160 regions. Same 67 regions: neither source 0.115, WCVP only 0.191, naturalised 0.221, invasive 0.313, native 0.224 | `h1c_glonaf.tsv`, `fig_status.tsv` |
| H1d kind of species explains it | not supported | within family gap 0.072 (0.048 to 0.097); within genus 0.042 (0.026 to 0.057); woody 0.135; not woody 0.084; species with no native country on the continent 0.108 | `h1_slopes.tsv` |
| H2 within species | supported, small | per 5 C of form mismatch the chance of being established falls by 3.4 points of a mean of 26 (z -7.1, two-way clustered; blocks -4.3 to -2.4); home mismatch 10.4 points; placebo -2.1 (-2.7 to -1.4) | `h2_within.tsv`, `h2_placebo.tsv` |
| H3 "half and half" | not supported as worded | planting share (grown only / established) 0.60 (blocks 0.54 to 0.71); without botanic gardens 0.65 (0.58 to 0.76); within genus 0.45 (0.36 to 0.58) | `h3_decomp.tsv` |
| H4 time tells filtering from recent planting | mixed, mostly not supported | long-grown, never established species have a flatter slope (0.096 against 0.153, difference -0.057, blocks -0.099 to -0.015, 52 regions), but the test set in advance (form mismatch of grown-only pairs, before 1900 against from 1990) gives +0.17 C, z 1.1 | `h4_time_slopes.tsv`, `h4_time_mismatch.tsv` |
| H5 rain | fails for form | grown only 0.037, established 0.072, native 0.154; gap 0.034 (0.015 to 0.059) vanishes within genus (0.003, -0.008 to 0.015); within species the form term lies inside its placebo | `h1_slopes_rain.tsv`, `h2_within_rain.tsv`, `h2_placebo_rain.tsv` |
| H6 what planting does | descriptive | random planting 0.00; planting by home temperature class alone 0.106; observed grown only 0.137; established drawn by home class alone 0.191; observed established 0.227 | `h6_null.tsv` |

## Results in detail

### 1. Simplest explanations (H1)
Data: 226,360 pairs of an alien species and a region where it is on a cultivation list (28,480 species, 219 regions;
13.5% listed by WCVP as introduced there; `log/b_h1.log`).

(a) Indoor growing. WorldCuP has no indoor flag; the guide (`dl/worldcup_extra/WorldCuPGuide.pdf`) names only the type of
reference. Botanic gardens and arboreta alone give the same gap as the other sources (0.101 against 0.083). Removing
them raises the grown-only slope from 0.137 to 0.158, so indoor and collection growing accounts for about 0.02 of the
pilot's shortfall, not for the gap. Nursery catalogues: 0.090 (0.048 to 0.127); sources restricted to trees, woody plants
or crops: 0.070 (0.042 to 0.094). The crude upper bound (15% of grown-only pairs are tropical-biome species in regions
below 12 C; dropped) leaves 0.079. All in `out/h1_slopes.tsv`. Floras and checklists alone give 0.041, under the threshold;
I report this as the one source type where the result is weak.

(b) Lists. The gap is present with few or many lists per region except in the 30 regions with one or two lists, for
point lists (0.111) and polygon lists (0.041, 0.007 to 0.093; 88 regions), and at the lists' own coordinates. Within a
botanical country the grown-only assemblage follows the temperature of the list location (0.166 per C, `out/h1b_points.tsv`,
row "within botanical country"): gardeners plant to the local climate at a finer grain than the botanical country.
Post hoc checks (`out/h1_posthoc.tsv`): regions below 0 C dropped (Greenland is a high-leverage point) 0.108; medians
0.080; species weighted so that widespread species cannot dominate 0.069 (0.042 to 0.099).

(c) Status. GloNAF 2.02 (open, CC BY) agrees: in GloNAF-covered regions 56% of grown species that WCVP calls introduced
are naturalised in GloNAF (16,934 of 30,315 pairs, `log/c_status.log`). Species WCVP lists but GloNAF does not (casuals
and gaps of either source) sit in between (gap 0.068, 0.029 to 0.099), naturalised species reach the native slope, and
invasive species exceed it. The order grown < recorded < naturalised < invasive holds within genus too
(0.031, 0.055, 0.079, 0.141; `out/h1c_glonaf.tsv`).

(d) Species pool. The gap is present within families and genera, in woody plants, perennial herbs and annuals, and for
species with no native country on the continent (the paper's rule). In annuals the grown-only slope is negative
(-0.025; 76 regions). Home temperature of the species shows the same two steps (0.375 against 0.504, native 0.732), so
most of what both steps do is choice by climate of origin; form beyond home temperature: 0.034 against 0.089.

### 2. Within species (H2)
116,033 pairs of 4,367 species that are grown in several regions and established in some of them, 218 regions
(`out/h2_within.tsv`, model M4). With species effects and region effects, home-temperature mismatch and rain mismatch in
the model, each 5 C between the form index and the regional temperature lowers the chance of being established by 3.4
percentage points (13% of the mean chance of 26%); 5 C of home mismatch lowers it by 10.4 points. The form term keeps
its size without botanic gardens (-3.2), with GloNAF naturalisation as outcome (-2.6), on continents without native
range (-3.9), in woody and other plants, in cool and warm regions, and when regional temperature is interacted
flexibly with home temperature, native minimum and maximum, native latitude, home rain, range size and WCVP climate
class (-2.5, z -5.7; post hoc, `out/h2_extra.tsv`).
Placebo: with the form index shuffled among species of the same family and the same 2.5 C home class, the term is
-2.1 (-2.7 to -1.4) (`out/h2_placebo.tsv`); the observed -3.4 lies outside. So about three fifths of the form term is
what any member of the family from that home climate would show, and two fifths belongs to the species' own form.
The mismatch of the genus mean and of the species each carry a part (M16, `out/h2_extra.tsv`).
A signed version (too cold against too warm) cannot be estimated with species and region effects: the signed
difference is absorbed by them. Split by regional temperature the term is -4.2 below 15 C and -2.9 above (M11).

### 3. Decomposition (H3)
Slopes over the same 187 regions (`out/h3_decomp.tsv`, `out/fig_steps.tsv`): planting at random 0; grown only 0.137; all grown
aliens 0.156; grown and established 0.227; native 0.212. Share supplied at planting: 0.60 (grown only / established;
blocks 0.54 to 0.71) or 0.69 (all grown / established). Without botanic gardens 0.65; northern hemisphere 0.58,
southern 0.60 (31 regions); leaving out one continent 0.58 to 0.62. Within genera the planting share is lower, 0.45
(0.36 to 0.58): among close relatives, establishment does relatively more.
Two limits. Within continents (continent means removed) the gap shrinks to 0.053 (blocks 0.006 to 0.098) and is not
distinguishable from zero within genus (0.020, -0.000 to 0.045). And the paper's lead number refers to all species WCVP
lists as introduced: their slope here is 0.167 (79% of native, matching the paper), because introduced species that are
on no cultivation list of the region have a flatter slope (0.143) than those that are grown and established (0.227).
All grown aliens together (0.156) already come close to the all-introduced slope (0.167). The two-step reading
applies to species known to be planted; unlisted introductions (accidental arrivals, and gaps in the lists) are a third group.
How much of each step is home climate (`out/h6_null.tsv`): planting by home temperature class alone gives 0.106 of the
0.137; establishment drawn by home class alone among the grown species of the region gives 0.191 of the 0.227. About
half of the establishment step (0.037 of 0.072; spread over draws 0.028 to 0.045) lies beyond home temperature class.

### 4. Time (H4)
The gap is larger for species first listed before 1950 (0.125) than from 1990 (0.065) in the same 52 regions, because
the long-grown, never established species follow temperature less (0.096 against 0.153); the established ones do not
differ (0.221, 0.219) (`out/h4_time_slopes.tsv`). This fits filtering (after a century the fitting species have left the
grown-only class) but early lists are mostly nursery catalogues, so the kind of source differs. The test fixed in
advance is not met: form mismatch of grown-only pairs is 0.17 C larger for pre-1900 than for recent ones (z 1.1); home
mismatch 0.70 C larger (z 2.0) (`out/h4_time_mismatch.tsv`). In the within-species model the form term does not change
with time since first list (z -0.6) while the home term grows (z -4.1) (`out/h4_time_within.tsv`). Dated first records:
only 18 regions with enough species; early and late records do not differ (0.217, 0.190) (`out/h4_firstrecords.tsv`).

### 5. Rain (H5): fails for form
Neither step rebuilds the rain relation: grown-only species reach a quarter of the native slope and established species
half (`out/h1_slopes_rain.tsv`, `out/h3_decomp_rain.tsv`). The gap (0.034) is present within families and gone within
genera. Within species the form-rain term (-1.8 points per doubling of mismatch, z -2.7) lies inside its placebo
(-2.4 to -1.0) and is absent with GloNAF as outcome (`out/h2_within_rain.tsv`, `out/h2_placebo_rain.tsv`). As in the paper's
earlier test, rain does not sort introduced plants by form; watering is the obvious reason at the planting step.

## New against the literature
Opened in full by me: the WorldCuP guide (Zenodo 18323696), Peter et al. 2025 (Biol. Invasions, text of the local PDF).
Read as abstract and search excerpts only: Kinlock et al. 2026 New Phytologist (10.1111/nph.71767) and the WorldCuP
data paper (10.1002/ppp3.70274); both are open access at Wiley, but Wiley refuses automated download, the Goettingen
and Konstanz repository records hold no file, and Europe PMC has the abstract only (`dl/lit/kinlock2026_nph_abstract.txt`).
**Someone must read the New Phytologist paper in a browser before submission.**
- Kinlock 2026 (abstract and excerpts): 3,050 lists; a quarter of vascular plants are cultivated; most cultivated
  species are alien where grown and "climatically suited to these regions"; 84.6% of naturalised species are
  cultivated; cultivated alien richness predicts naturalised richness; cultivated plants, but not naturalised
  cultivated plants, are more often shrubs or geophytes. From what I could read it does not compare cultivated-only
  with naturalised species for climate match across regions, and uses no morphology beyond growth form. Not verified in full text.
- Peter 2025 and Omer 2021 (southern Africa), Dong 2023 (China, abstract), Haeuser 2018 (Europe, abstract): among
  cultivated aliens, naturalised species have higher climatic suitability. This is our establishment step for one
  region at a time, with species distribution models, not form.
- Kendal 2012 (72 lists; abstract): cultivated floras are filtered by temperature and less by rain. Jenerette 2016
  (20 cities; abstract): urban tree traits follow winter minimum temperature. These are our planting step, without the
  comparison to establishment.
Ours: (i) the size of the two steps on one scale, worldwide, for form; (ii) the continuum grown, recorded,
naturalised, invasive; (iii) the within-species test with form beyond home climate; (iv) the contrast with rain.
The WorldCuP authors hold the same data and GloNAF; this comparison is an obvious next paper for them.

## Weakest points
1. The form index is trained on native-range temperature. A form term beyond home temperature may be a finer measure
   of home climate, not form. Countered in part by the flexible home-climate controls and the placebo; the placebo
   also shows that three fifths of the term is family and home class. Not done: native climate at cell level.
2. Cultivation lists are incomplete, and "grown only" includes plants under glass and in collections. No indoor flag
   exists. The gap survives every source type, but shrinks to 0.04 in floras and checklists.
3. "Established" is a record in a checklist. Region effects absorb recording effort in the within-species model, not
   in the slopes. GloNAF gives the same answer; both may draw on the same floras.
4. The share (three fifths) depends on the denominator and on the index: 0.45 within genus, 0.60 to 0.69 raw, 0.80 in
   floras and checklists. Report a range.
5. Within continents the gap is half as large and marginal; much of the signal is between continents.
6. Established species on no cultivation list have a flatter slope than grown and established ones; the paper's
   four-fifths figure mixes the two. This needs a sentence in the paper.
7. Time: the planned test failed; the supporting pattern is confounded with source type.
8. Greenland is a leverage point in the figure; without regions below 0 C the gap is 0.108 (`out/h1_posthoc.tsv`).

## Proposed paragraph for the Results
Most introduced plants arrive through cultivation, so the relation could be made by gardeners, who choose plants that
suit their climate, or by the climate, which lets some of the planted species establish. Lists of cultivated plants
from 187 botanical countries separate the two steps (Fig. X). Alien species that are grown in a country but not recorded
outside cultivation already followed its temperature in their form, about three fifths as steeply as the species that
were grown and had established; the latter matched the native flora. The difference remained without botanic gardens,
within genera, and with an independent register of naturalised plants, in which the slope rose from grown to
naturalised to invasive species. The same species also told the two steps apart: among the countries where a
species is grown, it had established more often where the temperature was closer to the one its form predicts, at equal
distance from its home climate; this effect was a third as large as that of home climate. Planting thus supplies the
larger part of the rebuilt relation and establishment the remainder. For rainfall neither step rebuilt the relation.

## Draft Supplementary Note: planting and establishment
Data. WorldCuP v1.0 (3,050 lists of cultivated vascular plants; Zenodo 10.5281/zenodo.18323695, CC BY). We used lists
linked to exactly one botanical country, accepted non-hybrid species with a form index and a native range in WCVP, and
dropped species native to the country. A pair of species and country is "grown and established" if WCVP lists the
species as introduced there and "grown only" if WCVP does not list it for the country: 226,360 pairs, 28,480 species,
219 countries. Naturalised and invasive status came from GloNAF 2.02 (Zenodo 10.5281/zenodo.17105725), using regions
not larger than a botanical country.
Slopes. For each class we regressed the mean form index of the species of a country on its mean annual temperature,
over countries with at least 20 species in every class compared. Intervals come from resampling countries and,
separately, WCVP level-2 regions (1,000 draws). Table SX1 gives the slopes for all source types (botanic gardens,
nurseries, floras, surveys), numbers of lists, point and polygon lists, the temperature at list coordinates (CRU TS
4.10, 1961-1990), life forms, the index centred within families and genera, hemispheres, each continent left out, and
continent means removed (`out/h1_slopes.tsv`, `out/h1b_points.tsv`, `out/h1c_glonaf.tsv`, `out/h3_decomp.tsv`, `out/h1_posthoc.tsv`).
Random planting. Grown-only species of each country were replaced by draws from all grown aliens, freely and within
classes of home temperature (2.5 C); established species were replaced by draws among the grown species of the same
country, freely and within home classes (200 draws; `out/h6_null.tsv`).
Within species. For species grown in several countries and established in some, a linear probability model of
establishment on the absolute difference between form index and country temperature, between home and country
temperature, and between home and country log rainfall, with species and country effects; standard errors clustered
by species and by country; block bootstrap over level-2 regions (300 draws). Placebo: the form index permuted among
species of one family and home class, 500 times (`out/h2_within.tsv`, `out/h2_extra.tsv`, `out/h2_placebo.tsv`).
Time and rain. Year of the first list of a species in a country, and the same analyses with the form rain index
(`out/h4_*.tsv`, `out/*_rain.tsv`). The planned time test and the rain tests did not support sorting by form and are reported as such.

## Not done
- Full text of Kinlock 2026 and of the WorldCuP data paper (publisher blocks automated access).
- GRIIS; casual status as its own class (GloNAF holds naturalised and invasive only).
- Native climate of species at cell level; phylogenetic models; winter minimum temperature in place of the annual mean.
- Single traits (only the index was used); the release of the index was not re-derived.
- The figure legend of panel d is clipped at the right edge by a few characters.

## Files (all under /mnt/data1/leechuck/paper-j/garden/)
- `hypotheses.md` plan; `report.md` this file; `fig_garden.pdf`, `fig_garden.png` figure (183 mm; a regions, b the two steps, c status continuum, d within species).
- Scripts: `a_build.py` tables; `lib.py`; `b_h1.py` H1 (add `rain` for the rain index); `b2_checks.py` post hoc; `c_status.py` GloNAF and point lists;
  `d_within.py`, `d_within_lib.py`, `d2_extra.py` within species; `e_decomp.py` decomposition and random planting; `f_time.py` time; `i_fig.py` figure.
- `data/` built tables; `dl/glonaf/` GloNAF 2.02; `dl/worldcup_extra/` guide; `dl/lit/` abstract and text extracts; `log/` run logs.
- `out/`: `h1_slopes.tsv`, `h1_posthoc.tsv`, `h1b_points.tsv`, `h1c_glonaf.tsv`, `h2_within.tsv`, `h2_extra.tsv`, `h2_placebo.tsv`, `h3_decomp.tsv`,
  `h6_null.tsv`, `h4_time_slopes.tsv`, `h4_time_mismatch.tsv`, `h4_time_within.tsv`, `h4_firstrecords.tsv`, the `_rain` versions, and `fig_*.tsv` (numbers plotted).
