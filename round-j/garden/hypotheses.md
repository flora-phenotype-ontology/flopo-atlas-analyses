# Planting or climate: which step rebuilds the form-temperature gradient of introduced plants?

Written 27 Dec 2026, late evening, before any outcome beyond the pilot (`../report.md`, section J2; `../out/j2.tsv`) was
computed. Seen so far: the pilot slopes, and the column lists and category counts of the WorldCuP tables (number of
sources per reference type, per extent type, list years). No slope by list type, no within-species model, no rain result.

## Terms
- Region = WCVP botanical country (TDWG level 3). Regional temperature T = `mat` in `dist.parquet`; rain = `logmap`.
- fti / fri = form temperature / form rain index of a species (`index.parquet`, family held out).
- Home temperature Th = mean T over a species' native regions (WCVP).
- "Grown" = alien species (not native in the region by WCVP) on at least one WorldCuP list linked to the region.
- "Grown only" = grown, and WCVP does not list it for the region. "Grown and established" = grown, and WCVP lists it as
  introduced there. (WCVP "introduced" mixes naturalised and casual; H1c tests this.)
- Slope = OLS slope of the regional mean index on T across regions with >= 20 species in every class compared, same regions.
- Gap = slope(grown and established) - slope(grown only). Pilot: 0.105 (0.078 to 0.129), 208 regions.
- Units for intervals: regions (resampled whole), or WCVP level-2 regions as spatial blocks; in species-by-region models,
  errors clustered by species and by region. Never records.

## Main claim under test
C: among alien species grown in a region, those that establish have forms that fit the regional temperature better than
those that stay in cultivation; so climate filtering after planting adds a real part of the rebuilt gradient.
C fails if the gap is explained by any of H1a-H1d, or if the within-species test (H2) is null.

## H1 Simplest explanations (each can kill the pilot reading)
H1a Indoor growing. Lists from botanic gardens and arboreta (reference type 1) include glasshouse plants; these flatten
  the grown-only slope. Test: gap with (i) botanic-garden sources removed, (ii) only "outdoor" sources (types 2 nursery,
  3/4 reports, 5/6 floras and checklists, 7 surveys of gardens, farms, lawns), (iii) only type 7 and 5/6, (iv) botanic
  gardens only; (v) cultivated_explicit = 1 only; (vi) only sources with no plant subset.
  Rule: the claim survives if the gap in (ii) keeps >= half of the pilot gap (>= 0.05) and its region-resampled 95%
  interval excludes 0. If the gap is < 0.05 or includes 0 in (ii), indoor growing explains the pilot. The grown-only
  slope is expected to rise when botanic gardens are removed; the size of the rise is reported as the indoor share.
H1b Lists. (i) regions with 1, 2-5, >5 lists; (ii) species grown-only on >= 2 lists of the region (not a single record);
  (iii) lists whose region equals a botanical country (tdwg_equiv = 1) against point lists (cities, gardens);
  (iv) for point lists, the temperature at the list's own coordinates (CRU TS 4.10, 0.5 degree, 1961-1990 mean) replaces
  the botanical-country mean for the grown-only class; the unit becomes the list location (>= 20 species), and the
  established class is "listed as introduced by WCVP in the botanical country that holds the point".
  (v) equal numbers: grown-only species subsampled to the number of established species per region.
  Rule: gap > 0 with interval excluding 0 in each of (i)-(v); otherwise report it as depending on that choice.
H1c Status. WCVP "introduced" may contain casuals or records taken from cultivation sources. Test with an independent
  naturalisation source if openly downloadable (GloNAF; else GRIIS checklists through GBIF): three classes among grown
  aliens: not recorded as alien in the region by either source; recorded as naturalised by the independent source;
  recorded by WCVP only. Rule: slope(naturalised by independent source) - slope(neither) > 0, interval excluding 0.
  If no open source can be obtained, say so; H1c then stays open.
H1d Species pool. Grown-only and established species differ in kind. Tests: index centred within family; within genus;
  separately for woody / non-woody / annual; and a species-by-region model of fti-T mismatch on establishment with
  home temperature, home rain, continent of origin, family (see H2 for the stricter form).
  Rule: gap of the within-genus index > 0, interval excluding 0, and present in woody and non-woody.

## H2 Within species (primary test)
Data: all pairs (alien species s, region r) with s grown in r, s grown in >= 2 regions and established in at least one
and not in at least one, region with both outcomes.
Model (linear probability): established_sr ~ |fti_s - T_r| + |Th_s - T_r| + |rain_home_s - rain_r| + species effect +
region effect. The species effect removes how invasive the species is in general; the region effect removes how well
recorded the region is. The coefficient of |fti - T| asks: is the same species established in those of its growing
regions whose temperature is closer to what its form predicts, beyond the match to its home temperature.
Also a signed version (two terms: T above fti, T below fti) to see whether cold or heat does the filtering.
Errors: two-way clustered by species and region; also a block bootstrap over level-2 regions.
Effect size: change in establishment chance per 5 C of form mismatch, against the mean chance; and the same for home mismatch.
Placebo: fti shuffled among species of the same family and home-temperature class (2.5 C bins), 500 times; the observed
coefficient must lie outside the central 95% of the shuffled ones.
Rule: supported if the form-mismatch coefficient is negative, two-way clustered p < 0.01, and beyond the placebo range,
with home mismatch in the model. "Mixed" if it holds without but not with home mismatch. Not supported otherwise.
Note stated in advance: fti is trained on native range temperature (family held out), so fti carries information about
home climate measured more finely than Th; a form term beyond Th could be a better thermometer of home climate, not
form as such. The paper's check C2 (photo-cell native climate as covariate) addresses this at species level; here I add
the species' native absolute latitude and native temperature range (min, max over native regions) as mismatch terms.

## H3 Decomposition
Slopes over the same regions: native (N), all grown aliens (G), grown only (G0), grown and established (GE),
all WCVP introduced (I). Planting share = slope(G0)/slope(GE) [and slope(G)/slope(I)]; establishment share = 1 - that.
Intervals: regions resampled; level-2 blocks resampled; each hemisphere; leave one continent out.
A second decomposition per species pair removes pool differences: share of the gap that remains within genus.
Rule: report shares with intervals; "half and half" stands only if the planting share interval (blocks) lies within
0.3-0.7 in all four designs; otherwise report the range.

## H4 Time
(a) Gap by list period (first list of the species in the region before 1900, 1900-1949, 1950-1989, from 1990).
(b) Among grown-only pairs: does the mismatch |fti - T| differ between species grown in the region for > 100 years
without establishing and species first listed after 1990? If climate filters, long-grown non-established species should be
more mismatched than recent ones (the fitting ones have left the grown-only class). Region effects; clustered by region.
(c) Hazard view: among pairs first listed before 1950, establishment ~ mismatch as in H2.
(d) First-record year (Seebens) of the established species: slope by period within grown-and-established.
Rule (b): long-grown grown-only mismatch > recent grown-only mismatch, clustered p < 0.05, supports filtering over
"recent planting has not had time". Equal or reversed: not supported.

## H5 Rain
Everything in H1a(ii), H2, H3 with fri and regional log rain. The paper's rain test failed before. Expectation: weaker
or absent, because gardeners water. Rule: same as for temperature; reported whatever the outcome.

## H6 What gardeners do (descriptive, post-pilot)
Is the grown-only slope more than random planting from the global cultivated pool would give (species drawn at random
from all cultivated aliens; drawn within home-temperature bins)? This says whether the planting step is choice by
climate of origin or more.

Anything added after outcomes were seen is marked post hoc in the report.

## Added 27 Dec 2026 while building tables, before any new outcome was computed
- H1b(vi): the pilot assigned the species of a list that spans several botanical countries (whole USA, Brazil, Australia,
  Central Europe) to every one of them; a plant grown in Florida counted as "grown only" in Alaska. This flattens the
  grown-only slope by construction. Test: only lists linked to exactly one botanical country. Same rule as H1a
  (gap >= 0.05 and interval excluding 0). From here on this restriction is the base case; the pilot version is shown beside it.
- H1a(vii): no clean indoor flag exists in WorldCuP (the guide has none; remarks name glasshouses for few sources).
  Proxy that does not use the form index: drop pairs of a species of tropical biome (WCVP "climate" field: wet tropical,
  seasonally dry tropical, desert or dry shrubland excluded from the rule) grown in a region with mean temperature below 12 C.
  This removes pairs by home climate, so it lifts the grown-only slope mechanically: an upper bound for the indoor effect.
- H1c: GloNAF 2.02 is open (Zenodo 17105725, CC BY) and is used. Only GloNAF regions not larger than a TDWG unit are used;
  the comparison is limited to botanical countries GloNAF covers.
