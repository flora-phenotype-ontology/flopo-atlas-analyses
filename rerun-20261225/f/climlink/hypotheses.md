# Do flora traits and FLOPO classes connect to the climate results? Plan written before any outcome was looked at (21 Dec 2026)

Already tested (paper-f/traitsens, 20 Dec): eleven planned trait contrasts of the flowering response; only "annual herbs
advance less" passed, weakly. Already tested (paper-f/shrink): leaf size within species over a century. Not repeated here.

## S1 Phenome-wide scan of the flowering response
Every FLOPO class (with its inferred superclasses, flopo-inferred.owl 2026-11-30) stated for at least 40 of the species with
timing data and absent in at least 40 described species (10 or more accepted statements, and a statement in an organ group
in which the class occurs). Model of traitsens M2: onset ~ T x class + T x flowering date (5 bins) + T x woody + T x annual
+ T x cell climate + rain + year + log n + log effort, within species x cell; errors two-way clustered (6-degree block x
year; species). Photographs, 30-65 N. Variants: within families (one T slope per family absorbed); end of flowering (90th
percentile); median day; cold-season temperature; rain.
Decision rule. Discovery: Benjamini-Hochberg q < 0.05 among the classes scanned (onset, M2). Confirmed: discovery, and same
sign with p < 0.05 within families, and (same sign with p < 0.05 on herbarium sheets, or same sign with p < 0.1 in North
America and in Europe separately). Placebo: the same scan with temperature shuffled among the years of a unit; its number of
discoveries is the false-discovery reference.
Prediction: few or no confirmed classes beyond life span and woodiness (traitsens). A result of zero confirmed classes among
several hundred, with the detectable difference stated, counts as a bounded null over the described phenome.

## S2 Do traits read from images carry the same contrasts?
The 26 label traits as classes trait=value: flora labels (labels-v6) and, on species without a flora label of that trait,
the released predictions (expected accuracy 0.7 or more). Same model. Test: correlation across trait values of the contrast
from predictions with the contrast from flora labels; slope of predicted on flora contrasts.
Support: correlation above 0.5 with an interval excluding 0. Rejection: interval inside -0.3 to 0.3.

## S3 Phenome-wide scan of climate across floras
Every FLOPO class stated for at least 200 species: share of described species with the class against the mean annual
temperature and the log annual rainfall of the native range (macro/master.parquet), family fixed effects, errors clustered
by genus. Discovery: BH q < 0.05. Confirmed: same sign with p < 0.05 in species of the Old World and of the New World
separately. Positive controls fixed in advance: spines or thorns with low rainfall; succulent with low rainfall; entire leaf
margin with temperature (woody); annual with low rainfall; evergreen with temperature.
Replication with images: for the label traits, the same regression on predicted values of species without a flora label.

## S4 Has warming moved floras toward warm-climate forms?
Form temperature index (FTI) of a species: its range temperature predicted from its FLOPO classes alone by ridge regression,
with the whole family held out (10 groups of families). Gate: correlation of FTI with range temperature across species of
held-out families of at least 0.3; within families reported.
(a) Photographs: change of the share of a species among all plant photographs of a 2-degree cell from 2015-2019 to
2022-2025 (winners/spcell.parquet), regressed on FTI x warming of the cell between the periods, with cell and species
effects; errors clustered by 6-degree block. Comparison: the range temperature of the species in place of FTI.
(b) Herbarium sheets: mean FTI of the species collected in a cell and decade against the temperature of the decade, with
cell and decade effects (1902-2024).
Prediction: thermophilisation is known for range temperature (positive coefficient); for FTI the sign is open. Support:
positive coefficient with interval excluding zero in (a) and same sign in (b). A null with a tight interval says that
warming so far sorts species by where they live and leaves form composition in place.

Post hoc additions are marked as such in the report.
