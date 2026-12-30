# Organs: is the flower conserved and the leaf labile? Report, 27-28 Dec 2026

Plan written before any new outcome: `hypotheses.md`. Scripts `01_build.py` to `11_figure.py`, shared code `lib.py`, tables `out/`,
logs `log/`, figure `fig_organs.pdf/.png`. Every number below names its table.

## The finding in one sentence

Across 267 typed traits of 61,000 flowering-plant species, flower and fruit characters are **not** more conserved within lineages
than leaf, stem and habit characters once the disagreement between floras is taken out; what decides how conserved a character is,
is the kind of quality (number and type most, then size, then shape, then colour and hairs), in every organ alike; reproductive
characters are only described more repeatably, and families are drawn around them; vegetative characters do follow climate two to five times more, but the amounts are small and it is the conserved characters, not the labile ones, that follow climate.

## Data and measure (what was actually done)

- **Records.** 78,376 species-by-flora records of 61,132 angiosperm species, 6,881 genera, 434 families, from 29 floras read
  directly; 11,038 species are described by two or more of them (`log/01.log`). Aggregators (World Flora Online, POWO compilations,
  Plazi, PhytoKeys, genus accounts) are left out; floras that copy one another (atlas table `cross_pairs.tsv`) are put in one
  group and never paired (`lib.py`, COPYSETS).
- **Traits.** 805 binary states (a structure with one quality, scored 1/0 only on records where the same structure has a statement
  of the same kind of quality) and 127 numeric traits (96 sizes, 31 counts) (`data/traits.tsv`). Organ from the Plant Ontology
  bearer, quality type from the atlas group (`04_organ.py`, `data/trait_organ.tsv`).
- **Measure.** Mean product of standardised values (centred within flora) over pairs of records **from different floras**:
  r_S same species, r_G same genus, r_F same family and different genus, r_O same order and different family. r_S is the noise
  ceiling per trait; r_G/r_S and r_F/r_S are the corrected lineage signals. The same products are taken over pairs binned by the age
  of their common ancestor on the genus tree of Zuntini et al. 2024 (4,294 genera of ours, 85% of records) and on the species tree
  with sequences of Smith and Brown 2018 (GBMB; 21,563 species, 40% of records) (`log/02.log`). D of Fritz and Purvis is computed
  on the species tree as the conventional measure (`06_D.py`).
- **Toy first** (`03_toy.py`, `out/toy.tsv`): threshold traits simulated on the species tree, scored on the real records with
  10-25% flora error and flora-specific omission. The corrected rank measure stays within 0.02 of the truth on average while the
  uncorrected one is off by 0.16 (genus) and 0.12 (family); the tree measure and the rank measure order the error-free traits
  alike (Spearman 0.99-1.0), and so does 1 - D (0.99). **D is not robust to noise**: for the same simulated trait, 1 - D falls
  from 0.81 to 0.50 to 0.19 as flora error goes from 0 to 10% to 25%. With r_S below about 0.15 the ratio becomes erratic, which
  set the filter.
- **Trait sets.** Rule fixed in advance: 300+ species in two floras, frequency 2-98%, r_S at least 0.15 and 5 standard errors
  above zero: **112 traits** ("strict"). This rule turned out to remove three quarters of the usable traits (the 5-standard-error
  condition alone asks for r_S above about 0.22 at 500 species). **Deviation, decided after seeing the count but not the
  contrasts' sensitivity to it:** a "wide" set with 3 standard errors, **267 traits**; and pooled ratios (sum of r_G over sum of
  r_S) over all 519 traits with 300+ twice-described species, which need no filter on r_S. All three are reported; they agree.
- **Intervals** are 95%. "Families and traits resampled" = 500 draws in which families are resampled (all traits recomputed from
  stored per-family sums) and traits are resampled; unit of the organ comparison is the trait. Where only "traits resampled" is
  given (tree measures, order rank), dependence between traits through shared species is not covered.

## Verdict per hypothesis

**H0. The noise ceiling differs by trait and by organ: yes, and it changes the answer.** Mean r_S is 0.32 for shape, 0.34 for
hairs and surface, 0.36 for colour, 0.83 for sizes (wide set, `out/h0_noise_wide.tsv`). Reproductive traits are re-described
more consistently than vegetative ones: +0.06 at equal quality type (-0.004 to +0.115 wide; +0.08, 0.02 to 0.15, strict;
`out/contrasts_wide.tsv`, `out/contrasts.tsv`, rows "noise ceiling r_S"). Quality type explains 44-52% of the variance of r_S
among traits (`out/h2_organ_vs_type*.tsv`).

**H1. Reproductive characters carry more lineage signal: not supported.** By the rule set in advance (difference at equal
quality type, r_F/r_S, interval excluding zero, same sign on the tree) it fails.
- As described (uncorrected), congeners are more alike in reproductive traits: +0.036 (0.000 to 0.070) wide, +0.052
  (0.006 to 0.096) strict; inside each of five single floras +0.04 to +0.09, all intervals above zero (`out/robust_single.tsv`).
  This is the pilot's result and what a taxonomist sees.
- Corrected for the noise ceiling the difference is gone: between genera +0.003 (-0.070 to +0.056) wide, +0.016
  (-0.063 to +0.085) strict; between families +0.010 (-0.081 to +0.058) wide, +0.010 (-0.079 to +0.080) strict; pooled ratios
  over 519 traits -0.016 (-0.088 to +0.040) and -0.009 (-0.072 to +0.045) (`out/contrasts_wide.tsv`, `out/contrasts.tsv`).
  Without holding quality type equal it is +0.013 and +0.010 (wide, log `log/07_wide.log`). Organ means of r_G/r_S (wide,
  `out/h1_organ_wide.tsv`): whole plant 0.58, fruit 0.53, flower 0.52, inflorescence 0.48, calyx 0.47, seed 0.47, leaf 0.46,
  corolla 0.43, stem 0.37, gynoecium 0.32 (9 traits), androecium 0.81 (3 traits only).
- On the trees, no difference either: species tree, pairs younger than 10 My +0.020 (-0.038 to +0.073), 10-40 My +0.004; genus
  tree, different genera younger than 30 My -0.014 (-0.077 to +0.042) (`out/contrasts_wide.tsv`; curve by age in
  `out/h1_tree_decay_wide.tsv`, Fig. d).
- An organ difference larger than about 0.07-0.08 is excluded; quality types differ by 0.3-0.4 on the same scale.
- The uncorrected D gives the wrong answer here: 1 - D is +0.07 higher for reproductive traits (0.04 to 0.11), and 1 - D follows
  the noise ceiling (Spearman 0.63 with r_S) more than it follows the corrected signal (0.55) (`out/tree_agreement_wide.tsv`).

**H2. Quality type matters more than organ: supported.** Quality type explains 26% of the variance in r_G/r_S after organ (19% for
r_F/r_S); organ explains 7% after quality type, where 5.5% is the chance level for its ten degrees of freedom (wide,
`out/h2_organ_vs_type_wide.tsv`; strict: 32% against 9%, organ below chance). Ladder of r_G/r_S (wide, `out/h2_by_type_wide.tsv`):
surface and hairs 0.35, colour 0.41, shape 0.45, position 0.52, structure 0.52, habit 0.52, size 0.66, counts and types 0.74.
Reproductive and vegetative traits sit at the same height on every rung (`out/h1_pooled_wide.tsv`: shape 0.46 against 0.49,
size 0.67 against 0.65, surface 0.37 against 0.42, position 0.53 against 0.56); colour is the one rung with a gap (0.40 against
0.22, 11 vegetative colour traits).

**H3. Vegetative characters follow climate more, lineage fixed: supported in sign, small in size.** Share of the variation inside
family-by-flora cells explained by range temperature and rainfall: vegetative 0.71%, reproductive 0.15%; inside genera 0.15%
against 0.04% (wide, `out/h3_climate_wide.tsv`). Difference at equal quality type -0.6 points inside families (-1.0 to -0.3) and
-0.1 point inside genera (-0.2 to -0.1); the means differ by a factor of 4.7, at equal quality type on the log scale by a
factor of 2.4 (1.3 to 3.4) (`out/contrasts_wide.tsv`). Shuffling climate inside
cells gives 0.00% (`log/07_wide.log`). 38% of traits have a climate share inside families whose family-bootstrap interval excludes
zero, 18% inside genera. The response is carried by sizes (1.7% inside families) and habit (0.9%); shape, colour and hairs are
at 0.1-0.15%.

**H4. Conserved traits do not follow climate, labile ones do: not supported; the sign is the other way.** Across traits the
rank correlation between r_G/r_S and the climate share inside families is +0.27 (0.12 to 0.40; wide, `out/h4_tradeoff_wide.tsv`);
+0.44 among vegetative traits. Inside genera it is +0.10 (-0.06 to +0.27). Control: the climate share also rises with the noise
ceiling (+0.28), so part of this is that well-described traits show everything better; with the climate share corrected for
noise the correlation is +0.09 (-0.03 to +0.21). Inside single quality types the correlation is not distinguishable from zero.
Reading: no trade-off. The traits that follow climate (height, leaf and leaflet size, tree, tufted habit, climbing) are among
the most conserved, because lineages sort along climate with their form.

**H5. Circular taxonomy: shown, and it is the one place where the premise holds.** At equal age of the common ancestor on the
molecular trees, two species of the same family are more alike than two species of different families, and this excess is about
twice as large for reproductive traits: genus tree 0.067 against 0.026, species tree 0.113 against 0.052 (in units of r_S);
difference at equal quality type +0.055 (0.013 to 0.095) and +0.056 (0.014 to 0.098), traits resampled (wide,
`out/h5_circularity_wide.tsv`; strict +0.092 and +0.061). Largest for androecium, fruit, gynoecium and calyx, near zero for leaf,
stem and inflorescence (`out/h5_by_organ_wide.tsv`). For genera the excess is large for all traits (0.15-0.18) and does not
differ by organ (+0.027, -0.065 to +0.107). So family limits follow flowers and fruits beyond what descent alone gives; rank-based
measures at family level are biased towards reproductive traits by about 0.05 r_S units, which is a quarter to a third of the
family-level signal itself (0.18-0.19). Even with this bias in its favour the rank measure r_F/r_S shows no reproductive
advantage, and the tree measures, which use no ranks, show none.

**H6. Reproductive characters are conserved deeper: not supported; at the greatest depth the reverse.** The share of the
between-genus signal that already lies between families does not differ (+0.026, -0.146 to +0.167). Between orders, vegetative
traits keep more similarity: r_O/r_S 0.10 for leaf and 0.17 for whole plant against 0.04 for corolla and fruit
(`out/h6_depth_wide.tsv`); reproductive minus vegetative -0.040 (-0.064 to -0.018; traits resampled only); still -0.026 without
the monocots (`log/07_nonmonocot.log`); on the species tree beyond 80 My -0.013 (-0.019 to -0.007). On the species tree below
2 My the strict set has reproductive +0.10 (0.01 to 0.20) but the wide set +0.045 (-0.04 to +0.13): not established.

**H7. Exceptions** (`out/h7_exceptions_wide.tsv`). Vegetative and strongly conserved: tufted habit, basal leaves, shrub, herb,
plant height, leaf blade width and length, leaf number, branched stem. Reproductive and least conserved: hairs of ovary, calyx
and pedicel, ovary shape, seed colour. Reproductive traits that follow climate: only three pass (axillary inflorescence, fruit
length, emarginate petal), each near 1%; of the tenth of traits with the strongest climate response, 22% are reproductive against 56% of all traits
(wide, `log/07_wide.log`; strict 8% against 53%, `log/07.log`). Most conserved of all: stamen number, fruit type (capsule, berry, achene), inflorescence type (cyme, raceme): the
characters of the Linnaean system are conserved because they are numbers and types, not because they sit in the flower.

## Robustness (`out/robust_subsets.tsv`, `out/robust_single.tsv`, `out/robust_image.tsv`, `out/subsets/`)

- Standardised over all records instead of within flora; coarse scoring universe; species with two floras only; all but monocots:
  corrected difference between -0.02 and +0.03, every interval includes zero.
- Monocots alone: only 21 traits pass; pooled ratios -0.06 (-0.28 to +0.18). No statement possible.
- **Woody and herbaceous species taken separately: not consistent.** With the trait-level regression the reproductive advantage
  appears (woody +0.12, herbaceous +0.09 between genera; intervals with families and traits resampled 0.00 to 0.23 and
  -0.03 to +0.19); with pooled ratios over all traits it does not (+0.02 and +0.01). On the 68 traits that pass in all three
  runs, vegetative signal drops among woody species (0.52 to 0.42) and not among herbs. Part of the vegetative signal is the
  divide between woody and herbaceous lineages; whether the premise holds within a growth form is open.
- One flora at a time (uncorrected by necessity): reproductive +0.04 to +0.09 between congeners in each of five floras and in
  World Flora Online; between families +0.00 to +0.03, intervals mostly including zero. Same as the uncorrected main result.
- Image-read layer (102 states of the 26 coarse traits, uncorrected, all pairs of species, quality type not held equal;
  `out/robust_image.tsv`). From flora text, reproductive states are more alike among congeners (+0.10, 0.02 to 0.19) and within
  families (+0.07, 0.01 to 0.15), as in the pilot. Read from photographs on species without flora text, the advantage among
  congeners is absent (-0.02, -0.07 to +0.04; within families +0.04, -0.02 to +0.09); on the species that have both, text gives
  +0.09 and photographs +0.00 among congeners (within families +0.11 and +0.09). So a second, independent way of reading the
  traits also removes the congener advantage; the family-level one stays in this uncorrected layer. Image models carry lineage
  themselves, so this layer cannot decide the matter; it does not contradict the corrected result.

## What is new against the literature

Opened and read for this: Helmstetter et al. 2026 (New Phytol.; 361 species, 21 traits; phylogenetic signal per trait with delta
and lambda, not compared by organ, no measurement-error correction), Chartier et al. 2017 and 2021 (floral disparity in Ericales
and Magnoliidae; no vegetative comparison), the round's `summaries.md` (Q4, Q2). From abstracts only: Prather 1999 (one genus,
floral against non-floral consistency index, P = 0.09), E-Vojtko et al. 2022, Ackerly 2009. Three further web searches on
27 Dec ("phylogenetic signal floral versus vegetative", "homoplasy reproductive vegetative characters", "floral characters more
homoplasious") found no angiosperm-wide comparison by organ; they returned single-clade statements in both directions
(Boraginaceae, lycopsids, early tracheophytes). Not opened: Stebbins 1974, Davis and Heywood 1963, the orchid literature on
homoplasious floral characters; these must be read before the claim of novelty is printed.
New here: (1) the comparison itself at this scale and by organ; (2) a noise ceiling per trait from independent floras, and the
demonstration that without it the classical answer appears (also with D); (3) the separation of organ from kind of quality;
(4) a direct measure of how far family limits follow reproductive characters beyond descent.

## Weakest points

1. **The characters taxonomists actually weight are thin here.** Ovary position, fusion, symmetry, merosity, placentation mostly
   fail the two-flora filter; androecium has 3 traits, gynoecium 9, counts and types 12 in all. The claim is about qualities of
   organs as floras describe them, not about the selected key characters. The few that are in (stamen number, fruit type) are at
   the top, so a referee can say the premise survives for the characters it was meant for.
2. **Holding quality type equal may control away the premise** (types and numbers are more often recorded for flowers). Answer:
   the raw difference is also zero; but see 1.
3. **A null needs power.** Differences above about 0.07 are excluded; a true +0.03 is not.
4. **The measure is not a model.** Pair products by rank and age are descriptive; no Brownian or threshold model, no rates,
   no K or lambda for sizes; binary states on the observed scale (frequency is a covariate, not a liability correction).
5. **The correction assumes flora errors are independent of lineage and of each other.** Shared conventions across floras
   (a family is described by the same specialists' tradition everywhere) would inflate r_G and r_F for the organs that
   tradition stresses; this would favour reproductive traits, so the null is conservative on this point, but H5 could in part
   be a description tradition rather than circumscription.
6. **Trait construction from text**: states of one structure are not exclusive, the scoring universe is a choice (two shown),
   pedicel, bract and pappus assignments are debatable (`04_organ.py`).
7. **Age bins are wide** (10-20, 20-40, 40-80 My): inside a bin, nodes within a family may be younger than nodes between
   families, which gives some excess for every trait; the test is the difference between organs, whose decay with age is the
   same (Fig. d), but finer bins or a regression on age should confirm it.
8. **Species tree covers 40% of records** and its dating is old (2018); the genus tree needs genera (themselves taxonomy).
9. **Climate**: range means of temperature and rainfall only; inside-flora contrasts shrink the climate range; shares under 1%
   invite the question whether anything is measured (the shuffled control says yes).
10. **The strict filter set in advance was replaced by a wider one** for most displays; both are given, but it is a deviation.
11. **Woody/herbaceous split is inconsistent** (above).

## A paper of its own, a section, or neither

**A section (one figure, one paragraph) of the main paper, or a short separate note; not a Nature Plants article of its own as it
stands.** Reasons: the core result is a well-bounded null plus one clear positive (kind of quality) and one neat measurement
(circularity); it is new and it uses what only this atlas has (thousands of typed traits, several floras per species). But the
characters on which the premise historically rests are under-represented, and there is no model-based phylogenetic analysis.
It would become a paper of its own if (a) meristic and structural flower characters are brought in through the inferred FLOPO
superclasses and the 440,000 statements of World Flora Online with a second noise ceiling, (b) threshold-model estimates with
measurement error are fitted on the species tree, and (c) the woody/herbaceous question is settled. About two to three weeks.

## Proposed Results paragraph

Since Linnaeus, classification has rested on the premise that flowers and fruits are conserved within lineages while leaves,
stems and habit follow the environment. We tested it with 267 traits of 61,000 species, each trait scored by at least two
independent floras for hundreds of species, so that the disagreement between floras could be removed trait by trait. As floras
describe them, congeners are indeed more alike in reproductive than in vegetative traits. This advantage disappears once the
noise is removed: reproductive characters are described more repeatably, not inherited more faithfully (Fig. Xc). How strongly a
character is conserved depends on what kind of quality it is, whatever organ bears it: numbers and types of parts are shared by
nearly all congeners, sizes by most, shapes by about half, colours and hairs by a third, and at each of these levels flower, fruit,
leaf and stem stand together (Fig. Xb). The same holds on two molecular trees at every depth up to 80 million years (Fig. Xd);
only between orders do vegetative traits retain slightly more similarity. The premise is nevertheless built into the families: at
equal divergence time, species of one family resemble each other more than species of different families, and twice as much in
flowers and fruits as in leaves. Its second half holds in sign: with lineage fixed, vegetative traits follow the temperature and
rainfall of the range several times more than reproductive ones, though climate explains under one per cent of the variation
inside families for most traits. Conserved and climate-following are not opposites: plant height, leaf size and growth habit are
among the most conserved traits and the ones that follow climate most (Fig. Xa).

## Failed or abandoned along the way (kept)

- The 5-standard-error filter set in advance: too strict (112 traits); kept as the "strict" set.
- D of Fritz and Purvis as an independent tree measure: agrees with the uncorrected rank measure (Spearman 0.82-0.91) but mostly
  tracks repeatability; dividing 1 - D by r_S is only a rough repair (Spearman 0.43-0.58 with r_G/r_S). Not used for verdicts.
- Noise-corrected climate share inside genera: denominators (r_S - r_G) are small for conserved traits; shown, not relied on.
- First toy run computed the truth with a species-by-species matrix (13 GB); replaced.
- Organ assignment through the Plant Ontology put pedicel and bracteole under stem; set by hand to inflorescence.

## Not checked

Liability-scale (tetrachoric) versions; Blomberg's K or Pagel's lambda for sizes; inferred superclasses (only directly stated
structure-quality pairs were used); herbarium sheets; old against young calibration of the genus tree (bins would shift, order of
traits would not); phylogenetic regression for climate; whether specialists' description traditions explain H5; classics not read.

## Files

- `hypotheses.md`; `lib.py`; `01_build.py` (records, traits), `02_trees.py`, `03_toy.py`, `04_organ.py`, `05_signal.py`
  (similarities by rank and tree; `run_rob.sh` for subsets), `06_D.py`, `07_summary.py` (tests; `run_sum.sh`), `08_climate.py`,
  `09_single.py`, `10_image.py`, `11_figure.py`.
- `out/traits.tsv`, `out/traits_wide.tsv`: every trait with all measures (strict, wide). `out/signal_*.tsv`: raw similarities
  per run. `out/contrasts*.tsv`: all reproductive-minus-vegetative contrasts. `out/h0_*` to `out/h7_*`: one table per
  hypothesis (suffix `_wide` = wide set). `out/toy.tsv`, `out/D.tsv`, `out/climate.tsv`, `out/tree_agreement*.tsv`,
  `out/robust_*.tsv`, `out/subsets/` (per-subset tables), `out/verdicts*.txt` (the printed log of each test).
- `fig_organs.pdf`, `fig_organs.png` (183 mm; open markers vegetative, filled reproductive, readable in grey).
