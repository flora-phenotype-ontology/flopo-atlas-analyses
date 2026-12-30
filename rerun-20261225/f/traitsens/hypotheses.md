# Hypotheses of agent `traitsens` (written 20 Dec 2026, before any outcome data were opened)

What I had seen when writing this: the paper, the reports of round E (`sens`, `insects`, `fruit`, `herb`), the trait tables
(names of traits and classes, numbers of species), and the column names of the unit tables. I had NOT run any model of timing
against a trait. Results of earlier rounds that touch this theme, and that I therefore cannot present as new:
woody species respond more than herbs (-0.67 days per C, flora values; `paper-d/SUMMARY.md`), annuals less (+0.75, flora values
only; predictions +0.05), no excess response of early-flowering species (`sens/report.md`), warm winters weaken the response of
woody species (main text), number of visitor groups against the species slope (-0.075 SD per SD, gone within genera; Note 19),
fruit interval by woody / annual / seed size / fleshy (`fruit/report.md`: only annuals differ). Seed size and fruit type
against the fruiting response were therefore already tested and are not repeated here.

## Common design (fixed in advance)
- Units: `paper-e/sens/data/units.parquet` (species x 2-degree cell x season year, onset = 10th percentile of flowering
  photographs, seasonal species with concentration >= 0.5), main region 30-65 N.
- Model: onset ~ T + T x trait + log rain anomaly + year + log n + log effort, fixed effects per species x cell, where T is
  the preseason temperature anomaly (corrected window). The coefficient of T x trait is the difference of the response in
  days per C (negative = the trait class advances more).
- Errors: two-way clustered by 6-degree block x season year (shared weather) and by species (a species-level trait has
  species as its effective sample; species slopes vary with SD about 1.1). Both one-way versions are reported as well.
- Control ladder, every rung reported: (M0) trait alone; (M1) + T x flowering date (season centre, 5 classes), T x woody,
  T x annual; (M2) + T x normal preseason temperature and T x its year-to-year SD of the cell (the two cell moderators
  found by `sens`); (M3) M2 with one response per family (T x family absorbed), i.e. the contrast is within families;
  (M4) one response per genus, where the trait varies within enough genera.
- Activity controls for any contrast that passes M3: effort onset as covariate, equal-number onset, share-based onset.
- Placebo: temperature shuffled among years within species x cell (20 draws); and trait labels permuted among species
  within family (200 draws) for the M2 estimate.
- Replication for any contrast that passes: (i) North America against Europe and western Asia separately; (ii) 23-60 S;
  (iii) herbarium sheets 1902-2024 (`paper-e/herb`), same model form; (iv) odd against even season years.
- Trait values: flora values first (labels-v6, measure-labels-v4, and atlas statements on entities: bulb, corm, tuber,
  rhizome, corolla tube, spikelet, catkin, zygomorphic/actinomorphic). Predicted layer second and shown separately.
- Decision rule. Supported: the interval excludes zero in M2 and M3, the sign is the same in M0-M3, and at least one
  independent replication has the same sign with an interval excluding zero. Rejected: the M2 and M3 intervals both lie
  within +-0.5 days per C (15% of the mean response), or the sign is opposite to the prediction with an interval excluding
  zero. Otherwise undetermined. Eleven contrasts are planned (below); a single contrast counts as positive only at
  p < 0.05/11 in M2 (Bonferroni), others are "nominal".

## H1. Wind-pollinated species respond at least as strongly as animal-pollinated species (settles a dispute)
- Background: Fitter & Fitter 2002 reported larger advances of insect-pollinated than wind-pollinated species in one English
  list; Calinger et al. 2013 found differences by pollination syndrome that did not match earlier work; pollen records show
  strong responses of wind-pollinated trees. No test across thousands of species.
- Prediction: wind-pollinated species advance MORE per degree (interaction negative, at least 0.3 days per C), because their
  flowering is not tied to the season of a pollinator and many flower before leaf-out.
- Trait: (a) pollination by family (wind: Poaceae, Cyperaceae, Juncaceae, Typhaceae, Betulaceae, Fagaceae, Juglandaceae,
  Myricaceae, Ulmaceae, Cannabaceae, Urticaceae, Pinaceae, Cupressaceae, Taxaceae, Ephedraceae, Ginkgoaceae, Platanaceae,
  Casuarinaceae, Potamogetonaceae; plus the genera Plantago, Rumex, Artemisia, Ambrosia, Thalictrum, Populus, Fraxinus,
  Quercus, Carex, Chenopodium, Atriplex, Amaranthus, Salsola; list fixed here); (b) a form-based version that needs no
  family list: the flora describes spikelets or catkins, or petals absent. Graminoids and woody wind-pollinated species are
  tested separately because the family list is lineage; M3/M4 are impossible for (a) by construction, so replication across
  the two independent groups (graminoids; catkin-bearing trees) and across continents stands in for phylogenetic control.
- Support: negative interaction in both wind groups and both continents. Rejection: wind-pollinated respond less by more than
  0.3 with an interval excluding zero (this would confirm Fitter & Fitter at scale, which is also a result).
- Why it matters: it decides whether the pollen season and the flowering of insect-pollinated plants move apart.

## H2. Specialised flowers respond less to temperature than open flowers (the pollinator-constraint hypothesis; I expect a null)
- Background: specialised flowers (bilateral symmetry, corolla tube, bird or bee colours) have fewer visitor species (Yoder
  et al. 2020), and mismatch reviews expect specialists to be at risk (Memmott 2007; Hegland 2009). If selection ties their
  flowering to a pollinator season, their response to temperature should be weaker or cued differently. The textbook view of
  phenology physiology is the opposite: cues are abiotic, and floral form should not matter once flowering date and growth
  form are equal.
- Prediction (my prior): NO difference larger than 0.5 days per C for any of four marks, within families. A weaker response
  of specialised flowers of 0.5 or more would be the surprising outcome.
- Contrasts (4): corolla tube described against not (among species with corolla statements); corolla shape tubular / funnel /
  salverform / two-lipped against rotate / bell; bilateral against radial symmetry (statements, plus a family-level version:
  Orchidaceae, Lamiaceae, Fabaceae-Papilionoideae genera excluded from M3 because lineage); flower colour red / blue /
  purple against white / yellow. Herbs and woody species; controls as above.
- Support for the constraint: specialised flowers respond less by >= 0.3 in M2 and M3 with replication. Rejection: M2 and M3
  intervals within +-0.5 for all four marks.

## H3. Geophytes (bulb, corm, tuber) respond more to the preseason and less to the cold season than other perennial herbs
- Background: storage organs carry preformed flower buds and decouple flowering from the carbon of the current season; spring
  geophytes are the classic early, temperature-limited plants, yet their bulbs need cold (Khodorova & Boitel-Conti 2013), so
  warm winters should delay them. No comparison of geophytes with other herbs in days per degree across many species was found.
- Predictions: (a) T x geophyte negative (stronger advance, >= 0.5 days per C) among perennial herbs, also at equal flowering
  date; (b) the advance per degree of cold-season warming is smaller in geophytes than in other herbs (interaction positive),
  in the winter model of `sens` (preseason and cold-season anomaly jointly, cells with cold-season mean above -5 C).
  Rhizomatous species are a second contrast (expected between geophytes and the rest).
- Contrasts (3): bulb/corm/tuber against neither among perennial herbs; rhizome against none; cold-season x geophyte.
- Why it matters: a trait of form, read from floras, that predicts the response beyond flowering date and growth form.

## H4. Annuals respond less than perennial herbs (against Fitter & Fitter 2002)
- Background: Fitter & Fitter found annuals advancing more than congeneric perennials; the earlier round here found annuals
  respond LESS by 0.75 days per C with flora values and not with predictions. Open.
- Prediction: annual herbs respond less (interaction positive >= 0.3) in M2 and within families (M3) and genera (M4), in
  both continents; with the predicted layer the estimate is attenuated toward zero by misclassification.
- Contrast (1): annual against perennial among herbs. Extends an earlier test of this project; not new by itself.

## H5. Among woody species, deciduous species respond more than evergreen species
- Background: leaf-out of deciduous species is the temperature-cued event (Panchen et al. 2014); many deciduous trees flower
  before or with the leaves from preformed buds, evergreens flower on current growth. Not tested for flowering at scale.
- Prediction: T x deciduous negative (>= 0.5) among woody species, M2-M3. Contrast (1). Flora leaf persistence (5,288 species
  world-wide; coverage in the timing set may be low, then the predicted layer is the main layer and the result is rated lower).

## H6. Floral specialisation of the plant predicts whether its insect visitors drift from it
- Background: the paper finds the insect-flower interval changes little on average, with 11-19% of pairs changing by more
  than 2 days per C. Which pairs is unknown. Mismatch theory expects specialised relations to be most exposed.
- Prediction: the change of the interval (insect onset minus flowering onset) per degree differs between plants with
  specialised and open flowers by less than 0.5 days per C (null expected, following H2). The alternative that would
  surprise: visitors of tubular or bilateral flowers fall behind (interval change more positive by >= 0.5).
- Test: pair tables of `paper-e/insects` (bees, hoverflies, Lepidoptera at flowers; 30-65 N; bees also restricted to pairs
  within 30 days), interval ~ T + T x plant trait + covariates as there, fixed effects per pair x cell, errors two-way by
  block x year and insect species; within insect species (T x insect species absorbed) as the lineage control on the insect
  side, and within plant family on the plant side. Contrast (1 per group): corolla tube or bilateral (either mark) against
  open; flower colour as a secondary contrast.
- Support / rejection: as in the decision rule, replication = the three insect groups against each other.

## Not planned
Leaf traits, height and seed size against the flowering response have no mechanism I can state in advance beyond their link
with growth form and flowering date; they are not tested, so that the count of contrasts stays at eleven. Anything added
later is marked "post hoc" in the report.
