# Agent `winners`: hypotheses, written before any outcome was looked at (20 Dec 2026, 13:40)

What I had seen when writing this: the column list and three example rows of the unit table of `paper-e/sens`, the earlier
reports (`climq/report.md`, `sens/report.md`), file headers of GloNAF and the Red List table. No slope by status, no
onset by status, no model output.

## Common design
- Outcome: season-centred onset (10th percentile of flowering photographs) of a species in a 2-degree cell and season
  year; units and anomalies of `paper-e/sens/data/units.parquet` (corrected window), seasonal species, 30-65 N (primary).
- "Response" = days of onset per degree C of preseason temperature anomaly. Group differences are interactions
  (anomaly x group) in the pooled model, never raw species slopes.
- Base model M0: species x cell fixed effects, anomaly, log rain anomaly, year, log n, log effort (as in `sens`).
- Main model M1: species x cell fixed effects AND cell x year fixed effects. The weather of a cell-year and the activity of
  its observers are then removed completely; an interaction is identified by species that sit in the same cell in the same
  year but differ in group. Covariates: log n. This is the primary estimate for every hypothesis.
- M2 = M1 + anomaly x flowering-date class (six classes of the season centre) + anomaly x family (family-specific slopes).
  M3 = M2 with genus-specific slopes instead of family (congeners).
- Errors: two-way clustered by species and by 6-degree block x season year. Robustness for every hypothesis: equal-number
  onset (10 random photographs), units with 20 or more flowering photographs, placebo with climate shuffled among years
  within species x cell (20 draws), and for species-level groups a permutation of the group label among species within
  family (500 draws).
- Smallest difference I count as relevant: 0.5 days per C (15% of the mean response of 3.3; Gallinat et al. 2025 report
  0.7). "Supported": interval excludes zero in the predicted direction in M1 and M2, sign kept in the robustness runs, and
  the same sign with an interval excluding zero in at least one independent subset. "Rejected": interval lies within
  -0.5 to +0.5, or excludes zero in the opposite direction. Otherwise "undetermined".
- Replication subsets fixed now: North America / Europe with western Asia / eastern Asia; season years up to 2021 / from
  2022; southern hemisphere 23-60 S; random halves of the species.

## H1. The same species responds more strongly per degree in its introduced than in its native range
- Prediction (from Willis 2010, Zettlemoyer 2019: invaders are the plastic ones, and release in the new range): the
  anomaly x introduced-cell interaction is negative (stronger advance where introduced).
- Rival prediction (Ramirez-Parada 2024: plasticity is a species property): no difference.
- Units: species with units in both a native and an introduced cell (WCVP status of the botanical country in which the
  majority of the species' photographs of that cell lie). Test: M1 plus species-specific slopes (anomaly x species), so the
  interaction compares a species with itself, relative to the other species of the cell and year. Also M0 with
  anomaly x continent and anomaly x mean preseason temperature and its year-to-year SD (reported as second definition).
- Why it matters: separates "aliens are plastic species" from "being alien makes a species track more".

## H2. Introduced species respond more strongly than native species in the same cell and year
- Prediction (Willis 2010, Wolkovich 2013, Calinger 2013, Gallinat 2025): interaction negative, around -0.7 days per C.
- Test: M1, M2, M3 on all units with a status; interaction anomaly x introduced. Also by growth class where a flora value
  exists (annual, woody). Dose: naturalised (in GloNAF 2.02 for any region) against introduced but not listed.
- Counts as contradicting the textbook if the interval lies within +-0.5 or the sign is positive across continents: the
  claim "non-natives track climate more closely" would then not generalise beyond the five sites and eastern North America.

## H3. Among native species, those that have naturalised elsewhere track more closely at home
- Prediction (tracking as a trait of successful species): anomaly x log(1 + number of GloNAF regions) negative, in
  native-range units only; binary version naturalised anywhere against never.
- Test: M1, M2, M3. Species-level moderator, so label permutation within family.
- Matters because it asks whether tracking is a property that precedes success, free of the new-range environment.

## H4. Species with weak responses are at higher extinction risk
- Prediction (Willis 2008): anomaly x threatened is positive (weaker advance for CR/EN/VU than for LC), and NT lies between.
- Data: Red List categories in the Bachman et al. 2024 table (`observed_threat`, `category`) on disk. Assessed species
  only; native-range units. Test: M1, M2. Feasibility unknown: the earlier round found only 15 threatened species with a
  species slope; the pooled interaction uses every unit, so more species enter. If fewer than 30 threatened species or the
  interval is wider than +-1.5, verdict "undetermined", stated as such. Not new as a question (Q1 of `climq`); new only as
  a pooled interaction.

## H5. Species with weak responses lose recorded occupancy
- Prediction (Willis 2008, Hulme 2011): anomaly x occupancy trend is negative (species gaining ground are the strong
  responders), in native-range units.
- Occupancy trend per species, two definitions fixed now: (a) change of the log-odds that a plant photograph of a cell
  shows the species, 2022-2025 against 2015-2019, pooled over cells by Mantel-Haenszel, cells with 200 or more plant
  photographs in each period; (b) rarefied occupancy: expected number of cells in which the species is detected when
  each cell's later photographs are thinned to the earlier number (hypergeometric), late / early, log ratio. Both are
  relative to all plants, so the growth of the platform cancels. The trend enters standardised.
- This is the weakest measure (observer habits change; a species photographed more often relative to others is not
  necessarily more abundant). A positive result here alone would be rated weak. Period 2020-2021 left out as a gap.
- To avoid the same photographs driving both sides, the response is estimated on flowering onset, the trend on counts
  of all photographs; reported also with the trend computed only in cells that contribute no timing unit of that species.

## H6. Within a species, cells near the warm edge of its thermal range respond less than cells near the cold edge
- Prediction (chilling and photoperiod limits at the warm edge; bears on trailing-edge contraction): anomaly x position
  is positive (weaker advance toward the warm edge). Rival (Park 2018, Love & Mazer 2021, Gallinat 2025): stronger where
  warm. The sign is disputed, so either clear answer settles something.
- Position of a cell in the species' thermal range: (mean annual temperature of the cell - 5th percentile) / (95th - 5th
  percentile) over all 2-degree cells where the species has 5 or more photographs anywhere on Earth (not only cells with
  timing units). Species with a 5-95% span of 4 C or more and 8 or more occupied cells. Native-range units (primary), all
  units (secondary). Second definition: the same with latitude (poleward position).
- Test: M1 + anomaly x position + anomaly x species-mean position (so that the position coefficient is within species),
  then with species-specific slopes. Because cell x year effects are in the model, the absolute warmth of the cell (known
  to weaken the response, `sens`) cannot produce the result: two species in the same cell and year, one at its warm edge
  and one at its cold edge, are compared.
- Effect stated as the difference in days per C between the cold edge (position 0) and the warm edge (position 1).

## Order of work
Build status, groups and positions without looking at onset; fit all models in one script; then replication and placebo
for whatever is non-null; anything added later is marked post hoc.

## Correction note (added 20 Dec 2026, after the results; nothing above was changed)
The time "13:40" in the title is wrong: I wrote it without looking at the clock. The file was first saved at 12:57 and the
first model run finished at 13:03 (see `main.log`). This note changed the file's modification time. Deviations from the
plan above are listed in `report.md`.
