# Form within species across places and years (21-22 Dec 2026)

Plan and predictions: hypotheses.md (written before any score). Programs: ibex/score_photos.py, ibex/fit_within.py, summary.py.
Results: out/slopes-*.tsv (20 variants x 151 columns), out/summary.txt, out-close/ (post hoc close-up control).
Scores on IBEX: /ibex/project/c2014/hohndor/flopo-inat/within/scores (117 million photographs x 151 columns, float16, about 36 GB).

Data: 93.8 million photographs of 40,802 species (space), 91.2 million in 560,014 species-by-cell groups with 3+ years (years), 2008-2025, 2-degree cells, CRU monthly climate.

W1 supported. Within-species slopes across places correlate with the among-species slopes from flora labels: temperature r 0.60 (0.40 to 0.73), rain r 0.70 (0.46 to 0.84), 93 trait values; similar with observer fixed, first photograph only, and in three regions (Europe rain weaker, 0.27).
W2 supported. Slopes across years within a species and cell correlate with the slopes across places: temperature r 0.47 (0.24 to 0.65), slope 0.26; rain r 0.55 (0.37 to 0.71), slope 0.30. With observer fixed: r 0.55 and 0.64, slopes 0.39 and 0.44.
Counts over 143 outcomes (BH 5%): rain of the past 12 months 120, temperature 63; years shuffled within cells 2 and 0. Next year's weather: 43 and 38, with signs opposite to the cline (r -0.51, -0.35); within a group the demeaned anomaly of the next year correlates negatively with the current one, so this control is not clean.
Rain, same species and place, wetter 12 months: leaf width +0.047 within-species sd per log unit (z 17.6), leaf length +0.057 (12.8), height +0.061 (16.4), climbing, membranous leaves up; shrub habit, hairy leaves, seed length down. Same sign in North America, Europe and the rest; with observer fixed z 8 to 13.
Temperature, warmer 12 months: taller (z 4.6; 3.2, 2.1, 3.0 in the regions), more branched, evergreen score up. In cells below 5 C: leaf length z 5.6, width 6.6, height 4.2 (W3c supported).
W3a (fewer teeth where or when warmer) not supported: S z -0.7, T z +1.4. W3b partly: leaves larger where and when wetter (supported); smaller where hotter at low rainfall not seen. W3d supported for leaf hair (drier: hairier; S z -12.2, T z -3.3). W3e flower colour: clines present (white more where warmer), no consistent response across years.
Post hoc close-up control: on close-ups only (34.8 million) the year slopes equal those on all photographs (r 0.95-0.97, slope about 1); on leaf close-ups (14.0 million) rain r 0.91, slope 1.05; leaf length rain z 11.5.

Limits: effects are in model scores (sizes head, log scale, compressed toward the species value); a typical rain anomaly (0.18 log units) moves leaf width by about 0.01 within-species sd. No per-plant measurements were used to check that a score difference within a species is a size difference. Interval for W1 and W2 by resampling traits (the plan said cells; per-cell sums were not stored). Validity check against observer annotations not done.

## Validity against TRY single measurements (22 Dec 2026; rule in hypotheses.md; out/validity_try.tsv; validity_try.py)
Supported by the pre-set rule. Within species, cells where TRY measured larger plants have higher photograph scores:
height slope 0.012 (z 8.4; 13,438 species-cells, 2,624 species), leaf length 0.041 (z 4.4; 334 species), leaf width 0.027 (z 2.2; 293 species);
measured values permuted among cells of a species never reach these slopes (200 draws).
Size of the response: among species the same scores follow measurements with slopes 0.32 to 0.38 (r 0.83 to 0.96), so within a species the score moves
by 4 to 11% of what it moves among species for the same measured difference (noise in the TRY cell means lowers this figure too).
Reading: the direction of a within-species score difference is a real size difference; its magnitude in centimetres is not recovered.
TRY leaf area was not in the request and is not tested.

## Joint control with the following year (22 Dec 2026, post hoc; out-joint/)
Past and following 12 months in one model (71.7 M photographs). Rainfall: 124 outcomes respond to the past year, 23 to the following; leaf length, width, height z 16.5, 16.7, 14.2 (past) against -0.2, 0.2, -0.3 (following). Clean.
Temperature: 69 past, 36 following; leaf length and width respond to the following year (z 5.2) as much as to the past (3.0, 4.0). Not clean: temperature responses across years are reported with this limit; the paper leads with rainfall.
Paper restructured on 22 Dec (backups ~/tmp/np/r7/*.before-r7.tex; edit scripts there): new title, abstract, introduction, section and Fig. 4 (fig-within.pdf, fig_within.py), Supplementary Note 16, notes 16-24 renumbered to 17-25, consumer figure moved to Supplementary Note 22.
