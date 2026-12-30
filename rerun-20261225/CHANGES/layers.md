# Fig. 1c, Note 10, Note 16 photograph states: recomputed on release 20261225-2100 (26 Dec 2026)
Scripts and outputs: `/mnt/data2/leechuck/paper-g/layers/` (final.py, rel.py, cov.py, gift.py, intro/f_states.py). Each was first run on the old
data. Reproduced exactly: 115,836; 81,127; 79,843; 40,443; 678,430; 930,723; 19/31/40%; 14/39%; 14/76%; x4.2; x2.7; 369,579; 52,852.

## Errors in the present text (not caused by the new release)
1. Note 10, last paragraph: 1.52 M values / 105,609 species / 930,723 sizes are those of an internal table of 13 December, not of any
   release. Since 16 December the releases also predict for species with photographs and no sheets.
2. Fig. 1c plots 115,836 flora species = species with a categorical value only (117,490 names). The caption's 118,288 names include
   species with only a measurement; matched they are 116,589.
3. "40% with predictions" (also S. America 39%, China 76%) uses the internal table of 13 December; with the released predictions it is 55%.
4. 369,579 and 52,852 come from the label files of 24 November (v5/v3), the 118,288 from v6/v4.

## New values (release 20261225-2100, labels v6/v4)
| what | in the text | new |
|---|---|---|
| flora, names / accepted | 118,288 / 115,836 | 118,328 / 116,628 |
| photographs, names / accepted (species with a released prediction) | 146,223 / 144,451 | 145,723 / 143,971 |
| of these without flora value, names / accepted | 81,127 / 79,843 | 80,620 / 78,948 |
| sheets, names / accepted | 101,941 / 101,035 | 101,935 / 101,482 |
| of these without photograph prediction, names / accepted | 40,925 / 40,443 | 40,926 / 40,553 |
| categorical predictions where the floras state nothing | 1.52 M, 105,609 species | 3.19 M (3,189,983), 186,186 species |
| both models agree | 678,430 (0.82) | 679,082 (0.82) |
| models disagree | 190,473 (0.59) | 187,682 (0.59) |
| sheets only | 598,422 (0.73) | 596,165 (0.73) |
| photographs only | 55,769 (0.74) | 1,727,054 (0.74) |
| predicted sizes and counts | 930,723 | 1,896,742 |
| height, curated / +flora / +predictions | 19 / 31 / 40% | 19 / 31 / 55% |
| South America, curated / all | 14 / 39% | 14 / 55% |
| China, curated / all | 14 / 76% | 14 / 79% |
| leaf length, seed length from flora | x4.2, x2.7 | unchanged |
| flora values without a GIFT value, 13 traits | 369,579 | 367,809 |
| flower colour, same | 52,852 (GIFT 1,809) | 57,084 (GIFT 1,809) |

146,223 stays right as the number of species the photograph model was run on; 145,723 have a prediction in the release.
Not recomputed (models and their evaluation unchanged): 0.813, 0.634, 71.1%, 99.4%, 363,671; curated 260,274; the height-bias paragraph.
Error factor "1.3 to 1.6" holds for lengths and heights; per trait the counts range from 1.1 (sepals) to 1.9 (seeds): `predicted/summary.json`.

## Note 16, states read from photographs (89 states), other continents only
r with native slopes 0.87 -> 0.86; Old World 0.62 -> 0.62; New World 0.64 -> 0.65; ratio of slopes 0.71 -> 0.72;
shuffled within continents 0.41 -> 0.41, maximum 0.48. Conclusion unchanged. (`layers/intro/out/f_photo.log`, `g5_photo.tsv`)
