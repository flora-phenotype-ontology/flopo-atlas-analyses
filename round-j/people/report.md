# People, size and range: J9 (use) and J8 (flower size and range) deepened (27 Dec 2026)

Plan fixed before the outcomes: `hypotheses.md`. Unit: species. Model unless said otherwise: genus fixed effects, native
botanical countries (log2, squared), absolute latitude (and squared), temperature, precipitation, source floras, WCVP
life form; errors clustered by family. Sizes per doubling. Effects on a 0/1 outcome are a share of the mean rate among
the species in that test (the pilot divided by the rate over all species, so its percentages were a little higher).
Every number names its table in `out/`. Tests marked "post hoc" were added after a result was seen.

## One-sentence findings

**A (use).** Within genera and at equal range, climate and life form, the species with a recorded human use are the
larger ones in every organ, about half of this difference remains at equal specimens, photographs, Wikipedia coverage,
year of description and sequencing, and the organ that counts most is the organ that is used (fruit for food, height for
materials, petal for ornamental use), while medicine follows overall size with no organ standing out.

**B (flower size and range).** The pilot result does not hold as a general rule: across all species it is carried by
the smallest printed petal length alone, which floras lower for widespread species; it holds, on every test including
the cautious one and the tree, only in annuals, where a doubling of petal length goes with about 10 to 15% fewer native
countries, and petal length is a valid marker of selfing in the one data set where we could check it.

## A. Use: verdict per hypothesis

Data: World Checklist of Useful Plant Species 2020, 38,482 accepted species matched; 23,016 of our 106,111 species have a
recorded use, 17,486 a medicinal one (`out/b0_counts.tsv`).

| Test | Verdict | Key numbers (table) |
|---|---|---|
| A0 printed values | **passes** | Smallest printed value alone: height z 10.1, fruit length 5.5, petal length 4.9, flower diameter 4.7, leaf length 3.5 for any use; species with one statement only: z 4.2 to 6.9 (`a0_printed.tsv`). Used species do get wider printed spans (z 5.7 to 6.9, same table), so the cautious value was needed. |
| A1a attention in the model | **use beyond attention, by the rule; about half remains** | Any use, per doubling, before and after all five attention measures: height 8.0% to 4.4% (z 10.1 to 6.1), fruit length 7.9% to 5.2% (z 7.5 to 5.2), petal length 10.7% to 6.7% (z 5.5 to 4.1). Medicine: height z 5.6, fruit 5.5, petal 3.5 after attention (`a1_attention.tsv`). |
| A1b reverse | **attention is not made by use** | Petal length on photographs 0.24 log2 per doubling, 0.17 with the ten use flags, 0.16 among unused species (z 6.1, 5.2, 4.2); height on specimens 0.22, 0.20, 0.22 (`a1_attention.tsv`). Used species have 3.4 times the photographs and 2.2 times the specimens of unused congeners and were described 28 years earlier (`a1_use_on_attention.tsv`). |
| A1c no-attention strata | **weak: fails for medicine and flowers** | Species never photographed: height z 4.3 (any use), 3.8 (medicine); petal length 2.5 and 0.6; fruit length 2.4 and 0.9. Species with at most 5 specimens: nothing beyond z 2.4 (`a1_attention.tsv`). |
| A2 abundance, range measure | **range measure irrelevant; single-country species fail at equal attention** | Summed area or latitudinal extent in place of the country count changes nothing (z identical to one decimal). Species of one country: height z 4.9, 1.1 after attention; petal 2.0, 1.1 (`a2_range.tsv`). |
| A3 S1 flower size and medicine, no ornamental use | **holds, weak with plant size in the model** | Petal length 8.8% per doubling, z 4.0; 3.0 after attention; 2.6 with height and leaf length. Flower diameter z 3.1, 2.3, 3.0 (`a3_sharp.tsv`). |
| A3 S2, S3 flower size and materials, poison | **weak / absent** | Petal: materials z 2.7 (1.1 with height and leaf), poison z 2.1 (0.8) (`a3_sharp.tsv`). |
| A3 S4 leaf size and food in fleshy-fruited species | **absent, as utility predicts** | Leaf length 0.5%, z 0.1; fruit length in the same species 29%, z 3.9 (`a3_sharp.tsv`). |
| A3 S5 four organs in one model | **petal weak for medicine: by the rule, not apparency** | 8,418 species. Medicine: height z 2.3, fruit 2.6, petal 2.2, leaf 0.5; no organ differs (Wald p 0.42), mean of the four z 5.0, 2.7 after attention. Food: fruit only (18%, z 3.1). Materials: height (12%, z 3.6). Ornamental and environmental: petal (25%, z 5.3). Used organ minus the mean of the other three: food z 2.5, materials 2.7, ornamental 3.8, fuel -0.8 (`a3_sharp.tsv`, `a9_specificity.tsv`; the formal difference test is post hoc). With three organs and 16,652 species petal keeps z 3.4 for medicine (`a3_sharp.tsv`). |
| A4 categories and continents | **general, weaker in tropical Asia and South America** | 7 sizes x 11 outcomes: 40 of 77 beyond z 3 (0.2 expected), 75 of 77 positive; 26 of 77 after attention. Single-continent species, tests with enough species: 14 of 52 beyond z 3 (0.1 expected), 51 of 52 positive; height holds in Africa, temperate Asia, tropical Asia, North America (z 3.4 to 7.7), weak in South America (2.4) and Europe (2.1) (`a4_grid.tsv`, `a4_summary.tsv`). |
| A4 placebo (leaf apex and base states) | **fails my rule, though far below sizes** | 5 of 110 beyond z 3 (0.3 expected; rule allowed 3 times chance): cordate base positive, acuminate apex negative; median absolute z 0.81 against 3.1 for sizes (`a4_summary.tsv`). Both states go with leaf size and habitat, so the model does not remove every difference between used and unused species. |
| A5 categorical traits | **few survive; colour and spines do not** | 9 of 99 states at 5% false discovery for any use, 8 for medicine. Achene fruit negative (z -8.3), nut positive (6.0), tree habit positive (4.4; 1.1 with height), white flowers negative (-3.8), hairy leaves positive (3.0), annual negative for medicine (-4.4). No coloured-flower state passes; spines z 0.1 (`a5_categorical.tsv`, `a5_summary.tsv`). No latex trait in the table. |
| A6 tree | **holds for height; weak for flowers in medicine** | Independent pairs within genera: height 8,519 pairs, z 6.0 (any use), 5.3 (medicine), 61% of informative pairs in the predicted direction; petal length 4,287 pairs, z 4.2 and 2.5; fruit length z 2.5 and 3.2 (`p1_phylo.tsv`). |
| A7a Duke's ethnobotanical database | **same pattern in all species; the pure replication has no power** | 6,537 species with a medicinal record. All species: height z 5.4, fruit 4.0, petal 3.8. Among species not medicinal in the checklist only 1% are in Duke: z 1.2, -0.3, 0.9 (`a7_independent.tsv`). |
| A7b food plants added in 2026 | **replicates** | 4,333 food species absent from the 2020 checklist against congeners in neither list: height 11% per doubling (z 4.9), fruit length 12% (4.0), petal length 16% (3.8), leaf length 6% (3.7); after attention z 2.6, 3.0, 3.2, 3.1 (`a7_independent.tsv`). |
| A7c dose | **holds** | Among used species the number of use categories rises with height (z 7.9), fruit length (7.1), petal length (6.1) (`a7_independent.tsv`). |

Plain sizes (`a8_fifths.tsv`): among species of one to three countries, the tallest fifth of a genus has a recorded use
in 11.7% of species, the shortest fifth in 6.0%; for fruit length 12.9% against 8.5%, for petal length 9.0% against 5.4%.

Reading. Three things are true at once. Used species are the well-known ones, and attention takes half of the size
effect; in species nobody photographs or collects much, little is left except for height. A part is utility: with the
organs in one model, food follows fruit, materials follow height, ornamental use follows the petal, and leaf size in
fleshy-fruited species says nothing about food. Medicine follows overall plant size with no organ of its own, which is
what "people use what they notice and can find" predicts, but the flower-specific version of that idea fails (S5,
colour, spines).

## B. Flower size and range: verdict per hypothesis

| Test | Verdict | Key numbers (table) |
|---|---|---|
| B0 printed values | **decisive, against the general result** | Per doubling of countries floras print a smallest petal length 0.050 doublings lower (z -7.4) and an unchanged largest one (z -0.4). Range on petal length: species value -0.066 (z -4.3); smallest printed value -0.120 (-6.8); largest printed value -0.004 (-0.4); arithmetic midpoint -0.053 (-3.7); species with a single printed value -0.042 (-2.0) (`b0_printed.tsv`, `b0_widening.tsv`). My rule named the smallest value as the test. That was the wrong way round for a negative effect: the widening of printed ranges pushes the smallest value down in widespread species, so the cautious test is the largest value, and it shows nothing. Fruit length shows the pure artefact: smallest -0.051, largest +0.055, centre 0. |
| B1a petal length marks selfing | **holds** | Grossenbacher 2015 mating systems, 194 species shared, 75 with petal length and a clear mating system in 5 clades (mostly Clarkia and Oenothera): selfers have petals 0.84 doublings shorter (44%), z -5.6, permutation p < 0.001; height does not differ (z -0.1) (`b1_gross.tsv`, `b1_gross_counts.tsv`). |
| B1b their result with our ranges | **reproduced** | Selfers against outcrossers of a clade, 147 species in 11 clades: 0.87 doublings more countries (1.8 times; they report 1.5 to 2 times), z 3.8; summed area z 3.6; latitudinal extent z 5.1; highest latitude 4.5 degrees further (z 2.6). Their sister pairs alone (50 pairs in our table): same sign, z 2.0. Our country counts follow their range areas (rank correlation 0.50; 0.38 within genera) (`b1_gross.tsv`). |
| B1c petal and range in their clades | **weak, same sign** | -0.40 doublings of countries per doubling of petal length, z -1.9, permutation p 0.08; with mating system in the model neither term is separable (75 species) (`b1_gross.tsv`, `b7_gross_joint.tsv`). |
| B1 Moeller 2017 | **not done** | The Dryad file needs a token; download was refused. |
| B2 range measures | **not robust by the rule** | Petal length: countries z -4.3, summed area -2.4 (rule asked 3), latitudinal extent -6.1, level-2 regions -4.4 (`b2_measures.tsv`). |
| B3 plant size | **not the explanation** | With height and leaf length -0.120 (z -5.4); five sizes jointly -0.23 (z -7.3) (`b3_simple.tsv`). |
| B3 life span | **the result lives in annuals** | WCVP annuals -0.232 (z -6.0; 2,314 species, 283 genera); perennial herbs -0.015 (-1.1); woody -0.055 (-3.0). Flora-stated annuals -0.176 (-4.4), perennials -0.052 (-1.4) (`b3_simple.tsv`). Post hoc, in annuals: largest printed value -0.144 (z -3.7), summed area -0.176 (-4.1), latitudinal extent z -5.7, with height and leaf length -0.31 (-7.2), leaving out any one of the eight largest families z -5.2 to -6.9; seed and fruit length and number of flowers show nothing in annuals (z -1.0 to 1.0). Not annual: species value -0.037 (-3.0), largest printed value +0.021 (+1.9) (`b7_annuals.tsv`). |
| B3 hybrid-rich and apomictic genera | **no influence** | Without them -0.071 (z -4.5); in them +0.10 (z 1.4, 767 species) (`b3_simple.tsv`). |
| B3 wind-pollinated families | **control not possible** | 17 species with a petal length (`b3_simple.tsv`). |
| B3 floras | **heterogeneous; partly explained by annuals (post hoc)** | 11 of 15 floras negative, heterogeneity Q 31.4 on 14 df, p 0.005 (`b3_floras.tsv`, `b3_floras_heterogeneity.tsv`). Flora of China: all species +0.004 (z 0.2), annuals -0.175 (z -3.7), not annual +0.037; World Flora Online annuals -0.236 (-3.7); Flora of North America annuals -0.230 (-2.6). Central Africa: no effect in either group (255 annuals). Share of single-country species and spread of range within genera do not differ between floras (`b7_floras_annual.tsv`, `b3_floras.tsv`). |
| B3 display | **petal and flower number do not act as one variable** | Jointly: petal -0.042 (z -1.3), number of flowers +0.092 (z 4.6), 10,355 species (`b3_simple.tsv`). |
| B3 other choices | shown | Family instead of genus effects z -1.4; errors by genus z -4.8; described before 1850 -0.152 (z -6.0), from 1950 -0.009 (-0.8) (`b3_simple.tsv`). |
| B4a latitude | **fails** | Interaction with latitude z -0.2 (`b4_latitude_islands.tsv`). The pilot's "strongest above 40 degrees" does not stand. |
| B4b islands | **fails** | Island endemics against mainland congeners: petal length +0.001 doublings (z 0.0); small islands z -0.4. Species on islands and mainland have petals 0.055 doublings shorter (z -3.1), but leaves (-4.6) and seeds (-3.2) are smaller too, so this is not specific to flowers (`b4_latitude_islands.tsv`). |
| B5 tree | **weak overall, holds in annuals** | Pairs within genera: all species -0.089 (z -2.2, 4,287 pairs); annuals -0.43 (z -4.6, 334 pairs, 184 against 116 by sign, p 0.0001), largest printed value in annuals -0.30 (z -3.3); not annual -0.026 (z -0.7) (`p1_phylo.tsv`). |
| B6 link to attention | reported | Photographs per doubling of petal length: +0.14 log2 in total (z 3.7), +0.24 at equal range (z 6.1); a doubling of countries multiplies photographs by 2.4. So the smaller ranges of large-flowered species hide about two fifths of the attention their flowers draw. Photographs per country +0.21 (z 5.5). Fifths of petal length within genera, smallest to largest: 6.9 to 5.9 countries on average, 64 to 67% photographed, 20 to 25% used (`b6_attention.tsv`, `b6_fifths.tsv`). Since the range effect itself is in doubt outside annuals, so is this decomposition. |

Reading. In annuals a larger flower goes with a smaller range in the species value, the cautious printed value, three
range measures and on the tree, and nowhere else. Annuals are where selfing with reduced flowers is common, petal length
tracks known mating system, and Grossenbacher's selfer advantage reappears in our ranges. The size in annuals (about a
tenth to a seventh fewer countries per doubling) is roughly a fifth of what a pure selfer-outcrosser contrast gives,
as expected from a noisy marker. Baker's law on islands and a latitude gradient find no support here.

## What is new against the literature

Opened and read in the relevant parts: Grossenbacher et al. 2015 (preprint PDF; methods, results, their Zenodo data and
scripts), Moeller et al. 2017 (PDF), Pironon et al. 2024 (PDF), de Aledo et al. 2025 (preprint PDF), Razanajatovo et
al. 2016 (PDF), the 2020 checklist itself. **Abstract only** (publisher pages refused the download): Camara-Leret et al.
2017, Goodwillie et al. 2010. **Not read at all**: Gaoue et al. 2017, so nothing here may be phrased as a test of the
hypotheses named in that review until someone reads it.

- Use. Camara-Leret 2017 (abstract): 208 palms, four traits, one continent; large and widespread species preferred,
  different traits for different uses. de Aledo 2025: 1,856 Amazonian woody species, nine communities; medicine with
  large stem diameter and seed mass. Pironon 2024: 35,687 used species, geography, no morphology. New here: all
  flowering-plant families, about 60,000 species within genera, organs separated in one model, attention measured and
  held, replication on 4,333 food plants added after 2020. The organ-by-use pattern is Camara-Leret's result
  generalised, not a new idea; the attention half is new.
- Range. Grossenbacher 2015: 20 clades, measured mating system, selfers 1.5 to 2 times the range. New here: their
  result reproduced with independent ranges; petal length validated as a marker; a flower-size test over 2,300 genera
  that turns out to hold only in annuals; and the finding that printed size ranges widen with range, which any study
  taking sizes from floras has to handle.

## Weakest points

1. B rests on a subgroup (annuals) that was planned as a check, not as the claim; the cautious test inside annuals is
   post hoc. The general claim failed its cautious test.
2. Mating-system validation covers 75 species in 5 clades, nearly all Onagraceae; no outcrossing rates (Moeller) were tested.
3. Ranges are counts of botanical countries of unequal size; summed area is weaker (z -2.4 overall, -4.1 in annuals).
4. A: use lists and attention share sources (herbaria, floras, Kew databases); attention is partly caused by use, so
   "half remains" is a bound, not an estimate. In unphotographed and single-country species little remains.
5. A: the placebo failed its threshold (5 of 110), so residual differences between used and unused congeners exist.
6. A: organ specificity rests on 8,418 species with all four organs; contrasts are z 2.5 to 3.8, the difference test post hoc.
7. A: the Duke replication is not independent in species (87% of its medicinal species are medicinal in the checklist too; computed from `out/base.parquet`); only the food replication is clean.
8. Cultivation may enlarge described organs of crops; not separated (no cultivated flag used).
9. Both: sizes come from flora text; within-genus differences in how floras describe well-known species remain possible beyond A0.

## Proposed Results paragraphs

**Use (to follow the attention paragraph).** The plants that people use are drawn from the same end of each genus.
Among species of the same genus with equal native range, climate and life form, those with a recorded use in the World
Checklist of Useful Plant Species are taller and have longer fruits, petals and leaves than their unused relatives;
among species confined to one to three botanical countries, the tallest fifth of a genus is used about twice as often
as the shortest. Part of this is knowledge: used species are also collected, photographed and written about more, and
about half of the size difference remains when these are held equal. Part is the use itself. With four organs in one
model, food plants stand out by their fruit, sources of materials by their height and ornamental plants by their
petals, whereas medicinal plants are larger overall with no organ of their own. Food plants recorded only after 2020
show the same differences. Flower colour and spines do not distinguish used species (Fig. X a,b; Supplementary Note N).

**Flower size and range.** Selfing species are expected to spread more easily than outcrossing relatives and have
larger ranges in the twenty clades where mating system is known. In the species we share with that study, selfers have
petals almost half as long as outcrossers of the same clade and occupy nearly twice as many botanical countries. Across
all genera, however, flower size predicts range only in annuals, where a species with petals twice as long occupies
roughly a tenth to a seventh fewer countries, in the cautious reading of the printed sizes and on the phylogeny alike.
In perennial herbs and woody plants the relation disappears once we allow for the wider size ranges that floras print
for widespread species. Neither island endemics nor high latitudes show smaller flowers (Fig. X c,d; Supplementary Note N).

## Draft Supplementary Note N: use, flower size and range

*Data.* Use: World Checklist of Useful Plant Species 2020 (CC BY), 38,482 accepted species matched through IPNI
identifiers, ten use categories. Replication lists: World Checklist of Food Plants 2026 (figshare
10.6084/m9.figshare.31441615; species absent from the 2020 checklist, 4,333 in our table) and Dr. Duke's Phytochemical
and Ethnobotanical Databases (USDA, CC0; 6,537 species with a medicinal record). Attention: GBIF specimens and
human observations, Wikipedia languages, year of the basionym, presence in the GenBank tree. Range: native botanical
countries (WCVP), their summed area from the level-3 polygons (spherical area), span of their centroid latitudes.
Mating system: Grossenbacher et al. 2015 (Zenodo 4994066), 529 species, 194 in our table.

*Model.* Species as units; genus fixed effects; native countries (log2 and squared; not in range models), absolute
latitude (and squared), temperature, precipitation, source floras, life form; family-clustered errors. Hypotheses,
decision rules and the island list were written before the outcomes (hypotheses.md, b0_islands.txt).

*Printed size ranges.* Floras give a smallest and a largest value. Both used and widespread species receive wider
spans. For a positive relation we therefore report the smallest printed value as the cautious test, for a negative
relation the largest. Use passes for every organ (Table: a0_printed). For range, fruit length shows the artefact in
pure form (smallest value down, largest up, centre unchanged), petal length shows a lower smallest value and an
unchanged largest value over all species, and a lower value on both in annuals (Tables: b0_widening, b7_annuals).

*Use.* Tables a1 to a9 as listed above: attention models, strata without attention, organ contrasts fixed in advance,
joint model of four organs, eleven outcomes by seven sizes, single-continent subsets, placebo leaf-shape states (5 of
110 beyond z 3), categorical states with false-discovery control, independent pairs on the Smith and Brown tree, and
the two replication lists.

*Range.* Tables b1 to b7 and p1: validation against known mating systems, four range measures, life span, hybrid-rich
genera, floras with heterogeneity test, latitude interaction, island endemics, tree pairs, and the combination with
photographs. Failed or not possible: latitude interaction, islands, wind-pollinated control (17 species), outcrossing
rates of Moeller et al. 2017 (file not obtained).

*Limits.* As listed under weakest points.

## Not done

Moeller 2017 outcrossing rates (Dryad refused the download without a token); Razanajatovo 2016 selfing-ability table
(publisher page unavailable); MPNS itself (not openly downloadable; Duke used instead); Pironon 2024 data (the 2020
checklist it is built on was used); full texts of Camara-Leret 2017, Goodwillie 2010, Gaoue 2017; cultivated status of
used species; a full phylogenetic regression (independent pairs were used instead); ploidy.

## Files (all under /mnt/data1/leechuck/paper-j/people/)

- `hypotheses.md`, `b0_islands.txt` (fixed before outcomes), `report.md`
- Scripts: `lib.py`, `b0_build.py`, `a1_use.py`, `a5_categorical.py`, `a8_plain.py`, `a9_specificity.py`, `b1_range.py`,
  `b2_widening.py`, `b5_gross.py`, `b6_extra.py`, `p1_phylo.py`, `f1_figure.py`
- Figure: `fig_people.pdf`, `fig_people.png` (183 mm; a use and attention, b organ by use, c selfers, d range by life span)
- Tables in `out/`: `base.parquet`, `b0_counts.tsv`, `b0_areas.tsv`; `a0_printed`, `a1_attention`, `a1_use_on_attention`,
  `a2_range`, `a3_sharp`, `a4_grid`, `a4_summary`, `a5_categorical`, `a5_summary`, `a7_independent`, `a8_fifths`,
  `a9_specificity`; `b0_printed`, `b0_widening`, `b1_gross`, `b1_gross_counts`, `b1_gross_species`, `b2_measures`,
  `b3_simple`, `b3_floras`, `b3_floras_heterogeneity`, `b4_latitude_islands`, `b6_attention`, `b6_fifths`,
  `b7_annuals`, `b7_floras_annual`, `b7_gross_joint`; `p1_phylo` (all `.tsv`)
- Logs in `log/`; downloads in `dl/` (gross, wcfp, duke, wgsrpd); extracted paper texts in `lit/`
