# Leads in which traits typed by organ, for very many species, are the point (25 Dec 2026)
Written before any outcome of these tests was computed. Everything added later is marked post hoc.
Why noise is tolerable: every test compares organs or species inside one genus or one family, so noise in a trait value weakens all
comparisons alike and cannot make flowers and leaves move in opposite directions.

## A. Relatives that live together: flowers diverge, leaves do not
Pairs of congeneric species. Together = share a fine cell (0.25 degree) of photographs; apart = no shared fine cell although both occur in the same continent. 
Outcome: difference of a trait (flora labels: 1 - overlap of allowed states; photographs: disagreement). Genus effects.
- A1: flower traits (colour, corolla shape, flower diameter, inflorescence) differ MORE among pairs that live together than among pairs that live apart; leaf traits do not, or less so. Statistic: difference flower minus leaf of the standardised effect.
- A2: median flowering day differs more among pairs living together (at equal latitude).
- A3 (placebo): the flower excess is absent in wind-pollinated families (Poaceae, Cyperaceae, Juncaceae, Fagales).
- Null: species of a genus exchange their complete trait rows (Mantel permutation inside the genus), so pairs keep their geography.
- Controls: climate and latitude distance of the pair, same growth form, both species from one flora source; replicated on photograph-read traits; dated tree for a subset.
- Rejected if flower minus leaf is not above the null at P<0.01 in flora labels, or changes sign in photograph values.

## B. The hidden flora: what do plants look like that science found late?
Year of first publication (basionym year) against traits, within genus, with range size, latitude and region held.
- B1: later described species are smaller (height, flower) and carry inconspicuous flowers (green, brown, white against red, yellow, blue).
- B2: the relation fitted on species described before 1970 predicts the form of those described 1990 to 2025 (rank correlation of trait shifts over all classes > 0.5).
- Rejected if within-genus effects vanish when range size is held.

## C. Insects move between unrelated plants of the same leaf form
Herbivorous insects with hosts in two or more families (GloBI). For host pairs of different families of one insect, are the leaves more alike than those of a host and a random species of the same family as the second host, of the same growth form and continent?
- C1: leaf traits (hair, texture, margin, shape, complexity, size, spines) more alike than the null; C2 (placebo): flower traits less so.
- Rejected if the leaf excess is not above that of flower traits.

## Outcomes so far (25 Dec 2026)
A REJECTED: congeners sharing a cell are more alike in all organs (about 4-5% less distance), flowers as much as leaves. C REJECTED: excess of leaf likeness not above flower colour; plant size carries most. B1 supported, small effects.

## D. Which plants do people see? (written after B, before any attention measure was joined to traits)
Attention channels per species, produced by different people: photographs (iNaturalist/GBIF human observations), herbarium specimens (GBIF), Wikipedia languages (Wikidata sitelinks), DNA sequence (tip in the GenBank tree), Red List assessment, year of description.
Outcome: channel at equal native range size (countries), latitude, climate, continent, within genus. Traits from FLORAS only (photograph-read traits depend on photographs).
- D1: species with large and coloured flowers (red, blue, pink, yellow, orange) are photographed more than congeners with small, green or brown flowers, also at equal number of herbarium specimens. 
- D2: the trait effects agree across channels (rank correlation of effects over all trait states > 0.4 between photographs and each other channel).
- D3 (placebo): traits that nobody sees at a glance (seed length, number of stamens and styles, stem shape) have much smaller effects than flower size, colour, height.
- D4 (consequence): among species predicted to be threatened, inconspicuous form lowers the chance of a Red List assessment and of any photograph.
- Rejected if flower size and colour effects on photographs fall below 10% per doubling / between colours at equal specimens, or if D2 fails for at least three channels.

## D, first outcome (photographs from the iNaturalist table; specimens and Wikipedia incomplete)
Effects agree between photographs, year of description and sequencing (rank correlation 0.60 to 0.64 over about 100 trait states); Red List weaker (0.31); Wikipedia (3 of 10 parts) near 0, so D2 is open.
Next, written before running: 
- D5 joint model: flower size keeps its effect on photographs, discovery and sequencing with height, leaf length and seed length in the model; leaf length and seed length do not have a comparable one (placebo).
- D6 universality: the flower-size and height effects on photographs have the same sign on each continent and in species described before and after 1900.
- D7 databases: the same traits predict that a species has a curated height or trait value in TRY, GIFT or AusTraits, so knowledge of traits is filtered by the traits.
- D8 threat: at equal range, species of small flowers predicted to be threatened are assessed less often.

## Outcomes, second batch (25 Dec 2026)
D5 supported for photographs, discovery, sequencing (flower +0.22, +0.024, +0.014 per doubling with height and leaf length in the model; leaf length null). D6 supported on the 4 continents with >500 species, all periods, 17 of 21 families.
D7: databases follow height (z 11.5) and hardly flowers (z 2.1, none at equal photographs). D8 NOT supported (z 1.4 in threatened species). D2: discovery 0.64, sequencing 0.60, Red List 0.31, Wikipedia 0.03 (3 of 10 parts): fails for two channels so far.
B2 NOT supported over all classes (rank r 0.30 and 0.12); size traits keep their sign in all three periods. Sizes in plain terms: species of 1-3 countries, outer fifths of a genus: photographed 38 vs 43% (flower), 37 vs 45% (height), curated trait value 21 vs 28% (height), described 15 years earlier (height).
Open: equal numbers of specimens (GBIF SQL download, data/gbif_key.txt), Wikipedia complete. Closest work: Adamo et al. 2021 Nat Plants 10.1038/s41477-021-00912-2 (title read only).

## Outcomes, specimen and Wikipedia data complete (GBIF doi 10.15468/dl.z925pz; Wikidata all 10 parts)
Key check PASSED: photographs per doubling of flower +0.164 log2 (z 6.7) at equal specimens (12%); height -0.035 there. Specimens follow height (+0.245, z 14.6) and not flower size (+0.030, z 1.2). Wikipedia follows flowers (+0.045, z 5.7).
D2: rank correlation with photographs: specimens 0.77, Wikipedia 0.62, discovery 0.59, sequencing 0.59, Red List 0.36 (fails). D3 PARTLY FAILED: seed length also carries an effect (z 4.3; joint model z 2.7), leaf length does not.
South America: flower effect on photographs weak (z 1.4). Plain sizes: 47 against 52% photographed (flower), 44 against 55% (height), outer fifths of a genus, species of 1-3 countries.
