# Do introduced plants establish where their form fits? Plan written 25 Dec 2026 before any outcome was computed

Why: form follows climate among native species, and does not respond to single warm years. The open time span lies between:
plants moved by people established in new regions within centuries. If climate sorts plants by form, form should predict where
introduced species establish, beyond the climate of the native range. Searched 25 Dec 2026: Yang 2021 (homogenisation by species and lineage),
Atwater 2018 (niche shifts, life form only), Ordonez 2010/2013 (trait differences alien-native, few traits); no global test of this kind found.

Unit: the species. Data: WCVP native and introduced botanical countries (extinct and doubtful records removed); climate of a
country = mean annual temperature (T) and log rain (P). T_nat, T_int = mean over native / introduced countries of a species.
Form index F = range temperature predicted from FLOPO classes of a species, family held out in training (sort/data/index.parquet).
F_P the same for rain.

G1 (gradient). Per class with >= 100 introduced species with and without the class (statement in the organ group not required; stated against
not stated among species with >= 10 statements): slope of T_int on the class against slope of T_nat on the class, within families, the same species.
Then the slope of T_int with T_nat held fixed. Prediction: r > 0.5 raw; > 0.2 at fixed T_nat.
G2 (primary). T_int ~ F + spline(T_nat) + spline(P_nat) + |lat| + log n native + log n introduced + continent of origin + family.
Prediction F > 0. Same for rain with F_P.
Support: F > 0 with p < 0.01 (errors clustered by family AND permutation of F within family), same sign with p < 0.05 for species of Old World
and New World origin, and in the checks C1-C4.
C1 source leak: a species may be described by a flora because it was introduced there. Add dummies of the floras that describe it; and
   use only species with no describing flora situated in their introduced range.
C2 noise in T_nat: country means are coarse, F could stand in for the true native climate. Repeat with the native climate of
   photographs in 2-degree cells (winners/spcell, status native) as further covariates, and with introduced cells as outcome.
C3 growth form: add tree/shrub/herb/annual (WCVP life form); does F add beyond life form?
C4 placebo outcome: a species' T_nat in one half of its native countries predicted by F given the other half: this gives the size of the F term
   that coarse climate alone produces. The introduced F term must be compared with it.
G3 (homogenisation of form). For country pairs: distance of mean class composition of native floras against native + introduced floras;
   the observed introduced flora against 200 draws of the same number of species from the global introduced pool.
   Prediction: introduced species make floras more alike in form, less than random draws do (because climate sorts them).
Every result is reported. Anything added later is marked post hoc.

## After G2 was seen (post hoc additions, 25 Dec 2026)
G4: at the level of floras, slope of the mean form index of introduced species on country temperature against the same slope for native species;
expected slope if introduced species were assigned at random, and if they were assigned by native climate alone (species drawn with the same T_nat).
G5 (post hoc check of G4): (a) introduced records only where the recipient continent (WCVP level 1) holds no native country of the species;
(b) typed trait states (labels-v6, states of a trait among species with a label for it) in place of the class index, so that what a flora mentions cannot matter;
(c) the same states read from photographs for species without a flora label; (d) placebo: country temperatures shuffled within continents.
Statistic: per state, slope of its share among native species on country temperature against the slope of its share among introduced species. Support: r > 0.5 in (a)+(b) and (a)+(c).
G6 (post hoc): G4 with family means of the form index removed (sorting within families), species from other continents only, and three nulls:
species reassigned at random, within native-climate bins, within families.
G7 (post hoc, strict errors): ratio of introduced to native slope (other continents only) with whole WCVP level-2 regions resampled, and leaving out each continent;
with continent effects (gradient within continents); with countries of similar flora sampling not separated.
G8 (planned before looking): time since introduction. First records of alien species (Seebens et al. database, Zenodo), species x region.
Prediction: the slope of the form index on temperature is steeper for records before 1900 than after 1950, if sorting takes time. Rejection: equal or reversed.
G9 (post hoc check of G8): early (before 1900) against late (after 1950) records in one model with location effects, form index ~ T x late, adding T x origin continent, T x woody,
T x annual, T x number of countries of introduction (log), T x home temperature; errors by resampling locations. If the T x late term keeps half its size, composition by origin and life form does not explain it.
