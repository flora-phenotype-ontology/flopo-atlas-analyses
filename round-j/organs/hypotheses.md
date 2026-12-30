# Organs: is the flower conserved and the leaf labile? Hypotheses, written 27 Dec 2026 before any new outcome

Known before writing (pilot J7, 97 coarse states, no noise correction, ranks only): share of variation between families and
genera fruit 0.48, flower 0.43, whole plant 0.43, stem 0.38, leaf 0.32; climate within genera under 1% everywhere.
Nothing of the fine-class layer, the noise ceiling, the tree or the quality types has been looked at.

## Units and measures (fixed here)
- Record = one species in one flora. Floras: every flora read directly; aggregators left out (World Flora Online, POWO-Kew
  and other POWO compilations, 'eflora-other', Plazi, PhytoKeys, genus accounts); the two exports of the Flora of Tropical
  East Africa count as one flora (list as in the atlas cross-flora script).
- Trait state (binary) = a structure (PO term) with one quality (PATO/FLOPO term). It is scored 1/0 only on records in which
  the same structure has at least one statement of the same kind of quality (shape, colour, surface, position, structure,
  habit, other); 'present' states (types of fruit, inflorescence ...) are scored on records with any 'present' statement in
  the same organ group. Sensitivity: scoring universe = organ group x kind of quality.
  Numeric traits: log10 of the upper end of sizes; log2 of the upper end of counts. All standardised within flora
  (main; removes vocabulary and regional means) and over all records (sensitivity).
- Similarity r(level) = mean product of standardised values over pairs of records FROM DIFFERENT FLORAS:
  r_S same species; r_G same genus, different species; r_F same family, different genus; r_O same order, different family.
  Pairs within one flora are never used, so one author's wording cannot make congeners alike.
- Noise ceiling = r_S. Lineage signal (corrected) = r_G / r_S (share of the repeatable variation that lies between genera),
  deep signal = r_F / r_S (between families). Uncorrected values are shown next to them.
- Tree measure: the same products over pairs binned by the age of their common ancestor on (a) the dated genus tree of
  Zuntini et al. 2024 (nuclear genes; pairs in different genera), (b) the species tree with sequence data of Smith and Brown
  2018 (GBMB; no taxonomy below order used). Second, conventional tree measure for binary states: D of Fritz and Purvis
  (1 - D so that higher = more conserved) on the species tree, one flora record per species.
- Toy first: threshold traits simulated on the real genus tree with known depth of signal and known flora noise; the rank
  measure, the tree measure and D must order the simulated traits alike, and the corrected measures must not move when
  noise is added.
- Trait states analysed: at least 300 species scored in two independent floras, frequency 2-98%, r_S at least 0.15 and at
  least 5 standard errors above zero (otherwise the ratio is not estimable). The filter never looks at r_G or r_F.
- Organ = bearer structure mapped through the Plant Ontology: leaf, stem, root, whole plant (vegetative); inflorescence,
  flower (perianth-general, calyx, corolla, androecium, gynoecium), fruit, seed (reproductive). Quality type: shape, size,
  count, colour, surface (texture, hairs), position/arrangement, presence/type, structure, habit, other.
- Intervals: 95%, bootstrap over families (families are resampled, all traits recomputed), unless stated.

## Hypotheses
H0 (precondition, noise). The noise ceiling r_S differs between traits and between organs enough to change the ranking of
   organs. Measure: r_S by organ and quality type; rank correlation of corrected with uncorrected signal. No decision rule;
   reported. Expect: r_S 0.3-0.8, lower for shape and surface than for presence and counts.

H1 (Linnaeus's premise, lineage half). Reproductive trait states have higher corrected lineage signal than vegetative ones.
   Measure: mean r_G/r_S and r_F/r_S, reproductive minus vegetative, (a) raw, (b) at equal quality type (trait-level
   regression with quality type and state frequency). Rule: supported if the difference at equal quality type is positive
   with the family bootstrap interval excluding zero for r_F/r_S AND has the same sign on the genus tree at matched age.
   Expect: supported at family depth, difference small (about 0.05-0.10), weaker or absent at genus depth.

H2 (quality type matters more than organ). Across traits, quality type explains more of the variance in corrected signal than
   organ does. Rule: compare partial R2 (each after the other). Expect: yes; counts and presence/type high, colour and size
   low, in every organ.

H3 (premise, climate half). Vegetative trait states follow climate more than reproductive ones once lineage is fixed.
   Measure: share of within-genus, within-flora variation explained by range temperature and log rainfall (excess over the
   share expected by chance from permuting climate within genus x flora cells); same within family. Rule: supported if the
   vegetative minus reproductive difference at equal quality type is positive, interval excluding zero. Expect: supported in
   sign, all values under about 2%.

H4 (trade-off). Across traits, lineage signal and climate response are opposed. Measure: Spearman correlation between
   r_G/r_S and the excess climate R2 within genus (and within family), all traits and within quality type. Rule: supported
   if negative with bootstrap interval excluding zero. Expect: weak negative at best; size traits may break it (conserved
   AND climate-following), I expect height and leaf size as exceptions.

H5 (circular taxonomy). Part of the reproductive advantage at family rank is by construction (families are delimited by
   flowers and fruits). Measure: at equal age of the common ancestor on the molecular genus tree, similarity of pairs inside
   one family minus pairs in different families ('rank excess'), by organ. Rule: circularity shown if the rank excess is
   larger for reproductive than vegetative traits (interval excluding zero); its size relative to the H1 difference says how
   far it goes. H1 is then re-read on the tree alone. Expect: some excess for flower and fruit, at most half of H1.

H6 (depth). Reproductive traits are conserved deeper: r_F/r_G (share of the between-genus signal that is already between
   families) is higher for reproductive traits; on the tree, similarity decays more slowly with age. Rule: difference with
   interval excluding zero. Expect: yes.

H7 (exceptions). Listed, not tested: reproductive states in the top tenth of climate response; vegetative states in the top
   tenth of lineage signal. Expect: flower colour, flower size among the first; leaf arrangement, compound leaves, stipules,
   latex among the second.

## Robustness fixed in advance
One flora at a time (within-flora pairs, uncorrected; says only whether the organ order holds); species scored by two floras
only; monocots against eudicots; woody against herbaceous; overall instead of within-flora standardisation; coarse scoring
universe; the 26 coarse traits of the pilot with the image-read layer added (expected to raise signal, since image models
carry lineage).

## What would make me call it failed
Organ differences that vanish at equal quality type and on the tree; or a noise ceiling so low for most traits that fewer
than about 200 states pass the filter.
