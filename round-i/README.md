# Round I: form and what is known about a species (Supplementary Note 11, last section)
Plan and outcomes: `hypotheses.md`. Inputs: flora labels v6/v4 of release 20261225-2100, GBIF counts (doi:10.15468/dl.z925pz, query `q.json`),
Wikidata site links, iNaturalist observation counts, GBMB tree, Bachman et al. 2024, WCVP.
`d1_attention.py` single traits; `d2_joint.py` joint model; `d3_threat.py` threatened species; `d4_plain.py` plain units;
`d5_height.py` curated height (post hoc); `d6_inat.py` iNaturalist photographs alone. Results in `out/`.
