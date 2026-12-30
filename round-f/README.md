# Round F (20 December 2026): rules of plant form and checks for the FLOPOVision paper

One folder per analysis with its scripts, `report.md` where one was written, and the small result tables (`out/`).
Working data (species tables built from the atlas, WCVP, PHYLACINE, WorldClim) are not in the repository.

| Folder | Supplementary Note | Topic |
|---|---|---|
| leafclimate | 13 | leaf margin against temperature across botanical countries; share reproduced by families; southern floras |
| syndromes | 14 | spinescence against large herbivores and climate (`12_herb_r4.py`: three fits of every model, audit of unstated spines); islands; flower colour |
| morphospace | 15 | combinations of categorical traits; forms by climate zone (`10_family_matched.py`: equal family composition) |
| within | 16 | traits within species across places and years, on the scores of single photographs (`hypotheses.md` was written before the scores; `ibex/` scoring and model fits; `validity_try2.py` check against TRY measurements) |
| winners | 19 | flowering response of introduced and native species |
| climlink | 19, 25 | scan of the flowering response over the classes of FLOPO (`orix/s1_scan.py`); trait and climate among species; temperature index of form |
| traitsens, tropics, shrink, community | 24, 25 | further tests on the same data |
| integrate | | figure of the rules (`fig_rules.py`), word count and order checks of the manuscript |

Additions of the same date under `../round-e`: `sens/r4` (effort weighting of flowering onsets: `effort_verify.py` shows that the
weighted median needs double-precision sums; `effort_diag.py`), `birds/r4` (share-based plant onset in the bird pairs; three
Selasphorus hummingbirds as migrants), `vision/r4` (organ features set to their means), `flowering-lib` (the shared functions
`flowlib.py` with the corrected weighted median).

## Paths

The scripts were run on one workstation and name their inputs by absolute path at the top of each file
(`/mnt/data1/leechuck/paper-e`, `/mnt/data1/leechuck/paper-f`, `~/tmp/paper-d`). To rerun a script, set these prefixes to the
folder that holds the inputs named in its docstring; the inputs are built from the public release of the atlas
(https://flopo.phenomebrowser.net/downloads) and the external data listed under Data availability of the paper.
