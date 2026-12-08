# Data source and licence

## Model A4

Source: Pellerin et al., Computers and Geosciences 2015. doi: 10.1016/j.cageo.2015.01.002

Found: https://www.ring-team.org/data/275-free-3d-structural-models

## Test Ligth TSolid

Courtesy of Total S.A.


## Drillholes CSV

drillholes_collars*.csv: generated for the tests (no external source).

yamarna_collars.csv, yamarna_collars_intervals.csv: lithology (HOLEID, FROM, TO,
LITH) of holes dd0001 and dd0004 of FiveYamarnaHoles_withID.csv,
https://github.com/markdlindsay/drilling (data-raw/), MIT licence,
(c) 2018 M. D. Lindsay. Trimmed to the first 15 observed lithology runs per
hole. Depth_m (a jittered 0.5 m bin centre) is snapped to the 0.5 m bin
containing it; consecutive bins with the same code are merged and bins missing
between two equal codes are bridged; "Xobs" (not observed) runs are left as
gaps (dd0001: 71 to 72.5 m); the dd0001 start before 57 m is unlogged in the
source. The collars are generated (the source has no coordinates and no
survey; the holes are vertical); DEPTH is the last kept TO.
Licence (MIT, YEAR: 2018, COPYRIGHT HOLDER: Mark Douglas Lindsay), full text:
https://github.com/markdlindsay/drilling/blob/master/LICENSE

## LAS wells

sample_2.0.las, sample_2.0_wrapped.las, sample_3.0.las: lasio test examples,
https://github.com/kinverarity1/lasio (tests/examples), MIT licence,
Copyright (c) 2013-2020 Kent Inverarity and contributors, full text:
https://github.com/kinverarity1/lasio/blob/master/LICENSE

## Petrel well heads and tops

petrel_well_heads.txt, petrel_well_tops.txt: generated for the tests from the
documented Petrel ASCII export layouts (no external source).
petrel_well_tops_geology.txt: same, for the Wells of well_markers.wl and data.json.
