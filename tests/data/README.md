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
hole (0.5 m depth bins merged, Depth_m taken as the bin centre, "Xobs" not
observed runs left as gaps). The collars are generated (the source has no
coordinates and no survey; the holes are vertical).

## LAS wells

sample_2.0.las, sample_2.0_wrapped.las, sample_3.0.las: lasio test examples,
https://github.com/kinverarity1/lasio (tests/examples), MIT licence.

## Petrel well heads and tops

petrel_well_heads.txt, petrel_well_tops.txt: generated for the tests from the
documented Petrel ASCII export layouts (no external source).
petrel_well_tops_geology.txt: same, for the Wells of well_markers.wl and data.json.
