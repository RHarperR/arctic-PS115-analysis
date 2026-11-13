# Distance-based redundancy analysis

Marginal tests with anova.cca under the reduced model; add=FALSE and sqrt.dist=FALSE. R2 is term inertia divided by total distance inertia.

## all_sources_dbRDA_weighted_UniFrac_station_adjusted

| Term | Df | SumOfSqs | R2 | Omega2 | F | Permutations | Pr(>F) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Substrate | 2 | 0.0268473 | 0.259566 | 0.252045 | 38.8572 | 9999 | 0.0001 |
| Nutrient_amendment | 1 | 0.000483813 | 0.00467762 | 0.00133316 | 1.40048 | 9999 | 0.2326 |
| Pressure_status | 1 | 0.00195544 | 0.0189057 | 0.0155139 | 5.66037 | 9999 | 0.0112 |
| Residual | 128 | 0.0442191 | 0.427521 |  |  | 9999 |  |
| Total | 142 | 0.103431 | 1 |  |  | 9999 |  |

## depth_dbRDA_weighted_UniFrac

| Term | Df | SumOfSqs | R2 | F | Pr(>F) | Permutations |
| --- | --- | --- | --- | --- | --- | --- |
| Depth | 1 | 0.047376 | 0.0756376 | 1.92136 | 0.166667 | 3455 |
| Residual | 8 | 0.197261 | 0.314934 |  |  | 3455 |
| Total | 13 | 0.626356 | 1 |  |  | 3455 |

## surface_dbRDA_weighted_Habitat

| Term | Df | SumOfSqs | R2 | F | Pr(>F) | Permutations |
| --- | --- | --- | --- | --- | --- | --- |
| Ecosystem | 2 | 0.495079 | 0.743513 | 30.4378 | 0.0001 | 9999 |
| Residual | 21 | 0.170786 | 0.256487 |  |  | 9999 |
| Total | 23 | 0.665864 | 1 |  |  | 9999 |

## surface_dbRDA_weighted_Region

| Term | Df | SumOfSqs | R2 | F | Pr(>F) | Permutations |
| --- | --- | --- | --- | --- | --- | --- |
| Region | 2 | 0.239508 | 0.359695 | 5.89845 | 0.0049 | 9999 |
| Residual | 21 | 0.426356 | 0.640305 |  |  | 9999 |
| Total | 23 | 0.665864 | 1 |  |  | 9999 |
