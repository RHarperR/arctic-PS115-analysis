# PERMANOVA

Marginal tests using vegan::adonis2; add=FALSE and sqrt.dist=FALSE. R2 is term sum of squares divided by total sum of squares. Station is a fixed effect where indicated; permutations are restricted within Station for station-adjusted models. Surface-only models use unrestricted permutations.

## all_sources_PERMANOVA_weighted_UniFrac_station_adjusted

| Term | Df | SumOfSqs | R2 | Omega2 | F | Permutations_requested | Pr(>F) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Substrate | 2 | 0.0268473 | 0.259566 | 0.252045 | 38.8572 | 9999 | 0.0001 |
| Nutrient_amendment | 1 | 0.000483813 | 0.00467762 | 0.00133316 | 1.40048 | 9999 | 0.2326 |
| Pressure_status | 1 | 0.00195544 | 0.0189057 | 0.0155139 | 5.66037 | 9999 | 0.0112 |
| Station | 10 | 0.0290839 | 0.28119 | 0.246965 | 8.41886 | 9999 |  |
| Residual | 128 | 0.0442191 | 0.427521 |  |  | 9999 |  |
| Total | 142 | 0.103431 | 1 |  |  | 9999 |  |

## depth_PERMANOVA_weighted_UniFrac

| Term | Df | SumOfSqs | R2 | F | Pr(>F) |
| --- | --- | --- | --- | --- | --- |
| Depth | 1 | 0.047376 | 0.0756376 | 1.92136 | 0.166667 |
| Station | 4 | 0.381216 | 0.608626 | 3.8651 |  |
| Residual | 8 | 0.197261 | 0.314934 |  |  |
| Total | 13 | 0.626356 | 1 |  |  |
