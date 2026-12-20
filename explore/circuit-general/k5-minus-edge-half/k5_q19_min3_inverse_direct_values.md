# Actual inverse-triangle coefficients across the highest minimum-deficit stratum at q=19/2

Of all strict positive-deficit K5 orbits at this pole, the largest possible minimum deficit is three: the five deficits sum to nineteen. This stratum has the five sorted profiles shown below. Every inverse-triangle-eligible member of the stratum is evaluated in the position normalization of [the inverse-triangle criterion](k5_positive_inverse_unique_triangle.md).

| Sorted deficits | Strict canonical orbits | Exact inverse-triangle coefficients |
|---|---:|---:|
| 3,3,3,3,7 | 448 | 274 |
| 3,3,3,4,6 | 1797 | 1399 |
| 3,3,3,5,5 | 1003 | 762 |
| 3,3,4,4,5 | 2937 | 2400 |
| 3,4,4,4,4 | 547 | 439 |
| Total | 6732 | 5274 |

The [replay](k5_q19_min3_inverse_direct_values.py) directly enumerates each degree profile, checks the strict cut inequalities, canonicalizes, reconstructs the unique inverse triangle and evaluates the three position stars. Each TSV row is the canonical ten-digit label followed by the exact rational coefficients multiplying π⁵ and π⁷, respectively. No unknown period is supplied to this replay. The three [data](k5-q19-min3-values.zlib.b64.part1) [parts](k5-q19-min3-values.zlib.b64.part2) [join](k5-q19-min3-values.zlib.b64.part3) by concatenating their Base64 text, then Base64-decoding and zlib-decompressing. Output SHA-256: `de774f9f0977e80523768b00fa292119c718f5c6732c0acad3ca02880467ac05` (5,274 lines). An independent cold rerun reproduced it exactly. The [noninverse label list](k5-q19-min3-noninverse.zlib.b64.part1) uses the same compression and hashes to `23c218e91b5e489e4194b5e6875810d8d71f6dc1814145669ee8f297fa2c6b44` (1,458 labels). This list is not a new computed coefficient table; some of its cases are covered separately by strict position rows. The fixed-pole closure concerns span membership for all strict orbits, not an explicit table of every coefficient.
