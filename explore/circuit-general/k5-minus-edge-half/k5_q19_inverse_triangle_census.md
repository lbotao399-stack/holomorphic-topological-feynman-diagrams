# Certified q=19/2 census of inverse-triangle reduction

The [positive-deficit inverse-triangle theorem](k5_positive_inverse_unique_triangle.md) applies to **107,384 of 149,925** strictly convergent positive-deficit canonical K5 orbits at q=19/2. It certifies that each eligible graph is in the two-channel span and supplies an individual evaluation algorithm; this census does not precompute all coefficients. The full convergent census, including nonpositive-deficit graphs, contains 571,982 canonical orbits. The qualifying positive-deficit orbits have 12,703,620 distinct vertex-labeled realizations.

| Number of qualifying edges | Orbits |
|---:|---:|
| 1 | 58,710 |
| 2 | 34,262 |
| 3 | 11,719 |
| 4 | 2,416 |
| 5 | 277 |

The four pinned earlier positive-deficit membership manifests have 31,220, 494, 7 and 20 mutually disjoint labels. There are 25,580 overlaps with the new criterion, leaving **81,804 new memberships** (45,381 in minimum deficit one, 31,150 in two, 5,273 in three). The resulting union has **113,545 distinct canonical positive-deficit orbits**. The rest are not declared irreducible; they simply do not belong to this certified union. The 31,741 count remains the previous benchmark, not an additional count to add to the whole eligible set.

## Exact replay

From this directory, regenerate the five-wave label body if it is not already saved:

```sh
python k5_q19_position_propagation_compact.py k5-q19-pocket-477-labels.txt --emit-known q19-31220-cold-input.txt
python k5_positive_inverse_unique_triangle_census.py . 19
```

The [census replay](k5_positive_inverse_unique_triangle_census.py) pins the four baseline hashes, verifies set disjointness, and verifies the two independently cold-reproduced output digests: eligible `46c0c9f58559227484465504d201bbe2205cf316c49f5faca7010170bd2d5296`, newly added `3c09ebdb7f271d820fea90328bf2cec0c4bda53d569678dcca6375fdb89a3c8f`. This uses canonical orbit representatives throughout, not graph labels counted up to an unverified equivalence.
