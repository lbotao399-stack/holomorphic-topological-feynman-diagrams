# Complete q19/2 K5 two-channel membership: strict position propagation

The seed set comprises the disjoint four older files (31,220 + 494 + 7 + 20, each SHA-pinned in the census), the one-inverse-unique-triangle class, and the three additional certified saturated-cycle periods. Deduplicating gives 113,548 positive-deficit anchors. This proof also uses the established all-pole nonpositive-deficit theorem as its direct base; a nonpositive tuple is never counted as a positive anchor. Strict canonical enumeration gives 149,925 positive orbits, and defines the exact complement of 36,377 unknown labels. All authorship here refers to certification of rational-linear span, not all individual rational coefficients.

## Exact row system

For each unknown label, take every feasible reverse transfer along incident edges, normalize by graph isomorphism, and include the unknown label itself. A projected row can involve an unknown only if its original root is among these 202,032 canonical candidate sources. At each source use every oriented pair of distinct vertices. Filter by strict reference-star capacity, positive donor powers, all weakened triangle margins, and reference deficit capacity. These are the standard conditions ensuring each of the six uncombined shifts converges. Construct the full integer position IBP coefficients before projecting known periods out; no marginal shifts are dropped. Canonical chart aliases are combined exactly, then integer rows are divided by their primitive gcd. This yields 584,187 distinct nonempty projected rows of widths 1–7: 27,371 / 241,417 / 114,093 / 82,076 / 59,229 / 30,948 / 29,053.

Work in the quotient of the real period vector space by the rational span of pi^5, pi^7. A singleton forces its label to vanish. A two-column equation represents a nonzero rational ratio; a connected pair component vanishes if it contains a singleton anchor, or if two paths give different ratios (a nonunit rational cycle). Each wave deletes only labels proved to vanish in earlier waves, so projection is exact even when the earlier certificates depend on many anchors.

| wave | new labels | singleton sources | inconsistent pair components | anchored consistent components | SHA-256 of sorted wave labels |
|---:|---:|---:|---:|---:|---|
| 0 | 33,314 | 27,371 | 10 | 11 | fcefe66f160fc28b0c16ed2b9d07fcd456666a4d2bde460e3851d45c2334cef9 |
| 1 | 2,981 | 2,725 | 6 | 3 | 8508f6479b45481ba3d36e37d95f558a7f6d30524248831427fcfa9392fc6a78 |
| 2 | 82 | 81 | 2 | 3 | f8536c675433e0bbc12d3a9956f2e37cc024708973c92e1a7275f7c528de9e46 |

No positive orbit remains. No marked or modular closure was required; the optional marked-stage census was empty. The completed process exited 0. The concatenated sorted 36,377 new labels (each followed by a newline) have SHA cf5f30941f2062f565050cbfd11aeb73f8c1ed895bd67d32e1bae604b3ceab5b. The replay reconstructs this manifest directly; its optional emitted file body is base64-encoded zlib-compressed canonical labels.

From the repository directory containing this script, [recreate the earlier baseline](k5_q19_inverse_triangle_census.md#exact-replay), then run `python k5_q19_inverse_anchor_propagation.py .`. Use `--emit` only if the compressed manifest is desired. The public replay explicitly checks the original source and all six shifted tuples for every admitted candidate relation, independently of the fast geometry filters, before using the row. The root proof notes can publish the 149,925/149,925 positive result; adding all 422,057 nonpositive cases gives 571,982/571,982 under the earlier analytic theorem. Neither arithmetic closure implies a claim for higher poles or a numerical coefficient table.
## Full scalar span at this pole

The [analytic nonpositive-deficit reduction](k5_q19_nonpositive_completion_argument.md) accounts for all 422,057 nonpositive-deficit orbits. The exact position closure above accounts for all 149,925 positive-deficit orbits. Thus **all 571,982 strictly convergent canonical scalar K5 periods at q=19/2 lie in the rational span of pi^5 and pi^7**. This covers this one pole, not all poles, and gives a proof of membership rather than a precomputed coefficient table. A separate cold run with explicit original cut tests reproduced the complete row counts, all three wave digests, zero residual, and the final manifest digest.
