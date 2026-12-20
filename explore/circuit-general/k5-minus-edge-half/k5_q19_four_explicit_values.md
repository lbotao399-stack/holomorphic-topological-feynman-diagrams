# Four further explicit positive-deficit q19/2 K5 periods

All four labels below were already in the original certified 477 positive-label membership set; this note strengthens them to individual exact values and does not increase the period-span membership census. In the same scalar projective convention, the ordered pair is the rational coefficient pair of pi^5 and pi^7.

| q19 label | pi^5 coefficient | pi^7 coefficient |
|---|---:|---:|
| 1289989272 | 4286294737/8393637809356800 | -1726856703/33495522228568064 |
| 2288828829 | -1300068741941/5180073619488768000 | 304219773/11962686510202880 |
| 2279828829 | -10274756209/40289461484912640 | 17320069481/669910444571361280 |
| 2288828739 | -14148896087/61667543089152000 | 4449662063/191402984163246080 |

The first result is exactly 8/7 times the previously evaluated period 1289889282, in both rational coordinates. The relation is verified by the exact coefficient evaluations here; it is not assumed as a general structural symmetry.

## Original identities and direct evaluations

Use the two earlier explicitly evaluated positive seeds 1289889282 and 1289899281 (proof package `k5_q19_pocket_membership_exact.md`). For an original strict position row, reconstruct the coefficient of its unshifted source and all six original shifts, canonicalize preserving multiplicities, and solve for the one remaining unknown positive label. The RHS of every used row contains one previously evaluated positive label and five direct q19 labels. Each direct label is evaluated in the standard zero/nonpositive-deficit tensor and perimeter procedure (not identified merely as a member of the two-channel span). The first layer has two new values; the second layer reuses the first layer exact values.

| Target | Original strict source, integrated vertex, reference vertex |
|---|---|
| 1289989272 | (1288829991,1,0) |
| 2288828829 | (1288829829,1,0), (2278828992,3,0) |
| 2279828829 | (1288829892,1,0), (1288928892,1,0), (2278729992,3,0) |
| 2288828739 | (1288838829,1,0), (2278828893,3,0) |

Vertices are zero-based. In every row used, all 1,022 proper nonempty edge-subsets were independently checked for the base and six uncombined shifted tuples using union–find cycle ranks, in addition to the normal strict triangle and K4 checks. Every pair of alternative original recipes for one target gives identical exact rational coordinates, although the direct companions and in one case the positive seed differ. These are exact symbolic evaluations with rational arithmetic, not numerical fits.

- `k5_q19_explicit_two_more_values.py` reconstructs, evaluates, and asserts the first two values against the exact table; the normalized physical RHS manifest `k5-q19-two-more-exact-rhs.tsv` has SHA256 `548184a27cc881315a3d59be6bfa3911c1de7fbfbb4bc85086b4d1f6d3179eba`.
- `k5_q19_explicit_second_value_layer.py` reconstructs, evaluates, and asserts the second two values; manifest `k5-q19-second-value-layer-rhs.tsv`, SHA256 `d024c438163f0e94eeb51b7bb9fd47417894a9b6e878ec3e3bed32d408158a3d`.
- The position checker imports the established direct evaluator `k5_nonpositive_deficit_examples.py` and the geometry and cotree helpers. No global rank replay is required.
