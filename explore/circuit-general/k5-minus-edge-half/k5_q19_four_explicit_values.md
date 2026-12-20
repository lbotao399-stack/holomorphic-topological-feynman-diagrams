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

## Two additional exact values from marked shifts

Two further labels reduce by exact combinations of original marked rows. The first combination has two marks and the second has three. All lower-pole and upper-pole inputs in these identities are evaluated exactly.

| q19 label | pi^5 coefficient | pi^7 coefficient |
|---|---:|---:|
| 2288837739 | -1583513921711/863345603248128000 | 14450391857/77757462316318720 |
| 2279837829 | -14148896087/53959100203008000 | 635666009/23925373020405760 |

For 2288837739 use M_4−2M_2 of q17 source 1188727728. The lower coefficient is −18/17 and its lower direct coefficient pair is (3933649/38843449344000, 61347/1202590842880). The 40 non-target upper terms include only two positive labels, 2288828739 and 2288828829 (unprojected left-side coefficients 2 and 1); the other 38 are direct. Physical RHS SHA256 `bdf7c7bdc37ca5cdc5831fbaa7b868d47838664c05a34c0299948e13bbb01dc7`, stored in `k5-q19-exact-marked-2288837739-rhs.tsv`.

For 2279837829 use M_0−M_7−M_8 of q17 source 1178727828. The lower coefficient is also −18/17 and its lower direct coefficient pair is (162019/41104179200, −14624181/43980465111040). The 76 other upper terms include exactly three positive labels, 2279828829, 2288828739, and 2288828829, with unprojected left-side coefficient one each; the other 73 are direct. Physical RHS SHA256 `91cec574b0cbbc2f4c1d6c5d40788150d0601a4f760bd3230d6d5929485e23d2`, stored in `k5-q19-exact-marked-2279837829-rhs.tsv`.

Both lower sources have exactly two zero deficits. The verifier tests all 125 original upper cotree tuples and the lower source against all 1,022 proper nonempty edge subsets, regardless of whether a particular mark combination cancels its contribution; minimum doubled margin is one in each case. Replay `k5_q19_two_explicit_marked_values.py 2288837739` and `k5_q19_two_explicit_marked_values.py 2279837829` (separate arguments pin the appropriate per-target RHS manifest).

The later target 2279837829 is exactly 8/7 times 2288828739 in both coordinates. Together with 1289989272 vs 1289889282 these give two exact equalities after dividing by the product of the factorial factors Gamma(a_e). In both pairs the edge-index multiset replaces two 8s by 7 and 9, and the ratio Gamma(7)Gamma(9)/Gamma(8)^2 is 8/7. This is a verified pattern in two exact pairs, not a general equality or symmetry claim. Both marked targets were already members of the original 477, so the membership count remains 31,741; the improvement is six explicit new rational coefficient pairs.

As an additional arithmetic check, replacing the direct conformal reference vertex 1 by vertex 2 reproduces every coordinate for the direct inputs 1189928892, 1279838919, and 2278828992. This is recorded in `k5_q19_exact_rhs_alternate_reference.py`.
