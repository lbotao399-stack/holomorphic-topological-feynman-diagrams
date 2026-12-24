# A larger-ratio obstruction: at least three distinct physical fold pins

Let b_e be the exact terminal ratio of the certified minimum component at the algebraic zero-pin boundary t=0, and let b_tau be the exact ratio of its identified interior ratio turn. The prior exact boxes give b_e in radius 10⁻⁸ about 4.41761251131568 and b_tau in radius 10⁻⁸ about 4.75374413981058. For every b strictly between b_e and b_tau, the complete physical fiber over b contains at least three distinct t values with finite real multiple roots: at least two ordinary minimum doubles and at least one ordinary maximum double. In particular this holds throughout the explicit interval 4.418<b<4.7537. Thus the exact-two census near the cusp cannot extend to this entire larger-ratio range. This result asserts neither absence of a fourth fold nor sharpness of an intermediate onset.

The identified minimum arm of the actual cusp component is a continuous physical analytic graph in t from its algebraic t=0 endpoint to the actual cusp at t_c. Its ratio turn is an ordinary phase double at 0<t_tau<t_c. For any b∈(b_e,b_tau), continuity of the ratio along the graph takes the value b on each of the disjoint open intervals (0,t_tau) and (t_tau,t_c): the first compares the algebraic endpoint ratio b_e with b_tau, and the second compares b_tau with b_c<b_e. Both intersections are interior separated physical pins, are distinct in t, and are ordinary phase minima by the verified minimum-arm continuation. No global monotonicity assumption or uniqueness of a ratio turn is needed.

The independently identified maximum arm is an ordinary maximum for every b_c<b<b_end with b_end>280, so it supplies another fold over the same b. It cannot coincide in projection with either minimum pin. At all such component pins the physical C>0 cap is at most three real roots counted with multiplicity. Distinct double phases over one pin would already contribute four, whereas equal phases cannot simultaneously have positive and negative curvature. Either alternative is impossible. The maximum fold is therefore at distinct t, giving at least three physical multiple-root pins. All three are on the single already identified cusp component in the lifted discriminant; this is an obstruction to fiber count, not evidence of a new connected component.

## Exact predecessor dependencies

- The endpoint center and exact radius: `explore/circuit-general/subdivided-bipartite/hepp_ht_mixed_four_terminal_minimum_ratio_turn_continuation_to_zero_pin.md`.
- The turn radius and ordinary type: `explore/circuit-general/subdivided-bipartite/hepp_ht_mixed_four_terminal_actual_minimum_fold_ratio_turn.md`.
- The actual minimum arm and the projection-cap premise: `docs/ht_mixed_four_terminal_cusp_minimum_to_ratio_turn_connected_component.md`.
- The full maximum arm and its far endpoint: `docs/ht_mixed_four_terminal_cusp_to_distant_maximum_fold_connection.md`.

The proof uses only exact previously certified inequalities and the intermediate value theorem. It does not rely on continuation screenshots, sampled phase roots or numerical uniqueness.

## Quantitative local entrance and turn of the extra minimum branch

At the algebraic endpoint b′(0)∈(2.2579,2.2580), so the implicit inverse of the physical small-positive-t arm enters for b>b_e with t=(b−b_e)/b′(0)+O((b−b_e)²). Its leading t coefficient is exactly enclosed by (.44286,.44291). At the interior turn, b″(t_tau)∈(−10.959,−10.957); two nearby minimum pins occur when b increases toward b_tau from below, with full t separation 2 sqrt(2/|b″(t_tau)|) sqrt(b_tau−b)+O(b_tau−b). This coefficient lies in (.8543,.8547). The folds merge in the ratio projection, while the physical phase remains an ordinary double at the turn. These are local expansions of the identified branch, not an assertion that no other fold exists near either ratio.

The rational coefficient checks are:

Standalone [exact constants replay](verify_three_fold_endpoint_and_turn_constants.py).
