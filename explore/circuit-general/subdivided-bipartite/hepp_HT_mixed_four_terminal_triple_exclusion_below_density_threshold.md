# No physical triple zero for every b≥1.49, including nonmonotone density

> **Correction — phase normalization correction (2026-12-21).** The b ≥ 1.49 triple-root exclusion and corresponding fold-connectivity implication are withdrawn pending a corrected phase replay. The independent density sign-change certificates remain valid. The shared phase replay used the same power of the common tilt for four different numerator weights; the required power in term \(j\) is \(1/2-p_j\), with \(p=(2,2,1,0)\). An exact replay of the wrong expression does not certify the original amplitude.


For the original finite separated source no real zero of multiplicity three or more exists anywhere with **b≥149/100, 0<t<1**. This improves the sharp-monotone-density cutoff b_sh≈1.5262 by using the number of density sign changes rather than density monotonicity itself. On 149/100≤b≤153/100, although the pushed density can increase in part of the interval at low pin, it has exactly one positive-to-negative sign change at pins with C>0, and otherwise is strictly negative on the interior. This result rules out a minimum-to-maximum saddle connection staying in b≥149/100. It does not show that the full saddle locus is disconnected.

## Exact density bridge

Use the existing exact signed density rho=∫_u^1 A/Y+B(u)/Y, with Y²=x(1−x)L, and the numerator Z whose sign is the opposite of rho'. For t∈[3/16,1], four continuous tensor Bernstein charts, with dyadic x refinement up to depth three, certify Z≥0 on the complete b-strip. For every actual t<1 the numerator is strictly positive at x=0, hence the analytic density strictly decreases (isolated horizontal points are harmless).

For t∈[0,3/16], use four t tiles of width 1/32 with anchor u_a=2/5, the next tile from 1/8 to 5/32 with u_a=9/20, and the final pin tile from 5/32 to 3/16 split once in b at 151/100, also with u_a=9/20. In every tile take u_b=7/10. Exact rational Bernstein arithmetic proves Z>0 on [0,u_a] and [u_b,1] and proves
rho(u_a)+∫_(u_a)^(u_b) max(0,rho'(u)) du<0.
The checker bounds the anchor by substituting x=1−v² in its integral; the bound on each rational factor comes from common-degree Bernstein coefficient ratios with a strictly positive denominator. The possible rise is bounded piecewise using Bernstein extrema of Z and rational lower bounds of its positive slope denominator. Each square root enclosure is rounded outward with exact integer square roots. Therefore the density is strictly negative after the anchor and strictly decreasing before it. Its initial value is C, giving the claimed sign pattern even when it is not monotone everywhere. The nonphysical limits t=0 and 1 are used only as chart endpoints.

## Phase tests, and exclusion

The two phase replays are the same exact physical moment calculations as in the all-monotone triple exclusion, on the expanded ratio range. At low pin they prove G'(-1)>0 throughout 149/100≤b≤153/100, 0≤t≤3/20; they use degree 20 in the tilt and degree 32 in the exponential. Above that t threshold, one Bernstein chart proves G'(0)>0 on the entire expanded ratio strip, using degree 115 in the tilted moment series and the explicit q<.836 tail. The positive pin factors in G=e^(−xi)F leave all signs unchanged.

If C≤0, the strictly negative density makes G''<0. If C>0, the single sign change gives at most one curvature zero counted with multiplicity, and G' has negative differentiated tails. Positivity of G' at just one finite phase forces exactly two simple stationary points, hence no multiple stationary point and no triple root. All three independent replays pass. The earlier monotone-density theorem covers b≥b_sh and overlaps this certified strip, proving the combined bound for all b≥149/100.


### Exact replays
- [exclusion_below_density_threshold_density_replay.py](hepp_HT_mixed_four_terminal_triple_exclusion_below_density_threshold_density_replay.py)
- [exclusion_below_density_threshold_origin_replay.py](hepp_HT_mixed_four_terminal_triple_exclusion_below_density_threshold_origin_replay.py)
- [exclusion_below_density_threshold_minus_one_replay.py](hepp_HT_mixed_four_terminal_triple_exclusion_below_density_threshold_minus_one_replay.py)
