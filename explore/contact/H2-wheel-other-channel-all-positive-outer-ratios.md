# Strict negativity uniformly for all positive outer rate ratios

Fix the same admissible projected H2 wheel source/channel S_+⊗A_−, both fused bare rates p=q=1, split-spoke total s=2, and pinned short rim rate 1. Let the two outer short rates t,c be arbitrary positive reals. The projected, middle- and split-integrated kernel is **strictly negative for all t,c>0** in the same stripped convention. This strengthens the exact asymmetric ratio-2 proof to the whole positive outer-rate plane at these retained fixed values. It does not assert a sign when the fixed fused rates or split total vary, or for the complete graph integral.

## Exact symbolic extension of the Bernstein proof

Write c=g t, with t,g>0. In y=2x−1, exact determinants are

    T=(4−y²)g t² + [(6+y−2y²)g+(6−y−2y²)]t +5−3y²,
    U=4g t²+7(g+1)t+6.

Their strict positivity on the split domain follows from the same tree interpretation. Rebuild the two angular Wick differences for the two orientations of the projected source symbolically in all four variables t,g,y,r. The reflected term exchanges rates t and gt and reverses y; determinants agree after that relabeling. The summed raw polynomial has 1915 terms. Write A_m for its actual middle-rate coefficients, beta_m=B(m+5/2,7−m). Evenize the beta-integrated split scalar and clear its positive denominator exactly as in the ratio-2 proof:

    J=T(t,−y,g)^7 sum_m beta_m A_m(t,y,g) T(t,y,g)^m U^(6−m)
      +T(t,y,g)^7 sum_m beta_m A_m(t,−y,g) T(t,−y,g)^m U^(6−m).

The resulting polynomial is even in y. In (t,z,g), z=y², its raw bidegrees plus ratio degree are (36,13,19), with 5544 nonzero terms. Convert z to degree-13 Bernstein exactly. The replay finds that **every nonzero coefficient of t^i g^j in every Bernstein coefficient is strictly negative**: 5544 negative coefficients, zero positive. Each of the 14 Bernstein coefficients has at least one strictly negative term; zeros from sparse support are allowed. Moreover every nonzero term satisfies i≥j, so the same coefficients are ordinary negative coefficients of t^(i−j)c^j in the two independent positive outer rates. No Bernstein extrapolation in the ratio variable is needed: ordinary positive powers already give sign for all g>0.

All z-Bernstein basis elements are nonnegative on [0,1] and sum to 1. Hence the evenized middle-integrated numerator is strictly negative for every positive t,c and |y|≤1. Clearing denominators used only strictly positive factors; the positive split measure then retains the sign. The sign assertion is for the reflected split average, not necessarily each nonsymmetrized y contribution.

Exact replay: ht-contact-H2-wheel-other-channel-all-outer-ratios-sign-replay-2026-12-21.py. It reconstructs the four source/channel Wick contributions, determinant normalization and all rational coefficient signs directly. The fixed-ratio and finite-wedge checks are earlier independent lower-dimensional tests, not inputs.
