# A certified finite versal triple cusp of the physical source

The original separated four-terminal middle source has an **actual finite zero of multiplicity three** inside the open radius-10^(-8) box (maximum norm) centered at the exact decimal rationals
(b,t,xi) = (2.96977201305827, .778816949895499, −1.47889027682819).
There is exactly one simultaneous (F,F_xi,F_xixi)=0 in this box, where F is the positively pin-normalized source. At that pin it is the only real zero and has exactly multiplicity three. The finite singularity is a versal cusp, so a local minimum fold and a local maximum fold meet there. This result does **not** identify those local arcs with either of the previously published saddle branches globally.

## Physical master and exact enclosure

Starting with the actual rectangular jets, let q=(1+1/b)t/(1+t). In normalized source phase the raw jth coefficient (1−t)V_j(1−x,t/b)[2/(1+b)]^j multiplies sqrt(1−qx). Absorbing (1−qx)^p_j into the polynomial Q_j with p=(2,2,1,0) requires the remaining exponent 1/2−p_j. The checker verifies the equivalent raw common-kernel identity symbolically and uses the individual p-specific moments. Pin derivatives differentiate the exponent and q with their exact factors. Arcsine moments are binomial(2n,n)/4^n, and the second integration variable is uniform on [0,1].

The interval evaluator rounds outward at denominator 10^24. For this box q<.62; the tilted binomial and phase exponential series have explicit rational geometric tail bounds. The tilted moment monotonicity is evaluated at the correct pointwise q endpoint for each signed exponent, and exp(xi*x*w) is monotone in xi. Its absolute Taylor error is multiplied by a conservative envelope for the entire tilted master. Polynomial rational factors and their pin derivatives are enclosed separately.

Let f=(F,F_xi,F_xixi) and J be its exact interval Jacobian over the box, whose variable order is (b,t,xi). Let P be the rational inverse of the interval-midpoint Jacobian at the rational center. The exact arithmetic verifies
||P f(center)||_infty < r/1000 and ||I−P J||_infty < 1/500,
with r=10^(-8). The preconditioned fixed-point map therefore takes the closed box strictly into itself and is a contraction; its unique fixed point is the claimed physical simultaneous zero. The replay also encloses
−.004886 < F_xixixi < −.004884
and
.000882 < F_b F_(xi t) − F_t F_(xi b) < .000884.
These bounds are interval assertions on the whole box, not numerical Jacobian estimates.

## Local analytic and physical meaning

The source is real analytic in phase and in these separated pin variables. The strict cubic coefficient makes the multiplicity exactly three. By analytic preparation in phase it is a nonvanishing analytic factor times a monic cubic. Translating the local phase to remove the quadratic term gives a depressed cubic z³+P_1(b,t) z+P_0(b,t). At the triple, the parameter derivative of (P_0,P_1) is invertible by the displayed unfolding minor (unit normalization and the phase translation do not change its nonzero determinant). Thus the local discriminant is the ordinary cubic cusp 4P_1³+27P_0²=0. It separates the one- and three-simple-real-root regions and has two ordinary double-root arcs of opposite curvature, meeting at the cusp.

The pin box lies in strictly decreasing-density ratios and below t=.81, so C>0 by the previously certified constant-curve classification. The signed density and endpoint transform cap real source multiplicity at three. At the triple there are therefore no further real zeros. Compact phase continuation plus the separated tails (uniform at this finite pin with C bounded away from zero) excludes any exterior roots sufficiently near the cusp, so the local cubic counts also give the full finite real-root counts there. The result is a local component connection, not an identification of the distant or low-b portions of those arcs.


[Exact interval and physical kernel replay](hepp_ht_mixed_four_terminal_actual_finite_versal_triple_cusp_replay.py).
