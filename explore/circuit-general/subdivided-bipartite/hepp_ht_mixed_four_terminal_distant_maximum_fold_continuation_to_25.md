# Identified continuation of the distant maximum-fold branch to b=25

The previously certified distant maximum fold is rigorously one connected analytic maximum-fold graph throughout **25≤b<b_end**, where b_end is its original algebraic t=0 endpoint in (280,300). This proves a long actual continuation toward the finite triple cusp without claiming that they already meet. In particular the intermediate certified point at b=25 is on the named distant branch, not merely another maximum fold.

## Exact fences

Work in the corrected physical source. The direct raw integrand contributes sqrt(1−qx); the checker verifies symbolically that its polynomial numerator over (1−qx)^(-3/2) is the raw coefficient times (1−qx)^2, in agreement with the separate p_j route. Put z=1/b, k=t/(1+t). Use F_0 for the normalized source without the extra polynomialization factor, F_s=(1−k)^3 F_0, and G=e^(−xi)F_0. The sign of D=F_(s,xi)−F_s is the sign of G'. The sign of K=(1−k)F_(s,k)+3F_s equals that of F_(0,t), since (1−k)^4 F_(0,k)=K and k_t>0.

The three continuous closed chart fences [b_lo,b_hi] × [0,t_hi] × [xi_a,xi_b] are
- [25,50] × [0,.28] × [−.34,−.20];
- [50,100] × [0,.16] × [−.29,−.20];
- [100,300] × [0,.08] × [−.25,−.18].

In each chart the exact Bernstein certificate gives: D(xi_a)>0>D(xi_b); K<0 on the entire fenced phase interval; and F_s(xi_b)−(xi_b−xi_a)D(xi_b)<0 at t=t_hi. At t=0 a fixed phase also has positive F_s on each b range up to b=280, choosing −.26, −.245, −.22 in the three charts. All signs are strict rational assertions with error guard 10^(-6). The replay uses degree 40 in the corrected tilt, degree 20 in phase, and differentiates the same polynomial in k or xi. The weight norm is less than 15000; t≤.28 and the exact low-degree denominators bound the summed k derivative weights below 300000. For q<.23 and the bounded phases, the explicit positive-series majorant for tilt, its k derivative, exponential and the phase derivative gives a uniform remainder below the displayed guard, using deliberately loose prefactor 10^9. Arithmetic uses exact rational/integer tensor Bernstein coefficients.

## Why the identified branch is connected

All chart pins have C>0 (upper constant crossing t>.81) and strictly decreasing density. The derivative G' therefore has at most two stationary zeros and G'' has at most one zero; the positive-to-negative derivative bracket contains the unique local maximum, with strictly negative second derivative. Its height is analytic and strictly decreases with t because K<0 at the stationary point. It is strictly negative on the upper pin edge: from the maximum to xi_b the graph is concave, and the right-end tangent evaluated at xi_a is strictly negative by the fence test. The t=0 positive phase tests ensure the maximum starts positive for every b≤280. For b∈[280,300], the earlier corrected distant-fold proof establishes its unique t=0 sign crossing at b_end (it is the same unique maximum). Hence every vertical line 25≤b<b_end contains exactly one maximum-fold crossing inside the relevant chart.

At b=50 and 100 the pin ranges are nested and both certify the same unique local maximum, so their roots agree. The derivative and curvature are strictly nonzero at every crossing, giving one analytic graph. In the overlap of the 100–300 chart with the previously certified tiny-pin distant fold, the maximum is the same, so the present analytic graph is its continuation. No statement is made here about extension below b=25 or gluing to the cusp arcs.


[Exact corrected-kernel continuation replay](hepp_ht_mixed_four_terminal_distant_maximum_fold_continuation_to_25_replay.py).
