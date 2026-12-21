# Exact moment optimization and finite-width box-mixture bracket

This is for the corrected averaged rank-five DD/NN coefficient ratio, in the common positive orientation, not any individually named label. Let the even marker have half-support [0,S], be nonnegative and decreasing away from zero, with b(0+)=1. Values at jumps do not affect the integrals. The layer-cake representation b(z)=P(A>z) for z>0 assigns a probability to its box radius A in (0,S]. Its half-line moments satisfy M0=E A, M2=E A³/3. The preceding narrow-width theorem gives coefficient (96/143) M2/M0 multiplying R^(-2).

## Is the asymptotic optimum unique?

If the fixed second moment means the normalized M2/M0 (the second moment of the normalized marker), the leading coefficient is identical for all admissible profiles: there is no distinguished leading-order optimizer. This comparison cannot decide the next order.

If it means the raw M2 with fixed center height, set m=3M2. For 0<m<S³, Jensen and A³<=S² A give
  m/S² <= M0 <= m^(1/3).
The upper equality requires A=m^(1/3) almost surely, so the single box of that radius is the unique minimizer of the narrow DD/NN ratio coefficient, up to null sets. The exact minimum is (32/143)m^(2/3). In the class of continuous or smooth taper profiles, the box is not present, but can be approximated at exact moment: take an arbitrary smooth centered decreasing transition across unit radius, with support [0,1+epsilon], converge to the unit box, and scale the radius by (m/E A³)^(1/3). The strict slack m<S³ keeps support below S once epsilon is small. The optimum there is an infimum, not a minimizer. If support is required to reach S exactly, a small additional outer box layer, or a smooth approximation to it, allows the same infimum at interior m; exact attainment fails.

The upper coefficient bound is (32/143)S². Equality requires A supported on {0,S}, which is inadmissible for 0<m<S³ because b(0+)=1 forbids the atom at zero. It is a sharp supremum: let A have radii epsilon and S, with probability of S equal to (m-epsilon³)/(S³-epsilon³). These are bona fide decreasing two-step markers with the required moment. For 0<m<S³ they can also be smoothly approximated at exact moment using two smooth radius laws supported in tiny neighborhoods whose third moments bracket m. At m=S³ only the box of radius S is allowed.

## Sharp finite-width interval without box-ratio monotonicity

Fix finite R>0. Let n(a),d(a) be N,D for the unit-height box of radius a; thus they are respectively the integrals of F_N(t),F_D(t) over t>R/a, with n(0)=d(0)=0. Both are continuous on [0,S], strictly positive for a>0, and easily computed by a single cumulative integration of the already-folded densities. Positive Tonelli gives the ratio for arbitrary b as E[d(A)]/E[n(A)].

Unconstrained, this is the n-weighted average of box ratios; for the unit-height linear tent of support S, A is uniform on [0,S] and its exact ratio is ∫_0^S d(a)da / ∫_0^S n(a)da. Thus it is bracketed by the infimum and supremum of box ratios on (0,S]; no claim that the tent is above or below the full-radius box follows just from pointwise marker order.

With fixed raw moment 0<m<S³ the interval is sharper. On the compact two-radius domain 0<=a<=m^(1/3)<=c<=S take the minimum and maximum of
  [(c³-m)d(a)+(m-a³)d(c)]/[(c³-m)n(a)+(m-a³)n(c)].
At a=c=m^(1/3) use the continuous extension d(a)/n(a). This interval is exact for the closure allowing A=0 and is sharp in the original class: if the extremizer uses A=0, replace that radius by epsilon and rebalance the probabilities to preserve the moment, converging by continuity. This is a two-dimensional box-based finite-width certificate; outward intervals for box integrals can be inserted without separately solving arbitrary marker problems.

For a direct proof, let μ be the law of A and split into A³<m, A³=m, A³>m. The lower deficit integral H=∫_(a³<m)(m-a³)dμ(a) equals the upper excess integral. If H=0 the law is the single box. Otherwise for every low a and high c define the two-radius law with probabilities (c³-m)/(c³-a³) and (m-a³)/(c³-a³). Mix these laws against (c³-a³)dμ(a)dμ(c)/H and retain the original atom at m^(1/3). Integration over c reproduces the original lower law and integration over a the upper law; hence this is an exact disintegration. In the ratio of the mixed law, each of the displayed two-box ratios is weighted by its strictly positive denominator, proving the bracket. Every candidate pair is itself such a law, proving sharpness and avoiding any unproved monotonicity.

For reference, the full-support linear tent has m=S³/4 and leading ratio coefficient (16/143)S², strictly between the sharp minimum (32/143)S²/4^(2/3) and supremum (32/143)S². Those asymptotic comparisons alone are not finite-R orderings.
