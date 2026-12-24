# Angular and Jacobian refinement of the signed K5 spectral tail

In the original physical regular contrast R_E-R_A=-W/120, keep the accepted finite modes k=0,...,6 unchanged. The newly sharpened strict whole interval is

    -0.123224 < R_E-R_A < 0.011290.

The sign remains unresolved. This uses no new numerical cubature.

## Extend the finite-mode geometry inequalities to the same tail carrier

Use the one-sided score and common placement factors established in SIGNED_TAIL_LEDGER.md: 4/9 for the upper side, 5/9 for the lower magnitude, and 817/1000 for the common positive Haar placement integral. The existing finite angular/Jacobian certificate, ht_mixed_K5_EA_retained_jacobian_angular_finite_prefix.md and its exact Python replay, proves two additional inequalities before any mode-specific integration:

1. Retain the benefit of the true hyperbolic normal Jacobians. For x>=0, sinhc(x)<=exp(x)/(1+x); this follows directly for x>=1, and from atanh(x)>=x for x<1. The product of the two radial Jacobian savings is at most 1/(1+P+Q)<=1/(1+L/2), since the true sides P,Q,D obey D<=P+Q and L=P+Q+D. For each Gamma(n,b) positive radial moment of order n=6 or 7, Cauchy gives E[H/(2+H)] >= (EH)^2/E[H(2+H)] = n/(2b+n+1). Thus multiply each old exact Gamma moment by (2b+1)/(2b+n+1), with b=k-1/2. This applies to both signed sides.

2. On the A-E side, retain X^2 <= (P+Q)^2/4 inside the quadratic remainder; the score envelope is (P+Q)^2 exp(M)/8. If d=D_tan/L_tan in the flat normal tangent direction, then (P+Q)/L <= (P+Q)/L_tan=1-d, since both root distances equal their tangent lengths and the third true side is at least its tangent length. This is a pure direction factor, not an axial-placement average. In the exact elliptic parametrization of the old radial proof, d=(1-z^2)/2, and the angular density in z on [0,1] is proportional to 1+5z^2-5z^4-z^6. The normalized integral of (1-d)^2=((1+z^2)/2)^2 is exactly 76/165. Place this factor only on the positive supplier; the E-A side used Y^2 instead and receives no such gain. The Haar cap is already uniform in shape and orientation, and the radial bound is the same for each fixed direction, so these operations commute.

## Far tail and exact recomposition

For k=7,...,255 apply both geometric factors as indicated. For k>=256 keep the old convex midpoint remainder of ht_mixed_K5_EA_Haar_holder_whole_prefix_tail.py, deliberately dropping its Jacobian saving; this preserves a positive pointwise majorant. The 76/165 angular average still multiplies that positive far-tail supplier: it was taken on the direction at each k before the radial integration, and the far-mode argument only replaces positive k-dependent beta/radial factors by denominators in b and sums b^-3. The nonnegative series can be bounded per mode and summed. All modes, orientations, placements and ideal sectors remain covered.

Let C be the exact old unsigned cap(7), and D be the same exact arithmetic sum with the two Jacobian ratios inserted for k=7,...,255 and the old unchanged generic remainder at k>=256. Replace the old standalone tail [-C,C] with

    [-(817/1000)(5/9)D, +(817/1000)(4/9)(76/165)D].

Its directed magnitudes are 0.0009636227661405378... and 0.00035508038897784665..., respectively. Recompose directly from the original outward (-0.125159,0.013833): the accepted finite-mode lower and upper ledger were greater than -0.125159+C and less than 0.013833-C, respectively. The new exact outward diagnostics are -0.1232239175973407... and +0.01128937522017801.... This replaces the simpler signed-tail interval; it is not an additional deduction of C after the preceding replacement. The existing finite-mode angular/Jacobian and score gains and the old k1 spatial deletion are credited exactly once.

Replay the exact calculation with `python verify_angular_jacobian_tail.py <directory-with-the-pinned-source-artifacts>`. The predecessor hashes and all directed arithmetic were independently replayed.
