# Certified middle box with separated radii: no elliptic evaluations

For entry 10, take the full-angle prolate boxes
\[
(\xi_u,\eta_u)\in[2,5/2]\times[3/4,1],\quad
(\xi_v,\eta_v)\in[9/8,3/2]\times[-1,-3/4].
\]
The normalized affine contribution over this whole middle box is in \([4.6179423016,4.6185458624]\,10^{-6}\). This contains (and replaces for coverage accounting) the earlier tiny tensor-Gauss patch; it is disjoint from the exterior and from the middle annulus where both radii are at least 8. The rest of the middle is not certified.

## Separated exact moment reduction

Let \(a,b,P,s_u,\rho_u\) and \(c,d,Q,s_v,\rho_v\) denote the two shape sets as in the projector note. On this box \(a\ge11/8\), \(c\le3/8\), and \(c/a\le3/11\). The dimensionless mixed Coulomb denominator admits its uniformly convergent spherical expansion
\[
 \frac1{|u-v|}=\frac1a\sum_{\ell\ge0}(c/a)^\ell P_\ell(q/(ac)),\qquad q=u\cdot v.
\]
For each finite Legendre polynomial, its product with the exact averaged numerator (degree five in \(q\)) has azimuth average obtained with the finite moments
\[
 \frac1{2\pi}\int_0^{2\pi}q^j\,d\phi=
 \sum_{h=0}^{\lfloor j/2\rfloor}\binom j{2h}
 \frac{\binom{2h}h}{4^h}
 s_u^{j-2h}s_v^{j-2h}(\rho_u^2)^h(\rho_v^2)^h .
\]
Each term of the degree-16 prefix is therefore a rational coefficient times a product of two **two-variable** rational moments, not a four-dimensional pointwise elliptic evaluation. The shapes of each moment are
\[
 \int a^\alpha b^\beta P^\gamma s_u^j(\rho_u^2)^h\,d\xi_u\,d\eta_u
\]
and similarly on the retained v box. Their powers are integers, with \(s=(1+\xi\eta)/2,\ \rho^2=(\xi^2-1)(1-\eta^2)/4\) and the two distances linear in \(\xi,\eta\). The algorithm uses the exact sphere projector and Cartesian prefactor \(1/512\) after normalized azimuth averaging and the two prolate Jacobians. This leaves exponents \((a^4b^4P^5 c^5d^2Q^3)^{-1}\) from the original star denominators in the amplitude measure. At L=16 there are 225046 combined couplings of 9309 distinct u-moments and 3085 distinct v-moments.

## Rigorous bivariate moment cubature and tail

Precompute interval quadrature-node powers for each side. For u split the rectangle into \(2\times2\) pieces and for v into \(4\times2\). On every piece do tensor Gauss of order 26 per axis:
* Detect one root of the degree-26 polynomial in each disjoint rational bracket by opposite exact signs, then bisect in exact rationals. Its normalized quadrature weight has a checked interval from \(1/((1-x^2)P_{26}'(x)^2)\), evaluating the derivative at the rational center and bounding variation using the sum of absolute coefficients of \(P''_{26}\).
* Pointwise rational factors are evaluated with outward binary64 intervals. Sum endpoints use conservative binary64 error guards for the at-most 676 positive absolute-term sums; final signed coupling accumulation uses fsum rounded outwards. Coefficients are generated and collected exactly as rationals before conversion.
* For each local monomial moment use directional complex Cauchy disks of twice the real halfwidth in that axis, the other variable on its interval. The linear focal factors have positive checked lower moduli on these disks; all upper moduli of the polynomial shape factors follow by the triangle inequality. Taylor remainder after degree \(2N-1\) in one axis has normalized integral-minus-quadrature bound \(2M(1/2)^{2N}/(1-1/2)\), where \(M\) is its disk maximum. Sum by tensor telescoping. This error is applied to each moment before multiplying and summing the signed couplings.

This gives prefix interval \([4.618244067476558,4.618244096501801]\,10^{-6}\). For the Green expansion tail use \(|P_\ell(q/(ac))|\le1\). Bound the projected numerator in absolute value term by term after replacing \(|q|^j\le (ac)^j\); all local norm bounds use exact rational endpoints. The resulting bound for the density majorant with \(1/a\) already included is below 73.300. The entire prefix omission is bounded by the box volume times that majorant times \((3/11)^{17}/(1-3/11)\), less than \(3.018\cdot10^{-10}\). Adding the tail gives the stated full box interval. Independent direct tensor quadrature of the projected shape and azimuth densities at shape orders 8, 12 and 16 gives \(4.6182442448,\ 4.6182440820,\ 4.6182440820\) in units of \(10^{-6}\); this is validation only, not used to certify the endpoints.

The replay takes `16 26` (Legendre degree and per-axis Gauss order) and took about 76 seconds cold. Its statistics sharply separate the two errors: the outward rational-moment prefix width is about \(2.90\cdot10^{-14}\), and the angular multipole tail controls essentially the entire final width. There are zero K/E evaluations, only bivariate cached moments. A single core box is not expensive relative to its width, but the exact positive separation condition matters: if the same total absolute majorant 0.859 were used and a \(10^{-6}\) tail alone were desired, the needed Legendre order would be about 10 at ratio \(3/11\), 20 at \(1/2\), 68 at \(0.8\), 324 at \(0.95\), and 1817 at \(0.99\). Thus this is an atlas method for separated radii, not a practical near-diagonal algorithm. No global middle point estimate, QMC error bar, or sign inference is coupled to the certified box.

Counting only disjoint certified pieces, the union of the entire outer region, the middle both-radii-at-least-8 annulus, and this box is in \([4.2130084,9.2860376]\,10^{-5}\). The earlier tiny box lies inside this new one and is not added. All remaining middle regions are unresolved.

A lower-cost cold replay on the exact same box, arguments `10 20`, runs in roughly 20 seconds and still certifies positivity: [3.8849151,5.3515731] × 10^-6. Its Legendre tail is 7.33329 × 10^-7; the rational-moment prefix width remains below 6.44 × 10^-13. The lower-order interval is not an additional contribution; it benchmarks the tolerance–cost tradeoff.
[Exact outward moment replay](remaining_nonplanar_entry10_middle_separated_box.py) (`16 26`) and [independent direct shape replay](remaining_nonplanar_entry10_middle_separated_box_direct.py). The separate cold rational-moment and exact-elliptic shape paths matched the stated interval and fixed-box diagnostics. This box is disjoint from the announced exterior and annulus, not from the earlier tiny middle patch.
