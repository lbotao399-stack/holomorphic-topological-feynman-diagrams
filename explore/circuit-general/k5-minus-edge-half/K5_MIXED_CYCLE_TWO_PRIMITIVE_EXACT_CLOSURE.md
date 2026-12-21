# Exact closure to two positive K5−e scalar masters

Use the spectator-0 normalized position labels of K5_MIXED_CYCLE_STRICT_POSITION_EDGE_DELETION.md. Put
\[
 P=J[2320212422],\quad Q=J[2322212402],\quad
 M_2=J[2140212422],\quad M_3=J[2142212420].
\]
An exact finite position-IBP elimination and full direct-chart evaluations give
\[
 M_2=-\tfrac12(P+Q)+8\sqrt\pi\,\zeta(2),\qquad
 M_3=-2P-3Q+8\sqrt\pi+16\sqrt\pi\,\zeta(2).
\]
In particular the earlier four-master combination closes to
\[
 J[2122212422]=P-Q+2M_2-2M_3
             =4(P+Q)-16\sqrt\pi(1+\zeta(2)).
\]
Thus at most two unevaluated primitive position functions suffice for all four masters, and only their sum is needed for the original mixed scalar. Neither P nor Q is evaluated here. No assertion of their linear independence or of the minimal master count is made.

## Exact row certificate

The portable files are k5_mixed_cycle_two_primitive_certificate.json and k5_mixed_cycle_two_primitive_verify.cjs. Run `node k5_mixed_cycle_two_primitive_verify.cjs k5_mixed_cycle_two_primitive_certificate.json` and expect `[148,22,12,150]`: 148 original row recipes, 22 verified direct chart selectors touched by elimination, 12 distinct charts in the two final residuals, and 150 pivot rows including the two declared primitive variables. A completed graph key is the string of doubled powers plus ASCII offset 80 in lex upper-triangle order on vertices 0 through 5, canonicalized by sorting invariant vertex signatures (the multisets of incident weights), then minimizing over permutations within equal-signature classes. Thus coefficients grouped together have verified completed isometry and equal normalized position scalar.

The checker reconstructs every original shift from its center and spectator/moving labels, checks every strict doubled cluster cut for each nonzero pointwise term, and uses the signed position-space divergence row without Gamma conversion. Integral exponents can be negative on completed edges but the position integrands stay pointwise nonnegative and absolutely convergent by strict clusters. It checks direct chart selection and uses only exact BigInt fraction-free row arithmetic. The two residuals read, before evaluation, \(M_2=-(P+Q)/2+A/4\) and \(M_3=-2P-3Q-B/4\).

## The complete arithmetic of A and B

All twelve residual anchors have a zero link between their two moving vertices. The chart selectors in JSON give the spectator, those vertices, and the three terminal powers for each star. Each is either a convergent two-point Riesz convolution (terminal vector contains exactly one zero), a parity-uniform ordinary triple-\(K\) star in its direct band, or a unique star-triangle case. Their normalized product times polar shape measure is in every case \(32\sqrt\pi\) times one dimensionless shape moment. For checks: Riesz weights \(x/2,y/2\) add inverse distance exponent \(x+y-5\) opposite the zero terminal and coefficient
\[
 \frac{\Gamma((5-x)/2)\Gamma((5-y)/2)\Gamma((x+y-5)/2)}
      {\Gamma(x/2)\Gamma(y/2)\Gamma((10-x-y)/2)}.
\]
The only ordinary three-point doubled star types in the twelve terms are 333,331,222,422,442 (up to permutation). Their prefactors and perimeter powers are \(8/\sqrt\pi,1;\ 8/\sqrt\pi,1;\ \pi^{3/2},1;\ \pi^{3/2},1;\ \pi^{3/2}/2,0\), respectively. Their inverse side exponents are (1,1,1); one only opposite weight 1; (0,0,0); one opposite each weight 2; and \(5-s_i\) opposite weight \(s_i\), respectively. The last is uniqueness. Terminal edges add their doubled powers to the inverse side exponents, and polar normalization for perimeter power p is \(16/(2^p\sqrt\pi)\). Every recorded \(L\) below includes the terminal edges.

Combine by symmetry before any shape evaluation. For sorted inverse-distance exponent triple L, the remaining moment is \(H_L=\int\prod_i u_i^{1-L_i}(1-u_i)\,du_1du_2\) on \(u_1+u_2+u_3=2,\ 0<u_i<1\). Grouped coefficients and exact moments are:

| L | coefficient in \(A/(32\sqrt\pi)\) | coefficient in \(B/(32\sqrt\pi)\) | \(H_L\) |
|---|---:|---:|---:|
| 144 | −47 | 115 | 1/4 |
| 233 | −4 | 11 | 1/2−ζ(2)/4 |
| 234 | −42 | 114 | −1/8+3ζ(2)/16 |
| 244 | 66 | −170 | 3ζ(2)/16 |
| 333 | 12 | −30 | 3/4−3ζ(2)/8 |
| 334 | −2 | 6 | 1/4 |

Each moment is absolutely integrable. For a finite exact evaluation, expand the three factors \((1-u_i)\), then apply \(u_1+u_2+u_3=2\) to raise exponents in each monomial until some exponent is nonnegative. Use that variable as w and expand its nonnegative power as \((2-u-v)^c\). On a common hard cutoff \(u,v,w\ge\delta\), the w cutoff in such terms changes only \(O(\delta^2)\) because u and v approach one at that corner. For the resulting two-side monomial \(u^a v^b\), its hard constant equals the independent Mellin constant of
\[
 \frac1{(a+1+z)(b+1+t)}
 -\frac{\Gamma(a+1+z)\Gamma(b+1+t)}{\Gamma(a+b+3+z+t)}.
\]
Only one Mellin variable can carry a pole at either of the two disjoint singular corners, so the independent constant agrees with the hard one. In the beta term, clearing the at-most-simple poles in z and t leaves rational Gamma-shift factors times \(1-\zeta(2)zt\) at the needed bidegree. Applying this finite rational recurrence gives the displayed table. The grouped arithmetic is \(A=32\sqrt\pi\,\zeta(2)\) and \(B=-32\sqrt\pi-64\sqrt\pi\,\zeta(2)\). There is no fit to approximate period values and no arithmetic claim about P or Q.

