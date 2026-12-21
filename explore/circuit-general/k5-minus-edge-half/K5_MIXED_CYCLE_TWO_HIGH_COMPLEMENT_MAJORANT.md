# Subtraction-free complemented moments for the selected two-high sector

This is a replacement of the previous two-high Jensen contribution, not a newly added spherical family. It improves the certificate for that sector by more than 20-fold at a much smaller directed-contraction count, though the absolute gain in the full estimate is small.

Use the previously selected pair of doubled-weight-two edges, both at exponent at least 11, with third exponent 0. Under the positive normalized three-site measure let
\[
 m=\mathbb E[z^{11}w^{11}],\qquad
 d_z=\mathbb E[z^{11}(1-z)w^{11}],\qquad
 d_w=\mathbb E[z^{11}w^{11}(1-w)].
\]
The exact geometric tails and tilted joint Jensen give sector lower, before fixed-anchor masses, \(m^3/(d_zd_w)\). Earlier evaluation enclosed \(d_z=m-\mathbb E[z^{12}w^{11}]\) and \(d_w=m-\mathbb E[z^{11}w^{12}]\) by separately expanding the large signed moments, leaving upper endpoints of roughly \(5.41\times10^{-4}\). Lower endpoints even became negative from outward interval cancellation. No negativity of the actual complemented moments was implied.

For a positive comparison valid on the whole site domain, use
\[
 z^{11}(1-z)\le \frac{5^5}{6^6}\,z^6,\qquad 0\le z\le1 .
\]
This follows from the exact maximum of \(z^5(1-z)\) at \(z=5/6\), endpoints included. It is an optimal one-monomial envelope for exponent six, not a fit to moments. Consequently
\[
 d_z\le\frac{3125}{46656}\mathbb E[z^6 w^{11}],\qquad
 d_w\le\frac{3125}{46656}\mathbb E[z^{11}w^6].
\]
Only positive comparison and lower-degree polynomial moments now enter the denominator. In addition there is an independent positive numerator cross-check
\[
 m\ \ge\frac{(\mathbb E[z^8w^8])^2}{\mathbb E[z^5w^5]}
\]
by log-convexity of the moments of the positive variable \(zw\), or Cauchy–Schwarz. This makes a lower available without evaluating \(m\) anew. At the default precision it is weaker than the previous audited, directly expanded endpoint for \(m\), so the checker uses the better of the two lower endpoints. No \(11/12\) high-moment subtraction is performed.

The same geometry with third exponent 0 lets both leaf contractions conditional on the shared site be computed separately with ordinary sphere-coordinate moments. At \(K=1024\) the standalone Node BigInt checker k5_mixed_cycle_two_high_complement_majorant.cjs takes 30,481 directed central contractions, under one-quarter of the previous count, and about two seconds in hosted V8. It proves
\[
 d_z\le0.0001113475627543445528788477194199332740,\qquad
 d_w\le0.0001256093481828894081430088074869161072.
\]
The rational comparison on the numerator gives an independent lower \(0.0004046283941671545880072820579317991969\), compared with the already audited stronger \(0.0004280355661865288753137741791087994712\).

After multiplying the exact fixed-anchor mass intervals, the sector contributes additional spherical \(S\) of at least \(0.0000003383311987158021629894942806732278\), or physical \(0.0004822884060187732848763661953758793526\). The previous physical sector contribution \(0.0000230840674358988\) is superseded. Reusing unchanged the disjoint degree-ten cube, one-high/other-low family, and one-high/one-moderate family gives the directed global lower \(19.6061485896058430432073537176034909830355\), hence
\[
 19.60614<P+Q<26.556.
\]
The reported improvement isolates the denominator issue; the remaining numerator uncertainty and global importance of this one sector are limited. No other two-high family, degree-cube enlargement, or new upper bound is claimed.
