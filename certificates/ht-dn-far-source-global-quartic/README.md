# Full physical source classification of the Gaussian far coefficient

Use physical A=(96 sqrt(pi)/5)xF_H and the same original Gaussian and source convention. Let b=−a and L(b)=lim_{w→infinity} w² A(−b,w). Then L is strictly decreasing for b∈[−2,2], with L'(b)<−.2 throughout. It has exactly one simple zero b*∈(.44,.71); L>0 before that zero and L<0 after it. In signed physical source coordinates the sole far coefficient zero belongs to a*∈(−.71,−.44), and Lambda'(a)>.2 everywhere on [−2,2]. This is a far coefficient zero, not an observation-width zero.

## Polynomial and directed coefficient guards

In the exact t=0 formula of the [exact physical far integral](../ht-dn-far-quartic-and-radial-reduction/README.md) or its Laplace-reduced companion, put delta=theta−1/2 so F=1+b delta. Before integrating the common positive shape, native radial factors and angular weight, the coefficient of b^j in the D expression is binom(4,j) delta^j G, with G=exp(−y theta/(1−theta)). The second expression is −2b F³ theta psi(y theta/(1−theta)); its coefficient for j>=1 is −2 binom(3,j−1) delta^(j−1) theta psi, with j=0 coefficient zero. This integrates all five polynomial coefficients separately in exactly the physical normalization (no fitted interpolation or other-profile scaling).

Run `nice -n 19 node FILE.js`. The five frozen directed coefficient intervals, rounded out further, are respectively
`(.194,.245), (−.410,−.338), (.002,.045), (−.104,−.083), (−.0041,−.0003)`.
Directed evaluation at b=.44 gives lower .0054650..., and b=.71 gives upper −.0027137.... The replay's assertions require lower>.004 and upper<−.002. Baseline compactified shape, angle and finite integral guards are unchanged. Each polynomial integrand is smaller in absolute angle bounds than the earlier two-sided 51 and 158 caps: use |delta|<=1/2, |G|,|psi|<=1, theta<=1 and the d^(-1/2) factor. Hence the same .001 per-coefficient tail reserve is ample. The code retains the actual signs of odd angular powers, positive pin bins and exponential attenuation. No previous universal far-source bracket needs to be identified with this Gaussian.

## Whole-source order by one scalar quadratic

Writing c_j for the five coefficients, on 0<=b<=2 one has
L'(b)=c1+2c2 b+3c3 b²+4c4 b³ < −.338+.09 b−.249 b² <=−.338+.09²/(4*.249)<−.329.
For −2<=b<=0, the c2 and c3 terms are nonpositive, while 4c4 b³ is at most 4*.0041*8=.1312; thus L'(b)<−.2068<−.2. Strict ordering and the two bracket signs give existence, simplicity and uniqueness. The common source-compact dominated convergence already established for t=0 extends to the physical interval [−2,2] by boundedness of F and source coefficients. Thus for any fixed source away from the sole zero the actual response has the corresponding sign at sufficiently large w; uniformity on compact subintervals separated from the zero holds without a quantified onset. Exactly at the zero the first finite-w correction is not covered by this result.
Run `node replay.js`. The independently frozen replay returned exit zero and the included coefficient and endpoint enclosures.
