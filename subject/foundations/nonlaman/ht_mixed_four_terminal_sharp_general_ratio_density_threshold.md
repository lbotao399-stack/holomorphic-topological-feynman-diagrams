# Sharp pin-ratio threshold for all-separated pushed-density monotonicity

For the physical separated middle-threshold matched coefficient described in ht_mixed_four_terminal_general_ratio_density_sign.md, let b=b_original/a>1 after scale normalization, t=b_original/c_original∈(0,1), and use its canonical phase. The interior pushed density is strictly decreasing for **every finite separated c>b if and only if b≥b_sh**, where b_sh is the unique zero in (38/25,153/100) of
R(b)=19600b⁸−14560b⁷−69030b⁶+47358b⁵+70899b⁴−48492b³−21051b²+12528b+1728.
The certified bracket is (173757/113848,295969/193923), approximately (1.5262191694188743,1.5262191694641687). Equality is on the strictly decreasing side for every finite c; the initial contact controlling the threshold occurs only on the t=0 cusp boundary.

## Boundary reduction and exact optimization

Retain the earlier numerator Z(x,t;b), whose sign is opposite to the sign of the density derivative on 0<x,t<1. Expand in the four degree-three Bernstein basis elements in t, naming the coefficient sheets S0(x;b),…,S3(x;b). Their exact factorizations allow
S0=b² Q0,
S1=[−2b((b+1)x−2b)/3] Q1,
S2=[((b+1)x−2b)²/3] Q2,
S3=−2x(b−1)(b+1)(x−1)²((b+1)x−2b)³.
Each prefactor on the first three lines is positive, and S3 itself is strictly positive in the open interval. The Q_i are quartics in x. The replay derives them from the actual general-b finite rectangle, not a fit.

For b≥3/2, Q1,Q2 and ∂b Q0−1 are nonnegative on [0,1]. These are exact coefficient checks: split x into eight contiguous subintervals of length 1/8, express each Q or derivative in the Bernstein basis in the affine coordinate on each subinterval, and then substitute b=3/2+h; each resulting polynomial in h has nonnegative power coefficients. The same eight-panel check gives Q0≥0 at b=153/100 (even for every greater b), using the shift b=153/100+h. At b∈[1,38/25], the single sample Q0(1/2;b) is strictly negative: Bernstein coefficients in b on that interval are exactly (−3/2,−697/300,−39257/15000,−17539/250000).

Thus the continuous minimum m(b)=min_[0,1] Q0(x;b) strictly increases at rate at least one for b≥3/2. It is negative at 38/25 and nonnegative at 153/100. Any zero contact must occur at an interior minimizer x since Q0(0;b)=32b²(b−1)>0 and Q0(1;b)=15(b−1)³>0, hence is a common zero with ∂x Q0. The exact resultant equals
442368 b²(b−1)^6(b+1)^4(5b−3) R(b).
It is nonzero at b=153/100, confirming m strictly positive there. Exact Sturm counts isolate one R root in the stated bracket and no others in (38/25,153/100). Therefore m crosses exactly at b_sh.

For b≥b_sh all four sheets are nonnegative, and the strict t³S3 contribution gives Z>0 everywhere on the open (x,t) square, including when b=b_sh. Conversely if 1<b<b_sh there is interior x with S0<0 (the explicit x=1/2 below 38/25, or a minimizing interior x above it), and by continuity this negative Z persists for some positive t and hence some finite c. This proves sharpness for the **all-separated-c** property, not a classification at each fixed c.

One attained exact counterexample very close to the threshold uses b=7631/5000=1.5262, x=13/25, t=10^−6 (so c=10⁶b); its exact Z is −7514802157730294913518552900187717534573/11920928955078125000000000000000000000000000<0. It is interior in both variables. No zero-count claim or direct-coalesced-graph claim follows from this geometric monotonicity classification.

