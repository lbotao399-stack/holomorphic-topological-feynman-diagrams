# A rigorous finite-prefix certificate for the unresolved E vs A Abel regular order

Let E=1344344331 and A=2244343341, and retain normalized physical
J/4 throughout. Let a_i,k denote the physical mode k≥0 and
R_i the Abel regular coefficient at order five. For any integer N≥6,

 R_E−R_A = −(1/120)Σ_(0≤k<N)(k+1)^5(a_E,k−a_A,k) + remainder,

with
 |remainder| ≤ (13√π/20) (1+6/(N−5))^5 /(N−11/2)^2.

Thus absolute controlled tail caps at N=32,64,100 are respectively
.004475, .000547, .000176. This certificate does not assign the
sign or estimate the finite prefix from asymptotics. It gives a
directed prefix target for deciding the comparison by a bounded
physical computation. There is no new numerical mode replay here.

## Positive absolute envelope in actual paired shape variables

Use the same common centered mixed carrier and let
L=P+Q+D be the true hyperbolic perimeter, with P=h_xy,Q=h_xu,D=h_yu.
Write X=s_x−(s_y+s_u)/2 and Y=s_u−s_y. The exact multipliers are
A=cosh X cosh Y and E=cosh(3Y/2).
Since |X|+|Y|≤(P+Q)/2+D≤3L/4 and 3|Y|/2≤3D/2≤3L/4,
each multiplier minus 1 is at most
 (9L²/32) exp(3L/4).
Thus their pointwise absolute difference is at most
 (9L²/16) exp(3L/4). This is a bound on the actual common-carrier
difference, not a difference of absolute per-orbit upper estimates.

Use normal coordinates at x with Euclidean lengths P,Q and normal
triangle perimeter L0=P+Q+|Y_vec−U_vec|. Metric comparison gives
L≥L0, while L≤2(P+Q)≤2L0. In the centered carrier each y/u site
Poisson product has total positive exponent 7/2, so replacing
them by their collision values costs bounded factors
exp[(7/2)(P+Q)]. The two volume Jacobian ratios cost at most
exp(P+Q). The actual exterior pair damping is at most exp(-L/2).
Combined with the tilt bound above, these factors cost at most
exp[(9/2)(P+Q)+L/4]≤exp(5L0), aside from (9/4)L0².
This comparison retains the ENTIRE positive root collision star.

For w∈[0,1], put v=1−w² and m=exp(−2D). The beta numerator
sqrt[v(v+(1−m)w²)] ≤ v+(1−m)w²/2 ≤ v+L.
Thus the physical beta coefficient satisfies
 J_k(m)≤2/[(2k+1)(2k+3)]+L/(2k+1).
For b=k−5>0 and L≤2L0 this is at most 1/(2b²)+L0/b.
The geometric k damping is exp(−kL)≤exp(−kL0).
Homogeneity now gives
 ∫ L0^r exp(−b L0) dY_vec dU_vec
   =(4)_r (4π²/7) b^(-4-r).
Combining r=2,3 with the actual external 128√π and common
root star 7/(960π²), the absolute mode difference is at most
 156√π (k−5)^(-8).
This estimate involves no omitted ideal shell or unproved tail sign.

For k≥N, k+1≤(1+6/(N−5))(k−5). Multiply the mode bound by
(k+1)^5/120, then sum (k−5)^(-3) using the convex midpoint
upper ∫_(N−11/2)^∞ t^-3 dt. This proves the boxed-size
tail estimate above. Its numerical endpoint checks use only
outward rational sqrt(π), not data about the unknown prefix.
