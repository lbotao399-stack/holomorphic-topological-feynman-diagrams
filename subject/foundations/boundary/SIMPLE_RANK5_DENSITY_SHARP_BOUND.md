# Sharp bound for the nonmonotone averaged rank-five ratio

The question is whether the demonstrated shell limit 3/2 is the universal sharp upper bound. Since nonnegative bump responses are weighted averages of the ratio of the two densities, this is precisely the pointwise density question. For t=u/v≥1, the original fold gives F_D/F_N<1, since f(u−v)≥0 and all other DD factors are strictly below their NN counterparts. Only 0<t<1 needs work.

Set r=2t/(1+t²), k=(1−h)/(1+h), rescale v by sqrt(1+h), then in the resulting p-integral put y=p/v² and z=(1+t²)/(1+t²+y). The common k distribution is the normalized semicircle on [−1,1] after even/odd pairing; NN carries factor 1+k² and DD carries 2k. The v integration gives the denominator power five: with Gamma(4,1) density and v dv Jacobian, the integral is proportional to y³∫v⁹exp[−v²(y+1+t²−2kt)]dv. For X=rz the semicircle integrals are exactly 5(1+X²)/(4(1−X²)^(7/2)) and 5X/(2(1−X²)^(7/2)), respectively. One way to check is to differentiate the semicircle Stieltjes transform twice to get J_3(a,b)=(a²−b²)^(−3/2), then twice more; weighted k and k² moments are linear combinations of J_3,J_4,J_5.

Up to the same positive constant, including the t-dependent scaling, the two densities are thus integrals over z∈(0,1) with common weight z^(1/2)(1−z)^3(1−r²z²)^(−7/2), NN integrand (1+r²z²)(P−Q), and DD integrand 2rz(P+Q), where P=sqrt((1+r)/(1+rz)) and Q=sqrt((1−r)/(1−rz)). For r in a compact neighborhood of zero the integrated Taylor expansion is justified uniformly on the z interval. Relative r² coefficients are 15/26 for NN and 37/78 for DD, giving ratio (3/2)[1−(4/39)r²+O(r⁴)] = 3/2−(8/13)t²+O(t⁴). Specifically, normalized by its leading term, NN has coefficient E[1/8+Z/4+(41/8)Z²] for Beta(3/2,5). DD has coefficient E[(7/2)Z²−(1+2Z−3Z²)/8] for Beta(5/2,4). At the opposite endpoint r→1, the integrands are dominated by constant times (1−z)^(−1/2); P and Q separately are bounded by sqrt(2) and one, respectively. Q vanishes almost everywhere at r=1, and the remaining DD/NN pointwise factor is 2z/(1+z²)<1. Thus a counterexample must lie strictly away from both endpoints.

There is also a lower-dimensional elementary sign formula free of nested radicals. Set a=(1−r)/(1+r) and q=Q/P=sqrt(a(1+rz)/(1−rz)). Then the entire sign of 3F_N/2−F_D is the sign of
  ∫_(sqrt(a))^1 sqrt(q²−a) (1−q²)^3 q^(−7) [q^4(1−5q)+a²(5−q)] dq.
Indeed rz=(q²−a)/(q²+a), and after substitution all q²+a denominators and numerators cancel. The signed polynomial in brackets is positive at q=sqrt(a) and negative at q=1, so a pointwise integrand comparison here does not suffice. The integral is rationalizable via q=sqrt(a)(1+w²)/(1−w²). The global sign is proved below by an exact Bernstein certificate.

## Completion: the universal upper bound is exactly 3/2

For 0<t<1 make one more change of variables in the signed q integral. Set x=(1−sqrt(a))/(1+sqrt(a)), Y=x² and q=sqrt(a)(1+xZ)/(1−xZ) with 0<Z<1. The ratio sign is precisely the sign of ∫_0^1 W_Y(Z) B_Y(Z)dZ, with
  W_Y(Z)=sqrt(Z)(1−Z)^3(1−YZ)^3/(1−YZ²)^7,
  B_Y(Z)=3−11Z+26YZ²(1−Z)+Y²Z^4(11−3Z).
Every omitted factor is strictly positive. To check the change independently, write H=xZ and c=sqrt(a)=(1−x)/(1+x). Then sqrt(q²−a)=2c sqrt(H)/(1−H), dq/dH=2c/(1−H)² and (1−q²)=4(x−H)(1−xH)/[(1+x)²(1−H)²]. The signed polynomial q^4(1−5q)+a²(5−q) equals c^4/(1−H)^5 times
  (1+H)^4[(1−H)−5c(1+H)] + (1−H)^4[5(1−H)−c(1+H)].
After multiplying this last bracket by 1+x its expansion is [−44H−104H³−12H^5]+x[12+104H²+44H^4]. Substituting H=xZ makes this 4x B_Y(Z). The denominator factors combine to (1−H²)^7, giving the asserted weight.

Subtract the total derivative 2 d[Z(1−Z)W_Y(Z)]/dZ from W_Y B_Y. Both endpoint values of Z(1−Z)W_Y vanish for 0<Y<1. The residue is Y W_Y times
  26Z²(1−Z)+YZ^4(11−3Z)+6Z(1−Z)/(1−YZ)−28Z²(1−Z)/(1−YZ²).
Let A(Y,Z) be this last expression multiplied by the positive denominator (1−YZ)(1−YZ²). Its four power coefficients in Y, in ascending order, are
  A0=6Z−8Z²+2Z³;
  A1=−4Z³−11Z^4+23Z^5;
  A2=15Z^5−34Z^6+3Z^7;
  A3=11Z^7−3Z^8.
The cubic Bernstein rows in Y are A0, A0+A1/3, A0+2A1/3+A2/3, A0+A1+A2+A3. Use the degree-eight Bernstein basis in Z. Their coefficient numerators, all with common denominator 840, are
  0, 630, 1020, 1200, 1200, 1050, 780, 420, 0;
  0, 630, 1020, 1180, 1076, 745, 410, 595, 2240;
  0, 630, 1020, 1160, 952, 515, 150, 70, 0;
  0, 630, 1020, 1140, 828, 360, 0, 0, 0.
These are exact by the power-to-Bernstein rule Z^j = SUM_(i=j)^8 [binom(i,j)/binom(8,j)] binom(8,i) Z^i(1−Z)^(8−i). All are nonnegative and columns 1 through 5 (indices starting at zero) are strictly positive in every row. Therefore A>0 on the interior, the residual has strictly positive integral, and 3F_N/2−F_D>0. Together with the direct t≥1 comparison this proves the global density bound.

Consequently every bounded nonnegative old-terminal profile with positive NN response has 0<D_b(R)/N_b(R)<3/2 for every R>0. At R=0 the ratio is 1/2 when the profile has b(0)>0 (otherwise both coefficients vanish). Positive outer integration preserves the bound whenever the denominator is nonzero. The smooth compact cap-shell example in the accompanying cap-shell construction proves 3/2 is sharp at every fixed R>0 and also for bounded nonnegative outer weights on a fixed compact interval; strict pointwise density prevents equality at any actual nonzero bump. This does not assert monotonicity of the density ratio or any individual named-label bound.

The attainable ratio set is exactly (0,3/2) even if profiles are restricted to smooth compactly supported even functions between zero and one that are flat one near zero, at any fixed R>0. A smooth compact monotone cap with width tending to zero gives ratio tending to zero by the narrow law; cap-shell profiles approach 3/2. Convex interpolation between any two such profiles preserves all these constraints and the ratio is continuous because its positive denominator is affine. The same range holds for any bounded nonnegative compactly supported outer weight W not zero almost everywhere. For a centered fixed-shape monotone cap at shrinking width L, write N_L=∫W(x)N(x/L)dx and similarly D_L. If ∫W(x)/x dx is finite, dominated convergence gives N_L/L→C_N∫W(x)/x dx>0 and D_L/L→0, since R N(R) is bounded and tends to C_N>0 while R D(R) is bounded and tends to zero. If the integral is infinite, Fatou gives N_L/L→infinity while D_L/L≤||W||∞∫_0^∞D(R)dR<infinity. The ratio tends to zero in both cases. The upper endpoint was established by the cap-shell construction for exactly this same class of outer weights, and convex interpolation gives every intermediate ratio.