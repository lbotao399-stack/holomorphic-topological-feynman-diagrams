# Effective native physical regional fences for every integer j>=64

For every integer j>=64, the actual native Gaussian mode has:
- strictly positive density on 0<X<1;
- strictly positive radial derivative d_X(X rho_j(X)) on 0<X<=1/j;
- strictly negative d_(log X)^2 log(X rho_j(X)) on 1/j<=X<1;
- the true positive native deficit.

The first and fourth statements are the exact independent all-order results. This note proves the remaining physical signs with an explicit threshold 64, replacing the prior existence-only left bridge. The established integrating-factor plus confluent TP3 pin proof then gives an ordinary unique peak with strict opposite slopes for every actual Gaussian-smoothed mode j>=64. The exact finite individual certificates for j=1 through 64 cover the remaining nonzero modes: together, the certificates and this theorem prove the one-peak statement for every individual nonzero mode. No statement about arbitrary positive mixtures is made.

## 1. A sharper moment bound for small kappa

Use the verified exact positive Laplace representation with v=log kappa, kappa=X/(2-X), N=2j+3:
  g_j(X)=C_j(1+kappa)^2 (a0 L_4+a1 L_3+a2 L_2),
  a0=(1-kappa)(1-kappa^2)(2N kappa+1),
  a1=(1-kappa) P, P=2+(2N+1)kappa+4N kappa^2,
  a2=2N kappa^2,
  L_m(kappa)=int_0^infty u^(m-1) exp(-kappa u) K_j(u) du/Gamma(m).
K_j is the positive decreasing and log-concave Laplace convolution kernel. The separate sharper-Laplace proof shows d_v^2 log L_m<=0 for m=2,3,4, and that d_v log L_m=-kappa E_(m,kappa)u. Since exp(-kappa u) is decreasing, the monotone likelihood comparison gives E_(m,kappa)u<=E_(m,0)u. All zero-tilt moments exist by the same Gaussian mixture:
  K_j(u)=1/[2 sqrt(pi) Gamma(j+1)] int_0^infty
     a^(j-1/2) exp(-a-u^2/(4a)) da .
Integrate u powers first (nonnegative Fubini) to obtain
  E_(m,0)u =
   2 Gamma((m+1)/2)/Gamma(m/2)
     * Gamma(j+1+m/2)/Gamma(j+(m+1)/2)
   <= 2 sqrt(2(j+5/2)) <= 3 sqrt(j)  for j>=64.
Here Gamma(b+1/2)/Gamma(b) is the expectation of sqrt(U) under unit-rate Gamma(b), bounded by sqrt(b) by Jensen. The same integrals give the exact ratio
  L_2(0)/L_4(0) = 3/[2(j+3/2)].

## 2. Curvature across 1<=z=jX<=12

In this range kappa=z/(2j-z), with j>=64. Since sqrt(j)/(2j-12) decreases in j, the small-kappa moment estimate gives
  kappa E_(m,kappa)u <= 6z/29.
Also 2kappa/(1-kappa)=z/(j-z)<=z/52. Thus all component slopes d_v log(a_i L_(4-i)) are >=-23z/100: the negative slope from the a0 endpoint factors is bounded by 2kappa/(1-kappa) (use 2kappa^2/(1-kappa^2)<=kappa/(1-kappa)), and the a1 endpoint factor costs less. The degree-two term a2 alone has slope two.

For the first two components the upper slopes are <=1+9z/500. For a0 this is clear from its positive degree-one polynomial and the nonpositive Laplace slope. For a1 let r2 be the normalized weight of its degree-two monomial in P. Then r2<=2kappa<=z/58, and the mean monomial exponent is <=1+r2. The smaller endpoint factor and nonpositive Laplace slope cannot increase it. Its exponent variance is <=1/4+2r2: for exponent E in {0,1,2}, E[E^2]=E[E]+2r2 and E[E]-(E[E])^2<=1/4. Hence each component log curvature is <=1/4+z/29 (a2 has nonpositive curvature). In particular within the normalized first-two-component submixture the slope range has width <=1+z/4.

The exceptional third-component weight omega2 has the strict bound
  omega2 <= a2 L_2/(a0 L_4) < 3z/1000.
Indeed a2/a0 <=kappa/[(1-kappa)(1-kappa^2)] < z/100 using kappa<=z/116 and kappa<=3/29. Jensen for the monotone exponential tilt gives
  L_4(kappa)/L_4(0) >= exp(-kappa E_(4,0)u) >= exp(-6z/29);
  L_2(kappa) <= L_2(0).
Therefore L_2(kappa)/L_4(kappa)<(3/131)e^(72/29)<3/10. For the last inequality, e^(72/29)<e^(5/2)<13 (e<11/4 and (11/4)^5<169).

For a positive sum, its log curvature is the component mean curvature plus the variance of slopes. Decompose this variance by the first-two versus exceptional third split. The former contributes at most (1+z/4)^2/4. The between-split contribution is at most 25 omega2 <3z/40: all slopes lie between -23z/100 and 2 and this total width is <5 for z<=12. Then include the prefactor (1+kappa)^2, whose log curvature is <=2kappa<=z/58, and whose inclusion bounds the total upper log slope d_v log g_j by 3. In the physical coordinate u0=log X, the exact weighted chain rule is
  (1-X)^2 d_u0^2 log g_j =
    (1-kappa)^2 d_v^2 log g_j +
    [kappa(1-kappa)^2/(1+kappa)] d_v log g_j.
With 3kappa<=3z/116, all the preceding positive upper bounds combine to
  (1-X)^2 d_u0^2 log g_j
    <= 1/2 + (7/25) z + z^2/64 < z     for 1<=z<=12.
In the last comparison divide by z and use 1/(2z)<=1/2, z/64<=12/64, and 1/2+7/25+12/64<1.

The exact factor (1-X)^(j+2) in rho_j contributes -(j+2)X to the weighted curvature of log(X rho_j). This is <=-z, so the physical curvature is strictly negative for 1<=jX<=12. On jX>=12 the previously proved uniform bound (1-X)^2 d_u0^2 log g_j<=21/2 <12<=jX already suffices. Thus the whole above-cut interval is covered without an asymptotic gap.

## 3. Radial derivative for 0<z=jX<=1

Here kappa<=z/(2j-1) and kappa>=z/(2j). The derivative losses from either endpoint coefficient factors and the Laplace tilt are at most
  2kappa/(1-kappa)+3 kappa sqrt(j)
    <= z(1/63+24/127) < (21/100)z.
For a0, the positive factor 2N kappa+1 has log slope >=2z/(1+2z)>=(2/3)z. For a1, the positive polynomial P has log slope at least (2N kappa)/P. Its numerator is >=2z, while
  P <= 2+263/127+524/16129 <21/5,
using j>=64 and z<=1. Both upper-bound rational functions attain their maximum at j=64 when substituting kappa<=1/(2j-1) (this follows directly from monotonicity of (4j+7)/(2j-1) and (8j+12)/(2j-1)^2). Thus the a1 positive contribution has slope >=(10/21)z. The a2 slope is 2. After losses every full component slope is at least z/4, and the prefactor contributes nonnegative slope, giving d_v log g_j>=z/4. With d_(log X) v=1+kappa>=1,
  d_(log X) log(X rho_j)
   = 1-(j+2)X/(1-X)+(1+kappa)d_v log g_j
   >= 1-(22/21)z+z/4 >0
on 0<z<=1. At X=0 the right derivative of X rho_j equals rho_j(0)>0 from the exact positive Bernstein row.

## 4. Physical transfer and scope

For y=-log X the positive profile m(y)=X rho_j(X) has negative logarithmic curvature up to y=log j by Section 2, and m'(y)<0 afterwards by Section 3. It starts with a positive leading term of order j+2 at y=0 and decays at infinity. Together with delta_j>0 this is exactly the established integrating-factor criterion for m/(delta_j+F) to have a single maximum and each positive submaximal level to have two switches. The established physical confluent TP3 Gaussian pin convolution then gives one ordinary maximum and strict slopes for the actual smoothed ratio, not just the native input. The finite j=1..63 certificates, if taken together with this effective analytic theorem, close every individual nonzero mode. None of these steps transfers unimodality to a mixture.

## Exact arithmetic audit of the bounds and the transfer endpoints

No decimal thresholds are used. The relevant rational comparisons can be checked directly:
- In the middle scaled interval, 6/29+1/52=341/1508<23/100, and 1/58<9/500, so the first-two slope width is bounded by 1+(31/125)z<1+z/4. The bound on their mean monomial exponent is only an upper bound; the endpoint and Laplace slopes there are nonpositive. Their curvature bound follows from Var(E)=E[E]-E[E]^2+2 Pr(E=2)<=1/4+2 Pr(E=2), and Pr(E=2)<=2kappa<=z/58.
- For the exceptional weight, kappa<=3/29 and 116(1-3/29)(1-9/841)=86528/841>100. Also 72/29<5/2 and (11/4)^5=161051/1024<169, so e^(72/29)<13 by e<11/4 (for instance bound the exponential series after 1/2! by the geometric ratio 1/4). Therefore L_2/L_4<=3 e^(72/29)/131<39/131<3/10. The weight is consequently <3z/1000. Its between-split slope range is <5 since 2+(23/100)*12<5.
- The linear coefficient before rounding in the curvature estimate is 1/29+1/8+3/40+1/58+3/116=1/5+9/116<7/25. Dividing the rounded upper bound by z on 1<=z<=12 gives at most 1/2+7/25+3/16=387/400<1. The prefactor log slope used in the coordinate change is 2kappa/(1+kappa)<=1 and its log curvature is 2kappa/(1+kappa)^2<=2kappa<=z/58. Thus neither prefactor term was dropped.
- In the radial interval, 24/127+1/63=1639/8001<21/100. The a1 denominator bound 2+263/127+524/16129=66183/16129 is less than 21/5, since 5*66183<21*16129. Thus 10/21-21/100>1/4. The final radial bound is 1-(67/84)z>=17/84>0. At X=1/j both strict radial and strict curvature bounds are valid. At X=12/j the local and global curvature estimates overlap. The whole open physical support is therefore covered by the intended two regional fences.

The zero-tilt moment comparison uses the exponent of a in the actual Gaussian mixture: integrating u^(m-1) gives 2^(m-1) a^(m/2) Gamma(m/2), hence the remaining gamma argument j+(m+1)/2. For both Gamma ratios, sqrt is concave and the argument shift is exactly +1/2, yielding the stated bound without any assumption on a positive Dirichlet representation. The zero-tilt comparison for E_(m,kappa) then follows by the same covariance identity as the earlier Gamma domination, now with exp(-kappa u) as the decreasing weight relative to the finite zero-tilt measure.

Finally delta_j>0 ensures Q=m/(delta_j+F) is positive at every y>0, tends to zero at both endpoints, and is well-defined at the origin. At the common cutoff y=log j the strict radial inequality means h<0, so h-Q<0, whereas near y=0 h-Q>0 by the exact leading exponent. The strictly decreasing integrating-factor quantity on the early interval therefore has exactly one downward crossing, with no possibility of a tangential return. The late h<0 prevents any subsequent crossing. After Gaussian smoothing, the same confluent TP3 signed-level argument forbids a stationary point at any positive nonmaximal level (a double root there plus the crossing on the other side would make three zero conditions), as well as a degenerate maximum. This supplies the ordinary peak and strict two slopes, not merely weak unimodality.

Independent exact rational replay verified the middle and radial constants, the explicit finite-case coverage, and both closed region overlaps. The finite case archive ends with [the direct Catalan certificate for modes 49–64](../ht-dn-modes49-64-catalan/ACTUAL_PEAKS.md).
