# A different physical pin shape: lemniscatic middle-threshold family

Use a=1, c=b+2 with real b>1; the marked holomorphic point remains 0 and the variable topological displacement is h. This is not an overall scaling of (1,2,3), since the ratios change. The direct physical first-cut branch continued to the middle threshold h0=b² has CCW defect -2πi(R0+e R1+...), e=h−b², in the same increasing-v convention as the corrected old (1,2,3) note. All statements below concern these local matched log coefficients, not generic global h order or the entire finite-h amplitude.

**Finite-source result (normalized β=1).** At pins (1,2,4), R0 is positive, ≈0.1096652816441278. At pins (1,3,5), R0 is negative, ≈−0.04613303750732221. There exists at least one zero for b in (2.565221098970, 2.565221098971) by exact endpoint signs. R1<0 throughout this bracket. Thus even at a kinematic zero of R0 in the bracket, the physical middle-threshold monodromy germ does not disappear. We make no uniqueness claim for finite-source kinematic roots. The threshold at h=9 for (1,3,5) is the middle threshold of this family, not the h=9 upper threshold of (1,2,3).

## Direct chart and its physical branch

Start from the established v=1/U form with epsilon=h−a², theta in [0,1], V=(a+b)theta+(a+c)(1−theta), T=theta/(b−a)+(1−theta)/(c−a), Q=(v−a)²−h, kap=(a v+epsilon)(v−V)/Q. The increasing-v density is minus the corresponding positive-root line form, and the physical line runs from +∞ down to V. Put y=v−a−b, r=(c−b)(1−theta)/y, E=e/y. Then at the endpoint 0≤r≤1 and, exactly,
v−V=y(1−r), Q=y(2b+y−E),
v−epsilon T=y[1+(a+b)r/(c−a)−E/(b−a)+ e r/((b−a)(c−a))],
kap=[b(a+b)+a y+E y](1−r)/(2b+y−E).
In this family P0=1+r. This reduction is algebraic, preserving original source and branch directions. For h just below b² the square roots on v>V are positive; at e=0, theta<1 has a strict separation between v=V and both q+ and epsilon T, and q− is uniformly away. The sole endpoint collision along the direct contour is theta=1, v=a+b. Thus the same inner cut y=−Me and uniform analytic matching annulus as in the pinned proof apply: after extracting endpoint factors, a uniform nonempty (y,E) polydisc exists for any compact b interval in (1,∞); on the inner portion E=−1/z all possible new denominators (2b+...+1/z or P0+1/((b−a)z)+...) stay strictly positive for real e<0, with the same z-order integrable analytic expansions. This also covers b=2, where numerical equality b²=a c causes no extra collision on this direct contour. There is no use of a generic-order openness assumption.

Let C_b=[(b−1)^(3/2) sqrt(b+1) sqrt(2)(2b)^(3/2)]^−1. With the common factor C_b sqrt(1+r)/sqrt(r(1−r)) extracted, the reduced densities are
F=-[(b²−1+Ey)/(2b)](1−r)² A(1+(y−E)/(2b))^(−5/2) G_beta(K),
H=−A(1+(y−E)/(2b))^(−3/2) J_beta(K)/2,
A=sqrt(1−yr/2) sqrt(1+[-E/(b−1)+Ey r/((b−1)(b+1))]/(1+r)),
K=[b(1+b)+y+Ey](1−r)/(2b+y−E).
Here G_beta(K)=integral_0^1 exp(beta t K) dt, J_beta=G_beta+2K G_beta'. Original dy / dy/y densities are understood respectively. Integrated Taylor functional L_n=−[y^(n−1) E^n]F, M_n=−[y^n E^n]H, with common angular factor reinserted. The matching formula is
R0=4h0 L1+(8/3)h0² L2−(2/3)h0 M0,
R1=5L1+(40/3)h0 L2+8h0² L3−(2/3)M0−(2/3)h0 M1.
Thus K0=(b+1)(1−r)/2, not the old fixed b=2 value when b varies.

## Exact coefficients as elliptic moments

Let Y²=r(1−r²), I_j=integral_0^1 r^j dr/Y=½ B((2j+1)/4,1/2). If V_j is the multiplier of G_beta^(j)(K0) in the R0 angular integrand, then
R0/C_b = sum_(m>=0) beta^m/[m!(m+1)] integral_0^1 { (1+r) sum_(j<=min(m,3)) (m)_j V_j(r) K0^(m−j) } dr/Y.
This is an absolutely convergent exact expansion and a solvable source variation, with coefficients at rational b in the Q-span of I0,I1. V_j follows from the explicit finite jet above and the attached replay; in particular their denominators divide (1+r)², so the quantity in braces is a polynomial plus a constant multiple of 1/(1+r). Reduce this pole with integral dr/[(1+r)Y]=(I0+I1)/2, from d(Y/(1+r)); reduce polynomial moments using I_(j+2)=(2j+1)/(2j+3) I_j from d(r^j Y). Absolute convergence follows directly from uniform source exponent and derivative series with finite coefficient angular norm, so no rearranged divergent periods are used. No claim that the entire finite-beta value is a rational linear combination of just I0,I1.

At β=0 this reduces to explicit complete elliptic periods:
R0=(23I0−13I1)/(384√6) for b=2;
R0=(I0−3I1/2)/(48√6) for b=3.
Both are positive since I1/I0<1/2 from the symmetric arcsine weight further biased by decreasing (1+r)^−1/2. The two exact Hermite subtractions d(A Y) have A=(30r³−207r²+220r+233)/(48(1+r)) and A=(5r³−21r²+18r+20)/(2(1+r)), respectively. In all cases the observable is the normalized β→0 source limit, not an amplitude with an omitted external overall source factor.

## β=1 rational bounds and surviving derivative on a kinematic root

For output normalization write μ_n=R_n/[π C_b sqrt(3/2)]. The exact replay integrates each polynomial times (1+w)^(1/2−d), w=(2r−1)/3, against normalized arcsine dr/(π sqrt(r(1−r))). It uses binomial cut N=48, source cut M=32, and K0≤2 for b∈[2,3]. As (1+r)^d V_j is polynomial with d≤3 for n≤1, each tail is bounded by the coefficient l1 norm times the standard geometric tails: binomial coefficients at most (m+1)^2, |w|≤1/3 with eventual ratio<1/2, and source tail at most 2^(M+1)/(M+1)!/(1−2/(M+2)). Finite source sum < exp(2)<8, and the binomial absolute sum <8. The exact sign computations give μ0≈+0.5585206930952906 at b=2 and μ0≈−1.4097217841537548 at b=3; C_b makes the prefactors π/16 and π/96 respectively. Independent Cauchy coefficient quadrature using the exact unexpanded direct-v form checks both signs and values.

The rational endpoints b_L=2.565221098970 and b_R=2.565221098971 have normalized R0 strict opposite signs, respectively about +1.2688e−12, −7.2640e−13, with exact interval radii less than 2.4e−17. At b_L the same rational replay gives μ1<-1/10 (actual ≈−0.5664130840456939). To bound it on the whole interval, use the complex b disk centered at b_L of radius 1/4, |y|=|E|=1/4, and real r∈[0,1]. There 2≤|b|≤3, |b−1|≥1, |b+1|≥3; |K|<4, each square root in A has magnitude <2, the powers of (1+(y−E)/(2b)) have magnitude <2, and |(b²−1+Ey)/(2b)|<3. Therefore |G|<81, |J|<729, |F|<2000, |H|<3000 after factoring angular weight. Cauchy rectangle bounds give |L1|≤8000, |L2|≤128000, |L3|≤2048000, |M0|≤3000, |M1|≤48000 before that weight. The residual normalized arcsine factor sqrt[(1+r)/(3/2)]<2. Using |h0|≤9 shows |μ1|<3·10^9 in the disk. The derivative on the radius-1/8 inner disk is bounded by 8·3·10^9, so the variation over our 10^-12 real bracket is less than 0.024. Hence μ1 remains strictly negative through the bracket. The independently sampled physical Cauchy check near b_L agrees with the exact R1≈−0.03586532813273128; numerical cancellation is visible for the tiny R0, whose sign uses only the rational bound. At any zero of R0 in the bracket, the threshold defect is a simple zero as a function of h, not an identically zero germ.

Replays: h_middle_lemniscatic_pin_exact.py with CLI argument b=2, 3, 2.565221098970 or 2.565221098971; h_middle_lemniscatic_pin_cauchy.py independent unexpanded contour check. Both pass. No publication or user message by this lane.

## Exact β=0 kinematic variation for every b>1

The normalized source-zero result is in fact closed across the whole lemniscatic shape family:
R0/C_b = −(b^4−8b^3−28b²+8b+75) I0/[144(b−1)] −(b^4+2b³+10b²−22b−15) I1/[48(b−1)].
The separate symbolic script h_middle_lemniscatic_pin_beta0_general.py forms V0 in Q(r,b), then checks the complete exact differential decomposition with the polynomial numerator of A over 144(b−1)(1+r). There are exactly two positive-shape crossings b>1 at β=0, both simple, and they solve an explicit quartic. Put z=b−1 and t=I1/I0, 0<t<1/2. Up to the strictly positive factor C_b I0/[144(b−1)] the quartic is
−(1+3t)z^4+(4−18t)z³+(46−66t)z²+(68−24t)z−48+72t.
Its coefficients in ascending order have signs −,+,+,arbitrary,−, hence exactly two changes. It is negative for z approaching 0 from above and at infinity, but positive at b=2 and b=3 by the displayed exact values. Descartes with this strict sign test proves exactly two simple roots, one in b∈(1,2) and one in b∈(3,∞). This is only about the β=0 log coefficient R0, not the whole monodromy or the finite-source kinematic root count.
