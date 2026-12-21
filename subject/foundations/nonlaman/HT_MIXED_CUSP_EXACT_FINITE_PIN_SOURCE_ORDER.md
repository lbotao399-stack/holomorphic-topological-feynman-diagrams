# The finite reciprocal-pin family generically has exact source order four

Fix the actual normalized middle matched source family H(τ,ξ) with a=1,b=2 used in the cusp analyses. Set s=−ξ and I=sH(τ,−s). The following first proves generic exact order four. The sharp all-finite-pin refinement below then identifies the only exceptional point. At τ=0 the independently established order is three. This is an exact geometric-rank proof for the source s at fixed pins, not an order claim in the h variable.

## The three finite-pin masters and the constant are truly independent

Let L=1+3τ(1−x)/(1−τ), P=x(1−x)L, Y=√P and
M_i(s)=∫₀¹ e^−sx x^i dx/Y, i=0,1,2.
For 0<τ<1/2 the three roots of P are distinct and the root x_*=1+(1−τ)/(3τ) of L is outside [0,1]. Suppose a rational linear relation among 1,M_0,M_1,M_2 existed. Clear its s denominators; invert the entire Fourier transforms of the compactly supported densities and of δ₀. Since multiplication by s in this Laplace convention is the distribution derivative, restriction to 0<x<1 gives an ordinary analytic identity of the shape
Σ_(n=0)^N ∂x^n[p_n(x)/Y]=0
where each p_n is a polynomial of degree at most two. Continue analytically through the complex plane away from the three branch roots (any path and germ suffice). If p_N is nonzero, it must vanish at all three branch roots: otherwise the n=N term gives a nonzero (x−a)^(-N−1/2) singular coefficient at a root a, while all n<N terms are strictly less singular there. No degree-two polynomial can vanish at three different points. Inductively all p_n vanish, and the dropped polynomial in s multiplying 1 must also be zero. Thus the three masters and the constant are rationally independent, without a conjectured minimal de Rham rank or a period numerical test.

## Nonzero fixed-pin cyclic rank of I' in those three masters

Define z_j(τ,x) as in the cusp tower note. The exact differentiating-upper-limit identity is
I'(s)=E_arc[e^−sx Σ_(j=0)^3 z_j(τ,x)(sx)^j].
After removing the common, s-independent normalization 1/(π√[(1−τ)(1−2τ)]), this is a numerator in C(τ,s)[x,L^-1] over Y. The exact integration-by-parts reduction for a numerator R is reduction modulo
T(q)=Pq'+(P'/2−sP)q.
The integral of e^−sx T(q)/Y is the boundary of e^−sx Yq, which vanishes for the q used here (polynomials and powers of L). The test q=L^-m, m≥1, removes its matching L-pole by the nonzero coefficient (1/2−m)L' x_*(1−x_*), and q=x^n removes polynomial degree n+3 by the term −sPq. Thus the exact reductions are rational in (τ,s), terminating in the three masters.

The replay extracts the actual rectangular V_j, applies ∂s−x twice to the numerator for I', and reduces at τ=1/4, s=1 (so L=2−x). The three rational rows for I',I'',I''' are
(−5/6,67/16,−43/16),
(35/16,−153/16,515/96),
(−545/96,2191/96,−2297/192).
The determinant is 104995/221184. Since the coefficient matrix prior to these specializations is rational, nonvanishing at this regular point proves its determinant at s=1 is a nonzero rational function of τ. Therefore for all sufficiently small positive τ (and all τ in the wider interval excluding finitely many coefficient zeros/poles), I',I'',I''' are independent and span the three masters. Together with exact functional independence above, this is a rank statement for actual integrals, not only reduced rows.

## The missing fourth direction is present in I itself

With the normalized arcsine functional including its standard 1/π, define
C(τ)=Fp E_arc[x^−1 Σ_(j=0)^3 j! z_j(τ,x)]
where Fp is the endpoint Hadamard finite part at x=0 (the constant term in the lower-cutoff expansion). The incomplete-gamma identity before source differentiation gives
I(s)=C(τ)−Fp E_arc[e^−sx x^−1 Σ_j j! z_j(τ,x) Σ_(m=0)^j (sx)^m/m!].
There is no arbitrary finite counterterm: the difference of the two originally truncated integrals has an ordinary limit, and their divergent half-power contributions cancel. The second finite-part integral is a linear combination of the same three masters after T reduction, now allowing an additional rational x pole at the endpoint. To remove x^-m use q=x^-m with coefficient (1/2−m)P'(0) nonzero. For these rational q the boundary primitive e^−sx Yq has a half-integer expansion at x=0, with no constant term, and vanishes at x=1; its finite-part boundary difference is zero. Thus the rank-three reduction is valid with this finite-part convention, without discarding a genuine boundary constant.

The function C is real-analytic in τ throughout (0,1/2) and extends analytically to τ=0: write its density as x^-3/2 times a jointly analytic function near x=0, subtract that function's boundary value using any fixed smooth local partition, then integrate the uniformly integrable remainder and add the explicit finite part of the subtracted term. Away from x=0 the weights are analytic in τ and endpoint x=1 has only a fixed integrable half-power. At τ=0, the summed v-moment polynomial Σ_j j! z_j(0,x)=4/3+(27/32)x². The finite part of E_arc x^-1 is zero, as its truncated integral is 2√[(1−ε)/ε]/π. Thus C(0)=27/64 is nonzero. In particular C(τ) remains nonzero for all sufficiently small positive τ and has only isolated zeros in the wider interval.

It follows that I is not in the rank-three span of I',I'',I''' at those τ: it has nonzero projection to the independent constant 1. Those four functions are therefore linearly independent over C(s), giving lower order four. The previous constructive order-four upper bound applies; multiplying or dividing by s leaves minimal order unchanged over C(s). The fourth direction and the independent three master directions have both been certified.


# Exact source order four at all finite pins except one simple order-three point

For the actual normalized matched source H(τ,−s) with a=1,b=2, on the full real interval 0<τ<1/2, the source order is **four except at exactly one reciprocal pin**, τ_c≈0.48305144041508, where it is **three**. This sharpens the earlier generic result, using two exact rational symbolic rank evaluations and an independently signed finite-part constant. The source variable is s; no order in h or all-pin theorem is implied.

At fixed τ set L=1+3τ(1−x)/(1−τ), Y²=x(1−x)L, and M_i=∫₀¹ x^i dx/Y. Our three masters with a factor e^−sx were already proved rationally independent, including from 1, by the three-branch Fourier argument. In the same unnormalized master convention, the determinants of the three actual I',I'',I''' rows evaluated at s=u (I=sH) for u=1,2 are
(2τ+1) p_u(τ) / [D_u τ⁴(τ−1)(2τ−1)³],
D_1=7962624, D_2=31850496,
p_1=7335920τ⁷−21265776τ⁶+16478024τ⁵−3281224τ⁴−1245853τ³+685049τ²−123711τ+9971,
p_2=88726384τ⁷−176565072τ⁶+125820568τ⁵−29717000τ⁴−7524749τ³+5692771τ²−1139238τ+76636.
Exact polynomial gcd(p_1,p_2)=1. Thus at every τ in the stated interval at least one evaluation has nonzero determinant, and the three derivatives generate the entire master block. Testing only one point would not be sufficient: p_1 and p_2 individually have 1 and 3 real roots in the interval.

It remains to classify the independent constant direction in I. In the incomplete-gamma representation its coefficient is C(τ)=Fp E_arc[x^−1 Σ_j j! z_j(τ,x)]. The same finite-part integration by parts at s=0 removes the poles at x=0 and L=0, then reduces polynomials to degree≤1. The exact result is
C(τ) = [(21−36τ−28τ²) M_0 +(32τ²+26τ−15) M_1] / [32π(τ−1)(2τ−1)√((1−τ)(1−2τ))].
The common denominator is positive. At τ=0 this agrees with C(0)=27/64. Put t=M_1/M_0, A=28τ²+36τ−21, B=32τ²+26τ−15. The sign is that of −A+Bt. The arcsine tilt g(x)=L^−1/2 is strictly increasing for τ>0, so 1/2<t<1. If B<0, use −A+Bt>−A+B=4τ²−10τ+6>0 in the interval. If B≥0 and τ≤τ_0=(√1177−23)/24, then −A+B/2=27/2−23τ−12τ²≥0 and −A+Bt>0 (including B=0 by its explicit value).

For τ≥τ_0>47/100, B>0 and define r=A/B, so C has sign of t−r. The logarithmic derivative ∂τlog g ranges over [−3/(2(1−τ)(1+2τ)),0] in x, with width ≤3/2 for 0≤τ≤1/2. Differentiating the normalized expectation t gives covariance between x and ∂τlog g, so by Cauchy–Schwarz and the range variance bound, |t'|≤3/8. On the other hand r'=(−424τ²+504τ+6)/B²>3/8 on [τ_0,1/2], since τ>.47 implies the numerator ≥−106+504·.47+6>136 and 0<B≤6. Hence t−r strictly decreases throughout. At τ_0 it is strictly positive. At the upper endpoint the ratio t is finite by continuity since L=4−3x there. The ordinary arcsine probability expectation E gives E g≥g(1/2)=√(2/5), whereas
E[(x−1/2)g]≤(g(1)−g(0)) E[(x−1/2)_+]=1/(4π).
Here E[(x−1/2)_+]=1/(2π) by elementary arcsine integration. Consequently t(1/2)≤1/2+√(5/2)/(4π)<2/3=r(1/2). This proves one simple zero and no others.

A completely rational check narrows τ_c to
(21244827022013/43980465111040, 424896540440263/879609302220800),
approximately (0.4830514404150790,0.4830514404150824). To reproduce it let q=3τ/(1+2τ)≤3/4. After canceling the common scale L(0)^−1/2, the arcsine moment series for M_0 has positive coefficients a_0=1, a_(n+1)=a_n q[(2n+1)/(2n+2)]², and M_1 has terms a_n(2n+1)/(2n+2). Sum through degree 200 and bound both tails by a_201/(1−q). Compare the resulting rational interval for t to rational r during bisection; no period approximation enters the proof.

Finally, if C≠0, I itself carries the independent constant and the three derivative rows already span the master directions, giving exact order four. At the unique C=0, I lies in the three-master span, and its derivatives still span that full span, giving exact order three. No other exceptional finite pin in this range remains.

The [symbolic gcd and interval replay](ht_mixed_four_terminal_cusp_unique_finite_pin_exception_replay.py) verifies the determinants, the finite-part coefficients and the exact brackets. Its cold replay passed independently.