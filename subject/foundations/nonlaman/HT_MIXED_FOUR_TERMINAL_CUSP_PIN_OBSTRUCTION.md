# Exact mixed source/pin derivatives and drift of the cusp source zero

Fix a=1,b=2 and let c→∞ with middle physical threshold h0=4. This is the actual direct first-cut contour of [the large-c cusp note](HT_MIXED_FOUR_TERMINAL_MIDDLE_ELLIPTIC_J_AND_CUSP.md), one active normalized source. Let R0(c,β) denote its increasing-v matched logarithmic coefficient of the CCW defect convention -2πiR0. Let τ=1/c and ξ=3β/2; use the explicit dimensionless coefficient
H(τ,ξ) = (8c/π) R0(c,2ξ/3).
The normalization has an analytic extension to τ=0 as established from the fixed rectangular angular matching chart, for ξ in any compact set. The purpose is to measure actual pin drift of the matched source function, not just an elliptic j-degeneration.

## Explicit phase-distribution variation

Use x=1−r, P0=1+3r/(c−1), and the exact finite-c V_j(r,τ) from the middle-threshold rectangle. In normalized arcsine expectation and t∈[0,1],
H(τ,ξ)=E_arc∫₀¹ exp(ξxt) Σ_(j=0)^3 W_j(τ,x) (2ξt/3)^j dt,
W_j(τ,x)= V_j(r,τ) sqrt(P0)/sqrt((1−τ)(1−2τ)).
Here the factor 8 removed precisely the original b=2 scale (2b)^(3/2)=8. To view this as a phase measure as in the source-data equivalence note, each W_j(τ,x)(2t/3)^j arcsine(dx)dt is pushed to u=xt, then differentiated j times in u with sign (−1)^j. Both the source phase u and integration domain remain unchanged under τ variation; only the weights change. No differentiation through a varying endpoint or a discarded boundary term is required.

The exact weights at τ=0, in j order, are
W0=(407x²−128)/96; W1=x(167x²−128)/32;
W2=−15x⁴/32; W3=−9x⁵/32.
Their respective τ-derivatives at zero are
−(1263x³−1670x²−128x+256)/64;
3x(9x³+158x²+128x−256)/64;
9x⁴(29x−34)/64; 27x⁵(x−2)/64.
The derivative includes (3/2)(1+r)V_j from derivative of sqrt(P0)/sqrt((1−τ)(1−2τ)), not just V_j's rectangular derivative. Exact arcsine E[x^m]=binom(2m,m)/4^m and ∫t^m=1/(m+1) give the derivative triples at (τ,ξ)=(0,0):
(H,H_ξ,H_ξξ)=(197/768,211/1024,1835/12288),
∂_τ(H,H_ξ,H_ξξ)=(633/1024,5145/16384,7735/49152).
Thus the derivative under τ of relative source slope H_ξ/H is −1767573/2483776 even though H_ξ itself increases; the curvature invariant H H_ξξ/H_ξ² has τ derivative +253678345/676363032. These are exact actual-period pin variations with fixed source phase convention. The rectangular construction, weights and all moment identities are independently replayed in h_middle_large_c_actual_mixed_derivatives.py.

## Unique cusp positive source zero; local actual pin drift

For the cusp function H(0,ξ), let g_m be the Taylor coefficient. Direct integration of the four weights gives
g_m = [binom(2m,m)/4^m] p(m) / [384(m+1)²(m+2)m!],
p(m)=−32m⁵−48m⁴+336m³+760m²+686m+197.
The polynomial is positive at integers m=0,1,2,3, and strictly negative at all m≥4 since p(z+4)=−32z⁵−688z⁴−5552z³−20296z²−30354z−8451. Consequently H(0,ξ)/ξ³ is strictly decreasing from +∞ to −∞ on positive ξ, so the unique positive root is simple. Exact rational summation isolates it in
(3649063442549/1099511627776, 1824531721275/549755813888),
approximately (3.3188038674315976, 3.318803867432507). This is ξ, not β; β=2ξ/3.

The same interval replay gives H_τ(0,ξ*)∈(−2.24,−2.23), H_ξ(0,ξ*)∈(−3.03,−3.02), and
−0.741 < ξ'(0)=−H_τ/H_ξ < −0.739.
Thus the analytic implicit-function theorem gives a unique local branch of actual matched-coefficient zeros near this cusp root for all sufficiently small positive τ; its dimensionless source decreases as c is brought in from infinity. This asserts local simplicity/uniqueness in a neighborhood of the cusp root only. It does not exclude additional finite-c zeros far from that neighborhood, give a practical c threshold, or imply that a monodromy germ vanishes where its zeroth h-jet vanishes.

The exact finite sums and rigorous tails are in h_middle_large_c_cusp_zero_drift.py. At ξ≤4 and m>N=64 we use |g_m|≤6(m+1)²/m!, and |[ξ^m]H_τ|≤200(m+1)²/m! by the sum of weight coefficient magnitudes; differentiated g uses at most one extra m. The ratio of the positive majorant terms is <1/2 beyond the cutoff, so twice its first term bounds each tail, and every finite term is enclosed by exact rational evaluation at the interval endpoints with the coefficient sign. Both scripts exit zero. No numerical fitting or unsupported scope extension.


# Actual cusp source period: two tails and pin derivative

In the fixed a=1, b=2 chart defined above, write H(τ,ξ)=(8c/π)R0(c,2ξ/3), τ=1/c. All statements below are at τ=0 or for the actual derivative ∂τ there. They are not uniform in positive τ, nor a statement about zeros of the full h-monodromy germ.

As s→+∞,
H(0,−s) = 27/(64s) − 4/(3√π s^(3/2)) + O(s^(−5/2)),
∂τH(0,−s) = 397/(512s) + O(s^(−3/2)),
H(0,+s) ∼ −e^s s^(3/2)/(12√π),
∂τH(0,+s) ∼ −e^s s^(3/2)/(8√π).
Thus the pin derivative eventually has opposite signs on the two phase tails. The relative pin sensitivity tends to 397/216 on the negative tail and 3/2 on the positive tail: it cannot be written as a single amplitude renormalization. Even if one allows an infinitesimal affine source change together with an amplitude scalar, the pin derivative cannot be removed, as shown below.

## Replay by one-dimensional endpoint asymptotics

Use normalized arcsine E in x∈[0,1] as in the earlier cusp note. For either H or ∂τH at zero, divide the jth documented weight by x^j, obtaining a polynomial B_j(x). At ξ=−s set v=sxt; the exact integrand is
s^−1 E[x^−1 ∫₀^(sx) exp(−v) Σ_j B_j(x)(−2v/3)^j dv].
This is valid at x>0 and the original x=0 limit is taken before integration. For H the integrand polynomial in v is
(−4/3+8v/3)+x²(407/96−167v/48−5v²/24+v³/12).
The integrated constant-in-x part is (4/3)f(sx), with f(y)=1−(1+2y)e^−y and f'(y)=(2y−1)e^−y. Integration by parts of E[f(sx)/x], using (sqrt[(1−x)/x])'=−1/(2x sqrt(x(1−x))), is exact: boundaries vanish because f(y)=O(y) and the square root vanishes at 1. Its contribution to H is
8/(3π√s) ∫₀^s v^(−1/2) (1−v/s)^(1/2)(2v−1)e^−v dv.
The constant term of sqrt(1−v/s) gives zero after extending the integral to infinity, by 2Γ(3/2)−Γ(1/2)=0. Its linear term gives −4/(3√π s^(3/2)), from 2Γ(5/2)−Γ(3/2)=√π. The quadratic error is O(s^−5/2) by splitting at s/2, bounding the square-root remainder on the lower part and using exponential tails on the upper part. This cancellation is why naive counting from the lower phase endpoint gives the wrong rate.

Every x^k part with k≥1 saturates to s^−1 E[x^(k−1)] times its v-polynomial exponential moment, with O(s^(−k−1/2)) error. Indeed the missing v-tail is exponential times a fixed polynomial in sx; split at x=1/2 and substitute y=sx in the lower range. For H the x² moment is 407/96−167/48−10/24+6/12=27/32, multiplied by E[x]=1/2. For ∂τH the four moments by x degree 0,1,2,3 are 0,−2,1178/64,−1097/64. Its x⁰ part is three times the canceled constant-in-x part above. The remaining total is −2+(1178/64)/2−(1097/64)(3/8)=397/512.

At ξ=+s use x=1−u/s, t=1−v/s. Outside a fixed corner x,t≥1/2 the exponential is smaller. In the corner x t = 1−(u+v)/s+uv/s² and 1−xt≥[(1−x)+(1−t)]/2. Dominated convergence yields e^s s^(j−3/2) W_j(0,1)(2/3)^j/√π for each j with nonzero endpoint coefficient. Only j=3 contributes at leading order. Its two endpoint weights are −9/32 and −27/64.

## Affine obstruction to universal pin renormalization

Suppose ∂τH(0,ξ) were a H(0,ξ)+(b ξ+d)H_ξ(0,ξ) for real constants a,b,d. At the positive tail H_ξ/H→1 (differentiate under the same corner integral; the extra xt tends to 1, and polynomial derivatives lower the power), and the relative pin sensitivity is bounded there. Hence b=0. At the negative tail H_ξ/H→0: differentiate the exact formulas above, whose dominated-convergence expansions may be differentiated after rewriting the constant term with fixed x and the saturated x² part as a constant/s minus an exponentially truncated integral; the result is H_ξ(0,−s)=27/(64s²)+O(s^−5/2). Thus a=397/216. But d is fixed by ξ=0 to (633/1024−a·197/768)/(211/1024); this quotient is strictly positive (633/1024> (397/216)(197/768)). At the positive tail the relation instead requires d=3/2−a<0. Contradiction. No choice of affine phase shift/scaling and amplitude scalar eliminates the first-order pin derivative, even while allowing the reference phase origin to move.

Numerical checksum only (not used in proof): angular midpoint quadrature with 16384 nodes and exact integer-order incomplete-gamma formulas in t, at s=8192, gives sH=0.4135640829178306, s∂τH=0.7753879618770674, and √s(sH−27/64)=−0.7522183458151815, compared with exact asymptotic targets 27/64, 397/512, and −4/(3√π). The incomplete gamma polynomial is Γ(j+1, z)=j! exp(−z) Σ_(m=0)^j z^m/m!, with the small-z lower integral evaluated directly from its exponential series.

For a direct derivative bound used in the affine obstruction: before changing to v, differentiate 8/(3π) ∫₀¹ sqrt((1−x)/x)(2sx−1)e^(−sx) dx in s. The v-substitution now gives a prefactor s^−3/2 and leading moment ∫₀^∞ v^(1/2)(3−2v)e^−v dv=0; its contribution is O(s^−5/2). The differentiated truncation error of the x² part is O(s^−7/2), by the same split and one extra factor x from differentiating the t-upper-limit integral. This establishes the quoted H_ξ estimate without differentiating an unspecified big-O term.

## Stronger polynomial obstruction (also allows an exponential normalization)

In fact there are no polynomials P and Q with complex coefficients satisfying ∂τH(0,ξ) = P(ξ) H(0,ξ) + Q(ξ) H_ξ(0,ξ) for all ξ. This encompasses a polynomial first-order change of the source itself and multiplication by exp(τ P(ξ)); in particular it covers an infinitesimal projective or Möbius change (Q quadratic) even together with a source-dependent exponential normalization (P linear).

Proof: divide by H on its two zero-free real tails. The left-hand quotient is bounded at both tails; H_ξ/H→1 at +∞, whereas H_ξ/H=−1/ξ+O(|ξ|^−3/2) at −∞. If either polynomial has positive degree, boundedness at +∞ forces both to have the same positive degree m and opposite leading coefficients: a larger-degree summand cannot cancel. But at −∞, Q H_ξ/H then grows at most as |ξ|^(m−1), leaving the nonzero degree-m term of P uncanceled. Thus P,Q must both be constant. The earlier exact three-point/tail contradiction then applies unchanged (the constants are forced real by the given ratios, so working over the complex numbers adds no loophole). A local analytic identity near any finite real phase would give the same polynomial identity by entire continuation, so this is also an obstruction for local germs, not just global transformations.

For finite projective maps, H(0,ξ) is a nonpolynomial entire function by its positive-tail growth, hence has an essential singularity at infinity. Composing it with any non-affine Möbius map creates a nonremovable essential singularity at its finite pole, which cannot be canceled by a nonzero polynomial/rational factor or a factor analytic and nonvanishing there. Thus a genuinely non-affine finite projective change cannot identify the cusp germ with any of the entire matched profiles with such a normalization: analytic continuation on the punctured plane would contradict the entire profile at the pole. This finite statement does not concern normalization factors with an essential singularity at exactly the Möbius pole, nor arbitrary analytic reparameterizations.

## Rational-coefficient strengthening

There is no identity ∂τH(0,ξ)=P(ξ)H(0,ξ)+Q(ξ)H_ξ(0,ξ) even with P,Q rational functions over C. Here is an algebraic and asymptotic certificate beyond the polynomial-tail argument.

Set s=−ξ and F(s)=E_arc exp(−sx). In the basis (1,F,F'), all three rows H, dH/ds, ∂τH have rational coefficients in s. To reconstruct them write M_n(s)=E_arc[x^n exp(−sx)]. Then M_0=F, M_1=−F', and integration by parts of x^(n+1/2)(1−x)^(1/2)e^(−sx) gives M_(n+2)=(1+(n+1)/s) M_(n+1)−(n+1/2) M_n/s. The x⁰ contribution to H is (8/3)[2s(M_1−M_2)−(M_0−M_1)], and the x⁰ contribution to ∂τH is three times that. For each remaining x^k v^j coefficient w, use the exact row contribution
w j! [E_arc x^(k−1) − Σ_(m=0)^j s^m M_(k−1+m)/m!]/s.
The coefficients w for H at k=2 are (407/96,−167/48,−5/24,1/12). For ∂τH at k=1,2,3 they are respectively (2,−4), (1670,−316,−136,16)/64, and (−1263,−18,116,−8)/64. Differentiate H's row using M_n' = −M_(n+1). At s=1 the three rows in the stated order are
(648,−1904,−3088)/1536,
(−648,3768,7872)/1536,
(1191,−4428,−9192)/1536.
Their determinant is −1188271/3145728. In particular, the rational matrix is generically invertible. Using H_ξ instead of dH/ds changes only the determinant sign.

To establish that this rational coefficient test is legitimate, (1,F,F') are linearly independent over C(s). If a rational relation has no F' term, it would make F rational (or be trivial); this is impossible by exponential growth at s→−∞. Otherwise the relation gives F'/F equal to a rational function plus a rational function divided by F. At s=−u, u→+∞, the second term is exponentially small and the exact symmetry F(−u)=e^u F(u) implies that the all-orders formal expansion of the logarithmic derivative of F(u) coincides with a rational Laurent series. But Watson expansion of the arcsine endpoint gives F(u)∼u^(−1/2)/√π times Σ_n (1/2)_n² u^(−n)/n!, where (1/2)_n is the rising factorial with (1/2)_0=1. This series is divergent (its successive coefficient ratio is (n+1/2)²/(n+1)→∞). A convergent Laurent expansion of the logarithmic derivative would yield a convergent series for √(πu)F(u): subtract −1/(2u), integrate the convergent series starting at u^−2, and exponentiate, uniquely recovering the normalized formal series. Contradiction. Endpoint expansion and its derivative follow directly by expanding (1−x)^−1/2 in the integrals with density x^−1/2 and x^1/2 respectively, bounding the tail with a split at x=1/2. Therefore the determinant genuinely rules out rational P,Q, not merely polynomial ones, even locally wherever the rational expression is defined.

