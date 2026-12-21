# Positive beta-weighted Bloch–Wigner moments: exact lower-weight subtraction and errors

Use the verified graphical representation ζ(5)=(2/5)∫_ℂ D(z)^2 |z|^(−2)d²z/π, with D the real Bloch–Wigner dilogarithm. Define x=min(|z|²,|z|^(−2)) and for integers A,B≥0 put
P_(A,B)=(2/5)∫_ℂ D(z)^2 |z|^(−2) x^A(1−x)^B d²z/π.
This is a genuinely positive absolutely convergent integral (for every finite A,B the integrand is nonnegative and positive on a suitable open set). Its justification uses the exact Fourier expansion and inversion from the earlier positivity witness; it is not a numerical fit.

## Exact closed finite formula
Angular Parseval, inversion, and x=r² on the unit disk give
P_(A,B)=(2/5) Σ_(n≥1) ∫₀¹ x^(n+A−1)(1−x)^B [1/n²−log(x)/(2n)]² dx.
Expand the finite polynomial (1−x)^B. For s≥0 the shift term is
H(s)=Σ_(n≥1) [1/(n⁴(n+s))+1/(n³(n+s)²)+1/(2n²(n+s)³)],
and P_(A,B)=(2/5) Σ_(j=0)^B (−1)^j binom(B,j) H(A+j). These manipulations are valid by Tonelli before finite expansion, and each shifted series separately converges after expansion. H(0)=(5/2) ζ(5). For any integer s≥1 the rational summand is exactly
1/(s n⁴) − 1/(2s³ n²) + 1/(2s²(n+s)³) + [1/n−1/(n+s)]/(2s⁴),
by elementary partial fractions. Therefore, using h_s^(r)=Σ_(k=1)^s k^(−r),
H(s)=ζ(4)/s+ζ(3)/(2s²)−ζ(2)/(2s³)+h_s^(1)/(2s⁴)−h_s^(3)/(2s²).
This supplies the exact finite lower-weight subtraction when A=0:
P_(0,B)=ζ(5)+(2/5) Σ_(s=1)^B (−1)^s binom(B,s) H(s).
At B=1 this yields the strict exact inequality ζ(5)>(2ζ(4)+ζ(3)−ζ(2))/5. For A≥1 every shifted index is positive, so the moment has no formal ζ(5) channel at all, just 1,ζ(2),ζ(3),ζ(4). E.g. P_(M,M)≤4^(−M) ζ(5) by the positive integrand, giving an exponentially small family but with no ζ(5) coefficient when M≥1.

Let L_B=lcm(1,...,B) (L₀=1). In the A=0 formula, the rational coefficients of the lower zeta values and the rational constant have denominators dividing 5 L_B^5: each s inverse power uses a corresponding power of L_B, and h_s^(r) uses L_B^r. The factor 2/5 cancels the 2 in the partial-fraction formula; no denominator bound relies on numerical estimates. This is a sufficient clearing denominator, not a minimal denominator computation.

## Exact rational enclosures and rate for A=0
Define
Ξ_(a,B)=Beta(a,B+1)[1+h+(h²+h₂)/4],
h=h_(a+B)^(1)−h_(a−1)^(1), h₂=h_(a+B)^(2)−h_(a−1)^(2).
For positive integer a this is a rational number. It exactly equals ∫₀¹ x^(a−1)(1−x)^B (1−½ log x)² dx by first and second differentiation of the elementary beta function in a, then evaluating at the integer. The n=1 Fourier term alone gives Ξ_(1,B). For 0<x<1, the n≥2 tail of the integrand after removing (1−x)^B is bounded by x(1−½ log x)² Σ_(n≥2) n^(−2) < x(1−½ log x)². This follows from x^(n−1)≤x and 1/n²−log x/(2n)≤(1−½ log x)/n. Hence for every B≥0,
(2/5)Ξ_(1,B) < P_(0,B) < (2/5)[Ξ_(1,B)+Ξ_(2,B)].
These are explicit rational bounds for the positive linear form; replacing P_(0,B) by the above exact expression gives corresponding exact bounds on ζ(5) after subtracting the known lower-weight terms. In particular Ξ_(1,B)=[1+h_(B+1)^(1)+((h_(B+1)^(1))²+h_(B+1)^(2))/4]/(B+1), while Ξ_(2,B)=O(log²(B+2)/(B+1)²). Thus P_(0,B)∼log²B/(10B), with an explicit rational second-term enclosure rather than only an asymptotic error.

## Concrete arithmetic obstacles, not an irrationality statement
The low-order positive weights normalized at x=0 retain the ζ(5) channel but do not remove lower-weight channels. For any polynomial W with W(0)=1 and 0≤W≤1 on [0,1], its analogous ζ(4) coefficient is (2/5)∫₀¹(W(x)−1)dx/x, strictly negative unless W=1. Thus simple positive suppressing polynomial weights cannot isolate ζ(5) without an external lower-weight subtraction or changing the class. For the beta family the sufficient denominator-clearing scale L_B^5 does not make the positive remainder small: even L_B≥B, together with the explicit lower bound, gives L_B^5 P_(0,B)→∞. This does not prove a lower bound for every possible reduced common denominator, and the surviving ζ(2),ζ(3),ζ(4) terms would remain an obstacle to a rational approximation to ζ(5) even before denominator growth. The balanced exponentially small moments avoid that particular rate but lose the ζ(5) coefficient altogether. No irrationality proof, conjectured status change, or optimality outside this weight family is claimed.
