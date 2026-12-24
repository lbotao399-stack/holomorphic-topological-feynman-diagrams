# Exact bridge density, shape monotonicity and finite-scale cusp derivative

This concerns only the **small-ratio cusp coefficient** of the competing DN pair in MIXED_EAR_DN_EQUAL_EXACT_CUSP_MASTER.md. It does not assert a sign at all physical ratios. Put x=|x0|>0 and draw independent θ uniform on [0,1], U~Beta(1/2,11/2), T~unit exponential, and Y with density e^(−y²)/√π. The random variable in the exact cusp master is
  Z=1−θ+sqrt[θ(1−θ)/(UT)]Y.
For a tanh marker let c_B(x)=E[sech²(x Z/B)]/40. We prove the exact finite-scale inequalities, uniform in all x,B>0:
  c_B′(x)>0,    c_B″(x)<0,    0<B c_B′(x)<c_B(x),    c_B′(x)<13/(1008 x).
Primes here are derivatives with respect to **B**, holding x fixed. There are no unknown time-gates in these bounds. The elasticity of the oriented physical cusp prefactor c_B(x)/x² in x is strictly between −3 and −2.

## Exact density from the Gaussian θ bridge

Condition on Q=UT. The density of Z conditional on Q and then averaged over θ is exactly
  f(z|Q)=sqrt(π Q) exp(Q) erfc(sqrt Q · (|z|+|z−1|)).
Indeed the Gaussian exponent satisfies
  [z−(1−θ)]²/[θ(1−θ)] = (z−1)²/θ + z²/(1−θ) − 1.
For A,B≥0 the required integral is
  ∫₀¹ exp(−A²/θ−B²/(1−θ)) dθ/√[θ(1−θ)]=π erfc(A+B).
For a direct proof, differentiate in A>0 and set u=√[(1−θ)/θ]. The derivative becomes −4A exp(−A²−B²)∫₀∞exp(−A²u²−B²/u²)du. Using y=Au−B/u in this last integral gives sqrtπ exp(−2AB)/(2A): the inverse derivative is [1+y/√(y²+4AB)]/(2A), whose odd part integrates out. B=0 follows directly or by continuity. Integrating the derivative from infinity proves the displayed identity, and continuity handles A=0.

The complementary error-function representation and the exact T integral now give the actual unconditional density as f_Z(z)=F(|z|+|z−1|), where
  F(s)=2∫_s^∞ E_U[ U/(1+(v²−1)U)^2 ] dv,   s≥1 .
Thus f_Z is exactly **flat on [0,1]** and strictly decreases away from that interval. Its flat value is F(1)=65/252 from the independent exact density-at-zero calculation in MIXED_EAR_DN_CUSP_TANH_SCALE_ASYMPTOTICS.md. Define its evenized density on the positive radius by g(r)=(f_Z(r)+f_Z(−r))/2. It is continuous, tends to zero, is strictly decreasing on r>0, and admits the positive Stieltjes measure ν=−dg. More explicitly, the density of this measure is
  2 E_U[U/(1+4r(r+1)U)^2] + 2·1_(r>1) E_U[U/(1+4r(r−1)U)^2].
There is no atom at r=1. Its total mass is g(0)=65/252.

## Strict derivative inequalities and broader admissible markers

Integration by parts gives the positive mixture identity
  c_B(x)=B/(20x) ∫₀∞ tanh(xr/B) ν(dr).
With y=xr/B,
  c_B′=(1/(20x))∫[tanh y−y sech² y]ν(dr),
  c_B″=−(1/(10xB))∫ y² sech² y tanh y ν(dr).
The derivative operations are justified locally uniformly in x,B>0 because all the displayed dimensionless kernels are bounded and ν is finite. The first integrand is strictly between zero and one for y>0, since its derivative is 2y sech² y tanh y>0 and its limit is one. The second is strictly negative wherever r>0. Subtraction of B times the first formula from c_B leaves the strictly positive kernel y sech² y. These observations give all the stated inequalities. At fixed B, scaling gives x∂_x c_B=−B∂_B c_B, so the physical cusp prefactor c_B/x² obeys
  2<−x∂_x log(c_B/x²)<3.
In particular widening the marker increases the cusp coefficient with strict concavity and strictly sublinear elasticity, not merely pointwise monotonicity of the marker.

The same argument applies to an odd scaled bounded marker with H_B(s)=H(s/B), where H is even, nonnegative, nonincreasing on the positive axis, continuous, integrable and not identically zero. Replace tanh by Ψ(y)=∫₀ʸ H(t)dt. Then B Ψ(k/B) is the perspective of a concave Ψ and is increasing and concave. Since ν has strictly positive density on every positive interval, these are strict for a nonconstant profile H in the ordinary sense (and derivatives are strict where the smooth formula applies). Its log-scale elasticity is between zero and one. The cap (c_B< B F(1) Ψ(∞)/(20 x)) and strict first derivative cap follow as above.

As an independent all-derivative statement just for tanh, in t=(x/B)² the master is a Laplace transform: the elementary product (sech²sqrt{s}=prod_{n≥0}(1+4s/(π²(2n+1)²))^{-2}) is the Laplace transform of a sum of independent Gamma(shape 2) variables of these scales, which is almost surely finite by the summable means. Averaging the transform at s=tZ² shows strict complete monotonicity (and log-convexity) in t>0. This concerns a different variable from the concave B dependence, and does not imply alternating higher B derivatives.

## Stronger elementary bounds and next narrow-scale coefficients

The exact flat maximum of f_Z gives c_B≤min(1/40, [F(1)/20]B/x). Keeping only its uniform piece z∈[0,1] gives a simple strict lower, valid for every finite B:
  (13/2016)(B/x) tanh(x/B) < c_B(x) < min(1/40,(13/1008)B/x).
This improves the earlier Gaussian-event lower without solving an all-width physical problem.

At the plateau endpoint F′(1)=−2EU=−1/6 and F″(1)=8 EU²=1/7, using the beta moments EU=1/12 and EU²=1/56. Thus g(r)=65/252−r/6+r²/7+O(r³) as r↓0. Its Taylor remainder on a fixed neighborhood follows by differentiating the rational F′ integral, whose denominators are ≥1 for s≥1. With λ=x/B→∞, the exact next marker terms are
  c_B = 13/(1008 λ) − log(2)/(120 λ²) + π²/(1680 λ³) + O(λ^(-4)).
Indeed (c_B=(20λ)^{-1}int_0^infty sech²(s),g(s/λ)ds), and the first three integrals of sech² times 1,s,s² are 1, log 2, π²/12. The exponentially small remainder beyond a fixed positive radius contributes nothing at these orders. This complements, rather than modifies, the exact wide-marker ζ(3) scale expansion previously staged.
