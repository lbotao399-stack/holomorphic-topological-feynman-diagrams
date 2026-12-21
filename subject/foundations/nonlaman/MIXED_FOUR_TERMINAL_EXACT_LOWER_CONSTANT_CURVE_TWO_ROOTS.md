# Exact lower constant crossing at the logarithmic corner has two original-H roots

Let b=1+h and t=1−h y_l(h), h↓0, where y_l is the already unique actual lower finite-part crossing, so C is exactly zero. Then for all sufficiently small h the named separated matched source H has **exactly two simple real zeros**, one negative and one positive. The negative one escapes with h log(1/h)|ξ_-|→3/8. The positive one follows the previously certified upper layer root at y→1/3. This is for the exact C=0 curve, not all joint sequences whose finite ν limit equals ν_*.

## Sharpen the exact pin tuning

Set ℓ=log(1/h), y0=1/3 and ν*=17/12−log24/3. On the exact crossing,
y_l = y0+1/(3ℓ)+ν*/ℓ²+O(ℓ^-3).
Indeed δ_q=1−q=h(1+y)/[(1+h)(2−hy)]. The classical endpoint integrals with elementary errors are K(q)=½log(16/δ_q)+O(δ_q log(1/δ_q)), E(q)=1+O(δ_q log(1/δ_q)). For K, substitute x=cos θ and subtract ∫_0^1 dx/sqrt(δ_q+x²)=½log(1/δ_q)+log2+O(δ_q). Replacing q by 1 in the squared denominator costs O(δ_q log(1/δ_q)) by rationalizing and splitting at x=.5. The remaining factor (1−x²)^−1/2−1 vanishes quadratically at zero; replacing its denominator by x costs the same error by splitting at √δ_q, and its limiting integral contributes log2. For E, rationalize the square-root difference against x with the same endpoint split. The already proved y_l=y0+1/(3ℓ)+ν*/ℓ²+o(ℓ^-2) ensures ln(16/δ_q)=ℓ+log24+O(1/ℓ). Hence 1−m=2/ℓ−2log24/ℓ²+O(ℓ^-3). Substituting into the exact reduced F=(A+B m)/h² with A/h²=4−20y+O(h), B/h²=12y²+28y−8+O(h) gives F=16[y−y0−1/(3ℓ)−ν*/ℓ²]+O(ℓ^-3). Since F=0 this proves the sharper tuning.

The existing bounded/moderate-phase theorem applies with fixed ν=ν*: the limiting transform of D_{ν*} is strictly positive on compact phases, and as s=−ξ→∞ its transform is positive of order s^(-5/2) since D_{ν*}(u)=u^(3/2)/27+O(u^(5/2)). Thus its uniform error O(1/ℓ) in the normalized bounded-next expression is smaller up to s≤20 log ℓ. The matching proof on the positive side remains valid at ν*, and gives exactly one positive root: bounded phases and s→∞ with hs→0 are positive, compact v=(1+y)hs/2 has one simple upper layer root at y=1/3, and v→∞ is negative.

## New remote negative-phase layer at exact C=0

Put d=3y−1∼1/ℓ. The exact symbolic numerator expansion is Z=h·32x(x−1)^5 d+h²R_h(x), with R_h(0)=128y+O(h). In the pushed density derivative the denominator including Y is asymptotic to −384√[2/(1+y)]√h√x near x=0. After factoring √h√x its factor is analytic and nonvanishing on a fixed small left interval. Therefore
ρ'(x)=√h[−a_h h x^(-1/2)+b_h d x^(1/2)+O(h x^(1/2)+d x^(3/2))],
a_h→√(2/3)/9, b_h→√(2/3)/12.
Here signs are for the actual pushed density with its common positive normalization stripped. Its integration constant vanishes exactly since C=0, giving
ρ(x)=√h[−2a_h h√x +(2/3)b_h d x^(3/2)+O(h x^(3/2)+d x^(5/2))].
The normalized mathcalH uses ρ/π under its Laplace transform. Pair the density against a smooth cutoff equal to one up to x=1/3 and zero past x=1/2 (the same expansion can be bounded over this support). The complementary distribution primitives have L1 norms O(√h ℓ), by the earlier rectangular collar bounds. Hence for s=−ξ large,
mathcalH(−s)=√h/π[−2a_h h Γ(3/2)s^(-3/2)+(2/3)b_h d Γ(5/2)s^(-5/2)+O(hs^(-5/2)+d s^(-7/2))]+O(√h ℓ(1+s³)e^(-s/3)).
One s derivative gives the same type of estimates with one extra inverse power in the algebraic terms; cutoff derivatives stay exponentially small. For s≥20 log ℓ the exponential error is o(√h d s^(-5/2)) uniformly. The polynomial errors are smaller than the dominant moment in both scale extremes.

Thus for w=hℓ s→0 (with s≥20 log ℓ) the positive term dominates, and for w→∞ the negative one dominates. On compact positive w intervals the C¹ limit is
mathcalH(−w/(hℓ))/(h³ℓ^(3/2)) → √(2/3)/π[−(2/9)Γ(3/2)w^(-3/2)+(1/18)Γ(5/2)w^(-5/2)].
This has one simple zero at w=3/8, from the gamma ratio 3/2. The uniform two-side exclusions and C¹ convergence give exactly one simple negative real zero on that scale and none elsewhere. Combined with the positive layer this proves exactly two original H zeros at the actual C=0 lower curve. The neighboring third tuning with nonzero C is not covered.
