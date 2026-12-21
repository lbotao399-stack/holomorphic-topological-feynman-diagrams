# Total original-H root count in the next logarithmic pin scaling, away from ν*

Use the named actual separated middle matched source, b=1+h, t=1−hy, ℓ=log(1/h), with the same positive normalization mathcalH as in the prior joint threshold note. Take fixed real ν with
y=1/3+1/(3ℓ)+ν/ℓ²+O(ℓ^-3).
Let ν*=17/12−log(24)/3. **For all sufficiently small h, mathcalH has exactly one simple real zero if ν<ν*, and exactly two simple real zeros if ν>ν*.** One is on the positive outer layer v=(1+y)hξ/2; the other, present only above ν*, stays bounded and converges to the simple root of the next-term limiting source. No claim at ν=ν* or farther h/y scaling is made. The proof matches all real phases, not just compact layer convergence.

## Negative phase: uniform sign beyond the bounded root window

Let C be the actual normalized constant. The already proved finite-part expansion yields
ℓ C/√h→−√(3/2)(ν−ν*)/(6π),
and in particular its sign is nonzero and fixed for small h. We need its sign to dominate H at arbitrarily large negative phase despite the small magnitude of C.

The exact symbolic derivative numerator of the interior pushed density has the remarkably useful expansion
Z(x,1−hy;1+h)=32h x(x−1)^5(3y−1)+O(h²),
with the O(h²) uniform on the fixed rectangle (its coefficients are polynomials). On x≤1/2 the denominator in ρ' including Y has magnitude comparable to √h √x: it has one b−1 factor, fixed remaining factors bounded away from zero there, and Y comparable to h^(-1/2)√x. Therefore
|ρ'(x)| ≤ C0√h[(1/ℓ)√x+h/√x],   x≤1/2,
and |ρ(x)−ρ(0)| ≤ C1√h[(1/ℓ)x^(3/2)+h√x].
Here ρ is in the stripped positive normalization; its fixed 1/π relation to mathcalH only changes harmless constants. This obtains the sharper negative-tail error unavailable from the generic O(s^(-1/2)) Watson bound.

Use a fixed smooth cutoff equal to one for x≤1/3 and zero for x≥1/2. On its support the interior density is ordinary integrable, giving directly the constant C/s plus Laplace moment errors for s=−ξ≥1. The complementary part is the finite sum of up to three derivatives of the pushed primitives. The L1 norms of those primitives on x≥1/3 are O(√h ℓ), by integrating the actual normalized rectangular weights (U0 collar bound h/(h+1−x) gives the worst logarithm, others lower). Derivatives of the cutoff times e^(-s x) contribute only powers of s and e^(-s/3). Thus
s mathcalH(−s) = C + O(√h[ℓ^(-1)s^(-3/2)+h s^(-1/2)] + √h ℓ(1+s^4)e^(-s/3)).
For s≥20 log ℓ the error is o(√h/ℓ), uniformly through the whole tail. In particular no negative-phase roots occur there for fixed ν≠ν*.

On |ξ|≤20 log ℓ the previous next-term bounded expansion has the uniform strengthened estimate
ℓ mathcalH/√h = [√(3/2)/π] ∫ e^(ξu)Dν(u)du + O(e^(ξ_+)/ℓ) + O(√h ℓ²(1+|ξ|)^4 e^(ξ_+)).
Indeed approximate each of the earlier simple/double pole integrals with its smooth phase test; its Lipschitz norm is O((1+|ξ|)^4e^(ξ_+)), so Taylor subtraction estimates carry that factor in their h-small errors. For the frozen bulk and the explicit simple-pole finite part, integration by parts has already given exact integrable densities in u, bounding coefficient-expansion remainders by O(e^(ξ_+)/ℓ). The assumed O(ℓ^-3) tuning error contributes at most that same order after multiplying by ℓ. For ξ=−s→−∞ below 20 log ℓ the nonzero Dν(0) gives a limiting transform of asymptotic order 1/s, so the displayed uniform error is smaller. Together with compact next-term convergence and its simple bounded root iff ν>ν*, this excludes any missing intermediate negative-phase roots.

## Positive matching: every divergent phase below the outer layer has positive sign

Let s=ξ→+∞ with hs→0, still in the stated tuning. There are exact algebraic partial fractions in δ=1−x:
U0/h=regular+p_h/(δ+α)+q_h/(δ+α)^2,
α=h(1+y)/[(b+1)t], p_h=−(y+1)(3y−1)/24+O(h), q_h/α=−(y+1)/24+O(h).
For j=1 the simple/double residual coefficients are O(h),O(h²), for j=2 the simple residual is O(h²), and j=3 contributes O(h²) after dividing by h. The frozen regular j2 row is exactly x^4(x−1)/6, with a simple endpoint zero; the other frozen regular rows have already reduced to the ordinary bulk density
D_bulk(u;y)=y/2 + [(3y−1)(y+1)/12] (1−u)/√u.
In this tuning y>1/3 for small h, so the second term is nonnegative. These identities concern the true coefficients, not a Taylor expansion in the unbounded phase.

After removing the harmless positive factor √[(b+1)t/(1+y)]/π, form J=s e^(-s) mathcalH/√h. The three leading integrated terms give the lower bound
J ≥ (1−e^(-s)){ y/2 +2q_h/α + p_h log[1/(sα)] }
− O(1/ℓ) − O(hs[1+log(1/(hs))]) − O(√h·poly(s)e^(-s/2)).
For clarity, this follows from the following uniform estimates:
- The frozen regular part contributes at least (y/2)(1−e^(-s)) from its exact bulk density. The correction from the √L ratio uses √(1+α/δ)−1≤min(√(α/δ),α/(2δ)); on x≥1/2 its integral against e^(−sδ) is O(α[1+log(1/(sα))]). For j2 the regular endpoint zero gives one extra δ in that integral. Since s e^(-s) times the j-mark source factor is O(s^j e^(-sδ)), the sum of these corrections is O(hs[1+log(1/(hs))]). The O(h) analytic perturbations of regular row coefficients satisfy the same bound. On x≤1/2 the additional source exponential is uniformly small; the endpoint singularities are integrable.
- For the leading j0 poles the exact phase test in the weighted integral is (e^(-sδ)−e^(-s))/(1−δ)^(3/2). Integration against 1/√[δ(δ+α)] gives (1−e^(-s))log[1/(sα)]+O(1), by splitting at δ≈1/s (near δ=1 the test subtraction leaves an integrable factor). Integration against 1/[√δ(δ+α)^(3/2)] gives 2(1−e^(-s))/α+O(s[1+log(1/(sα))]+1), by replacing the test by its endpoint and integrating its linear-error on the collar. Multiplying these by p_h=O(1/ℓ), q_h=O(h) gives exactly the claimed errors.
- The other pole residues carry O(h) or O(h²) and the powers s^j indicated above. The same two kernel bounds give total O(hs[1+log(1/(hs))]); the top regular j=3 mark is O((hs)²). The x≤1/2 far-side estimates are exponentially small as stated.

Now the bracket equals log(s)/(18ℓ)+O(1/ℓ) uniformly for s≤1/h, using p_h=−1/(18ℓ)+O(ℓ^-2), log[1/(sα)]=ℓ−log s+O(1), and the cancellation in the earlier bounded-phase expression. If s≤h^-1/2, the hs-dependent error is o(1/ℓ), so positivity follows since log(s)→∞. If s≥h^-1/2 and hs→0, the bracket is bounded below by a positive constant and the hs-dependent error tends to zero. This proves positivity on **every** positive sequence s→∞, hs→0, closing the matching gap. In particular for s=h^-μ, μ in any compact subinterval of (0,1), the same estimates (with the nonconstant bulk term negligible at large s) give the uniform limit s e^(-s) mathcalH/√h→√(3/2) μ/(18π)>0.

## Outer layer and exact total count

On compact positive v=(1+y)hξ/2 windows, uniform C¹ corner convergence at y→1/3 gives the already proved single simple upper layer root. For v→∞ the uniformly negative top mark dominates by the previously proved double-corner estimate. For v→0 with ξ→∞ the preceding uniform matching sign is positive, excluding any separate positive layer root. Thus the upper layer contributes exactly one actual simple root; the only other possible root is the compact bounded-phase root, present precisely for ν>ν*. Compact next-term C¹ convergence gives this root and excludes others on bounded intervals. The negative-tail exclusions and positive matching estimates together make this a global-in-real-phase count in the stated joint tuning. It remains scoped to the named original matched source and does not identify a direct coalesced h-monodromy.
