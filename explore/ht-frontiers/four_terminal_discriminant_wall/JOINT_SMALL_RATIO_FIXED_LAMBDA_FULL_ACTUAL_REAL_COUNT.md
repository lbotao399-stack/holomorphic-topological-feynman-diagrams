# Full actual real-root count for every fixed λ off the critical ray

In the corrected four-terminal source let h=b−1→0⁺ and t=1−λh, with fixed 0<λ<∞ and λ≠1/3. Then for all sufficiently small h there are **exactly one or two actual finite real phase roots on the whole real axis**:
- exactly one for 0<λ<1/3;
- exactly two for λ>1/3.

All are simple and positive. Their rescaled positions hξ tend to the unique or two positive roots of the explicit Bessel layer proved previously. The count and tail exclusions can be chosen uniformly for λ in any compact subinterval of either open λ range. No claim is made on the critical ray λ=1/3, or for arbitrary joint approach to it; the separately proved exponential inner-root hierarchy gives only local existence in that regime.

## The log-enhanced sign outside the positive layer

Use z=1/(1+h), k=(1−λh)/(2−λh), q=(1+z)k. The normalized polynomial weights U_j have two relevant orders on the physical path: their parameter expansion at fixed x begins with h² or higher; near x=1, writing y=1−x, every monomial h^r y^m has r+m≥j+3. The former follows from the exact order-two pin vanishing at z=1,k=1/2; the latter from the exact joint homogeneous physical jet. For j=0 its leading endpoint linear term is
`U_0=h² a_0(λ)y+O(h² y²+h³),   a_0=(1+λ)(1−3λ)/2`,
read from the u coefficient of p_0(λ,u). Also 1−qx is comparable to h+y, uniformly in the prescribed λ charts. Thus the j=0 contribution on x≥1/2 has the unique logarithmically enhanced sign of a_0, while both the higher-j terms and the zeroth remainders have at most ordinary O(h²) size after the appropriate angular gauge, as shown below.

**All nonpositive ξ.** For s=−ξ≥1, use the exact normalized formula for S=sF_s(−s) as a sum of x^(−3/2)A_j(x)[1−e^(−sx)E_j(sx)] integrals. On x≤1/2 subtract A_j(0): all these coefficients and derivatives are O(h²), and the removed reference terms are O(h²) after the exact √s moment cancellation (the elementary bounded reference error is uniform in s). The rest on this half is O(h²) by linear vanishing after subtraction. On x≥1/2 the leading zeroth term has sign a_0 and magnitude at least c|a_0|h²log(1/h), since the zeroth incomplete-exponential bracket is uniformly positive there for s≥1. The errors h²y² and h³ integrate to O(h²) against y^(−1/2)(h+y)^(−3/2). For j≥1, every h^r y^m has r≥2 and r+m≥j+3: m≥2 gives O(h²), m=1 forces r≥3 and at most an h³log loss, m=0 forces r≥4 and costs only h^(r−1). All incomplete-exponential brackets have magnitude ≤1. For 0≤s≤1 apply the original finite angular integral directly, whose exponentials are uniformly bounded above and below, with the same endpoint estimates. Thus the whole nonpositive axis has strict sign sign(a_0) for small h.

**Small positive X=hξ.** On x≥1/2 the zeroth angular factor, after e^(−ξ), is comparable to e^(−ξy)/(1+ξ), and the higher angular factors are no larger. For 0≤X≤X₀ small, the h²a_0y contribution has magnitude at least a positive constant times
`|a_0| h²/(1+ξ) × [log(1/[h(1+ξ)])−O(1)]`,
by integrating h≤y≤1/[2(1+ξ)]. It keeps the sign of a_0. The zeroth errors again cost O(h²/(1+ξ)). For j≥1, after the common 1/(1+ξ) factor, bound a monomial by
`h^r ξ^j ∫₀^(1/2) y^(m−1/2)(h+y)^(-3/2)e^(−ξy)dy`.
The y≤h part and the m=0 case are O(h²) by r+m≥j+3 and X≤1. For m=1, use the logarithmic cutoff `O(1+log^+(1/[h(1+ξ)]))`: the factor X^j makes it bounded for ξ≥1, while ξ≤1 leaves h^j against the logarithm. For m≥2 the integral is O((1+ξ)^(1−m)); if ξ≥1 and its resulting ξ exponent is positive, it is at most r−2, so h^(r−2) and X≤1 yield the same O(h²) bound. On x≤1/2 the contribution is O(h²/(1+ξ)) because the exponential suppresses all fixed ξ powers. Choose X₀ small enough to make the leading logarithm dominate. Hence ξ≥0 with hξ≤X₀ has the same strict sign sign(a_0), with no roots escaping the Bessel scale toward X=0.

**Large positive X.** In the right endpoint angular integral substitute u=ξy and w=ξ(1−v), rather than the bounded-layer scale. The exact corner orders give
`U_j(1−y) = U_j(1) + O[y(h+y)^(j+2)]`,
and `U_j(1)=h^(j+3)[p_j(0)+O(h)]` by the exact homogeneous jet. The tilt now differs from its endpoint value by relative O(u/X), while (1−q)/h=α+O(h), α=(1+λ)/2. The dominating exponential is e^(−c(u+w)); x≤1/2 is exponentially suppressed against any polynomial scale. Uniformly for X≥R≥1 this gives
`h^(−3)X^(3/2)G_s = [1/(√π α^(3/2))]∑p_j(0)X^j + O((1+X³)(h+1/X))`.
The highest coefficient p_3(0)=−λ(1+λ)^2/4 is strictly negative, uniformly away from λ=0. Thus all sufficiently large X are strictly negative for sufficiently small h.

Finally, the exact Bessel layer is C¹-uniform on every compact positive X interval. Its all-λ census gives exactly one or two distinct simple roots there, separated from zero and infinity for λ on a prescribed compact off-critical chart; these remain the only roots by compact sign exclusion and local uniqueness at simple crossings. The three preceding tail estimates cover every omitted real phase. This proves the global actual counts.

No extra standalone code is needed beyond the already verified order-two corner replay, exact homogeneous positive Bessel symbol, exact subcritical/supercritical root replays, and the normalized left zero-moment identity from pin-boundary properness. The condition λ≠1/3 is essential to the global sign argument, since a_0 vanishes on that ray.
