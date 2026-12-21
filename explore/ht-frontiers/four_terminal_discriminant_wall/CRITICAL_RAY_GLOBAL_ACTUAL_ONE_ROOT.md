# Exact one actual real root on the critical ray λ=1/3

For h=b−1→0⁺ along the exactly specified physical pin t=1−h/3, the corrected four-terminal source has **exactly one actual real phase root** for all sufficiently small h. It is simple and positive, and its rescaled phase hξ tends to the unique positive critical Bessel layer root at λ=1/3. Together with the off-critical theorem this settles the total actual real-root count along every fixed ray 0<λ<∞:
one root for λ≤1/3, two for λ>1/3. This is not a uniform assertion for arbitrary λ(h)→1/3.

## The critical moderate profile requires an endpoint mass

In the same corrected normalized source, the h² weights at fixed x on this ray are
`B_0=(1−x)²(105x³−5x²−8)/6`,
`B_1=2x(1−x)²(21x³−11x²−4)/3`,
`B_2=2x⁴(x−1)³`, `B_3=0`.
After dividing out x^j and using q→1, the analytic bulk weights are
`A_0^0=(105x³−5x²−8)/6`, `A_1^0=2(21x³−11x²−4)/3`, `A_2^0=2x²(x−1)`.
The elementary angular pushforward followed by j integrations by parts gives the *constant* bulk density 2/π on 0<x<1, verified by exact polynomial antiderivatives. All boundary terms vanish because of the usual y^j factors at y=0 and the terminal vanishing of A_2^0 at x=1.

This bulk limit is not the full profile. Put y=1−x. The exact homogeneous physical jet gives
`U_0/h²=B_0(x)−(4/9)h+O(hy+h²)`
near x=1. Since 1−q=(2/3)h+O(h²), the h constant term has the signed endpoint mass
`−(4/9)∫₀^∞ u^(−1/2)(u+2/3)^(-3/2)du = −4/3`
in the numerator before the 1/π normalization. The angular variable at x=1 pushes this endpoint mass to a uniform density in phase y. Thus the actual limiting moderate profile is
`h^(−2)F_s(ξ) → (2/(3π))∫₀¹ e^(ξ v)dv`.
The nonzero constant is positive; discarding the physical right endpoint would give the incorrect coefficient 2/π.

## Uniform exclusion of roots outside the positive layer

For the whole negative ray put S=sF_s(−s), s≥1. Subtract the lower x=0 constants in the incomplete-exponential formula. Both the exact weights and the limiting bulk weights have the same cancelling √s moment; the individual reference errors are bounded uniformly in s, and differences of the remaining weights on x≤1/2 vanish linearly with an O(h) coefficient after h² normalization. On x≥1/2 the regular bulk weights converge in weighted L¹, with error O(h log(1/h)): the bulk U_j/h² are at least quadratic in y, the tilt change is at most C min(1,h/y), and all non-spike remainders are integrable and tend to zero. For the endpoint spike, the factor 1−e^(−s x) can be replaced by 1−e^(−s) uniformly because its x derivative is bounded independently of s on x≥1/2. Thus
`h^(−2)S(s)= (2/(3π))(1−e^(−s))+o(1)`
uniformly for s≥1. It is strictly positive for small h. Compact nonpositive phases are covered by the moderate limit.

For ξ≥0 write X=hξ and J_0(ξ)=(1−e^(−ξ))/ξ>0, by continuity at ξ=0. Along *every* sequence h→0 with X→0,
`h^(−2)e^(−ξ)F_s(ξ)/J_0(ξ) → 2/(3π)>0.`
The bulk profile is exact. To bound its tilt replacement on x≥1/2, use the relative error C min(1,h/y) and exponential e^(−ξ y). The limiting bulk integrands after removing the common angular factor behave like y^0,y^0,y^1 respectively. Including ξ^j, the three errors are bounded by quantities tending to zero of orders h[1+log(1/h)], X[1+|log X|]+o(1), and X+X²+o(1). The higher coefficient errors U_j/h²−B_j are, for j=1,2,3, respectively O(hy+h²), O(hy²+h²y+h³), and O(h²y²+h³y+h⁴); these orders follow exactly from the normalized parameter and total corner vanishing. Splitting their endpoint integrals at y=h gives errors O(X[1+|log X|]), O(X+X²[1+|log X|]), and O(X²+X³[1+|log X|]) plus compact O(h log(1/h)) corrections. For j=0 the non-spike remainder is O(hy+h²) and tends to zero in weighted L¹. On x≤1/2, the ratio to J_0(ξ) is harmless after exponential suppression.

For the spike itself, after y=hu its angular gauge/J_0 equals e^(−X u)(1−e^(−ξ x))/[x(1−e^(−ξ))], extended at ξ=0. This tends to one at every fixed u along X→0, uniformly whether ξ tends to zero, stays bounded, or diverges. It is bounded by 2 on x≥1/2 and the scaled spike density is integrable. Dominated convergence therefore gives exactly −4/(3π) again. This establishes the claimed sequential uniform positivity, hence strict positivity in a whole sufficiently small hξ window for all sufficiently small h.

The opposite large-X positive ray is strictly negative by the previous uniform endpoint estimate at λ=1/3 (the highest endpoint coefficient p_3(0)<0). On the remaining compact positive X range the exact critical Bessel layer has one simple positive root and strict signs away from it, and the C¹ limit transfers it to one and only one actual root in its window. These three regions cover the total real phase line.

Exact symbolic replay: `critical_ray_moderate_plus_boundary_mass_replay` verifies the parameter weights, constant bulk density, and exact endpoint mass coefficient, while the analytic proof explains its nonuniform x limit. Dependencies: same left moment and pin normalization as the properness proof, exact joint Bessel layer, and order-two parameter replay.
