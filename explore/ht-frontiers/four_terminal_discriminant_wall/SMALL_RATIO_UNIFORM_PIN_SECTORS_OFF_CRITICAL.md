# Uniform actual pin-sector counts outside every fixed critical strip

For the corrected physical four-terminal source let h=b−1 and λ=(1−t)/h. For every fixed margin ε>0, all sufficiently small h obey the following **actual whole-real** counts, uniformly in the named pin sectors:
- 0≤λ≤1/3−ε: one simple positive phase root;
- λ≥1/3+ε (including λ→∞): two simple positive phase roots.

Here λ=0 refers only to the analytic normalized collision boundary; for physical pins take λ>0. The exact ray λ=1/3 separately has one actual positive simple root, but this statement deliberately does not cover either side of a strip whose width tends to zero with h. The finer log and exact-C analyses describe some such approaches.

The earlier fixed-λ proof is already uniform on compact positive λ intervals bounded away from 1/3. Its nonpositive-axis and small-positive-X estimates are also uniform down to λ=0 on any compact subcritical interval: the lead logarithmic coefficient a_0=(1+λ)(1−3λ)/2 has a positive lower bound there, and all parameter and endpoint orders are uniform. Compact positive X counts are uniform by the all-λ Bessel proof and its C¹ approximation; the simple layer root stays in a compact X interval and has nonzero derivative across a compact subcritical parameter interval. The only extra issue at λ→0 is the large positive X tail because p_3(0) vanishes at collision.

## Uniform right endpoint as λ→0

Set X=hξ, and write the scaled endpoint integral for h^(−3)G_s with x=1−hu and v=1−hw, as in the exact Bessel layer. Its integrand is a polynomially bounded amplitude times u^(-1/2)e^(−X[u+w−huw]); the reduced tilt bracket (1−qx)/h is uniformly comparable to 1+u. Its finite λ derivatives obey the same bounds on compact parameter sets: U_j/h^(j+3) is a finite polynomial with bounded expansion coefficients, and relative λ derivatives of the reduced tilt remain bounded. These bounds allow uniform right-endpoint estimates as X→∞ even jointly with h→0 and λ→0. Outside a small rectangle in u,w the uniform e^(−cX(u+w)) dominates. Inside it, expand the smooth amplitudes in u,w at zero and use elementary gamma integrals. Replacing u+w−huw by u+w costs only relative O(1/X), uniformly.

At λ=0 the corrected U_3 vanishes identically, and every terminal weight vanishes at x=1. The j=2 endpoint first jet gives
`h^(−3)G_s(X/h,λ=0)=X^(−1/2)[−J₀(h)+O(1/X)]`,
with `J₀(h)→1/√(2π)>0`. This is also obtained directly from the exact collision coefficient (1+z)(1−z)^(5/2)/(2√(2π)) with ξ=X/h. All j≤1 terms are of lower order. The same endpoint estimate applied to the λ divided difference gives
`h^(−3)[G_s(X/h,λ)−G_s(X/h,0)]/λ = X^(3/2)[−J₁(h,λ)+O(1/X)]`,
uniformly up to λ=0 by analytic extension. Indeed the j=3 endpoint in this difference quotient is exact from `U_3(1)=−8(1−z)^3(1−k)^2(1−2k)(1−q)^2`; at λ=0 the whole j=3 term is zero. The positive leading coefficient satisfies `J₁(h,λ)→√(1+λ)/√(2π)` uniformly on bounded λ. An X derivative estimate is not required in this tail; both terms have strictly negative sign for X above one uniform fence. No cancellation of the two channels can create an extreme-right root.

Consequently the compact subcritical C¹ count contains the only actual real root uniformly down to λ=0. On the supercritical side, choose the fixed large Λ for the earlier uniform sector δ≥Λh, i.e. λ≥Λ, which has exactly two physical roots by the universal overlap proof. The compact bridge [1/3+ε,Λ] has exactly two by the fixed-λ proof. This completes the uniform outside-strip result.

Dependencies: exact corrected homogeneous layer and Bessel census, fixed off-critical actual count, exact normalized collision endpoint identities, and exact two-root overlap. No new symbolic code or numerical tail bound is used here; the additional argument is a uniform analytic two-channel comparison.
