# Actual zeros of the first half-power with nonzero next half-power, every even N≥6

Use the original signed even one-moving-height tree, N=2k≥6, and the exact normalized spectral channels of [the all-even cancellation theorem](EVEN_INTERIOR_CANCELLATION.md). For a nonantipodal interior geometry write the normalized cut as analytic A(ε) plus ε^−1/2 times an analytic function. We construct actual distinct pins with A(0)=0 and A′(0)<0. Therefore the first nonanalytic power after physical height restoration is exactly ε^3/2.

## Exact target functionals of the radial density

Let λ=k+1/2 and K_p=(−1)^p Γ(p+3/2)c_j binom(k+p−1/2,k−1), as in the Euler polynomial formula. The first two analytic coefficients A(0), A′(0) are the finite parts obtained by differentiating the fixed-cutoff upper primitive and the exterior integrals. Their radial kernels are, respectively,
K₀ T^−λ L₀(T),
and
K₀(1−T)[T^−λ L₀′(T)−λ T^−λ−1 L₀(T)]+K₁ T^−λ−1 L₁(T).
To see that these are genuine finite-part equalities, expand every cutoff monomial after D=ε+(1−ε)T. Lower endpoint evaluations are half-integer powers and supply no analytic constant or derivative. Differentiating the analytic upper endpoint and the regular exterior Taylor integral at ε=0 is equivalent to integrating the corresponding differentiated expansion at ε=0 with each lower divergence subtracted. The analytic density's Taylor remainder can be taken to sufficiently high order to justify differentiation under the integral. No logarithmic subtraction enters. The highest Laurent kernel coefficient for A(0) is K₀>0 times T^−λ, and for A′(0) it is −λK₀+K₁<0 times T^−λ−1. All other terms lose an integer power of T; the weakest Cartesian singularity in either is |Z|^−3.

For context, for each n the Taylor coefficient [ε^n]A involves finite-part Mellin moments at exponents T^−λ−s with 1−k≤s≤n. Its highest coefficient, at s=n, is (−1)^n Σ_(p=0)^min(n,k−1) |K_p|(λ+p)_(n−p)/(n−p)!, nonzero. This follows from the constant term L_p(0)=1 and the highest degree in T^−1 of the binomial expansion. In particular cancellation of A(0) is no formal moment identity canceling A′(0).

## Thin three-cluster chambers

Fix permanent blocks A=two paths (aggregate shape 1), B=one direct and one path (shape 2), C=the other direct and remaining 2k−6 paths (shape k−3/2). For the limit calculation group them at the three unit-circle centers with angles
θ_A=−2lτ, θ_B=2τ, θ_C=π,
where τ>0 is small and l lies in a compact subinterval of (0,1). These three centers have consecutive gaps 2(l+1)τ, π−2τ, π−2lτ, all strictly between 0 and π. Thus they enclose the origin strictly and are pairwise nonantipodal. Within-block coincidence is only an intermediate calculation.

The Cartesian grouped pushforward density w_(τ,l)(Z) is a fixed positive multiple of s_B s_C^(k−5/2) divided by the affine area determinant of the three vertices. This determinant divided by τ tends to 4(l+1), uniformly on compact l intervals. At Z=τ(x+iy), the affine barycentric shares converge to s_C=1/2, s_B=(y+l)/[2(l+1)] and s_A=(1−y)/[2(l+1)]. The scaled density τ w_(τ,l)(τw) therefore tends almost everywhere to a positive factor depending continuously on l times
(y+l)·1_[−l,1](y), independent of x. It is uniformly bounded on the entire plane, has bounded y support, and converges in C^(2k+2) on a common disk about 0 where all shares are positive. All statements are uniform in l on a compact interval: away from the moving strip boundary they follow from uniform affine convergence; for integration of the exterior part take a convergent l subsequence to reduce to pointwise convergence almost everywhere, then dominated convergence.

Under scaling Z=τw, the top kernels of A(0) and A′(0), after multiplying the scalar integrals by τ^(2k) and τ^(2k+2), respectively, converge in finite part to the pairings of this strip profile with |w|^−2k−1 and |w|^−2k−3. For the disk, subtract the radial angular Taylor terms through orders 2k and use the indicated uniform C derivative bounds; for the exterior, all kernels in question are integrable with the uniform density bound. Each lower Laurent kernel brings at least a factor τ² and has the same local finite-part/exterior boundedness. Thus these are the entire leading scaled limits.

## Radial finite part equals transverse distribution finite part here

For the unbounded limiting strip use the complex radial exponent z. In the nonempty strip −2<Re z<−1, the integral of |w|^z against (y+l) on −l≤y≤1 is absolutely convergent both near the origin (two dimensions) and at unbounded x (one dimension with y bounded). Fubini and the elementary beta integral give
∫_R (x²+y²)^(z/2) dx = √π Γ(−(z+1)/2)/Γ(−z/2) · |y|^(z+1).
Both sides continue meromorphically to the needed exponents: in two dimensions subtract the finite radial angular Taylor polynomial near 0, and in one dimension subtract the even Taylor polynomial in y near 0. The unbounded exterior tails stay convergent as Re z decreases; boundary discontinuities at y=−l,1 are bounded away from the origin. At z=−2k−1 and −2k−3 there is no pole, and at such nonresonant exponents meromorphic continuation equals the ordinary Hadamard finite part obtained by removing the cutoff negative powers. Therefore there is no regularization or orientation discrepancy between the radial and transverse computations, and the beta factor at either target exponent is strictly positive.

## An exact zero with a strict next coefficient

The transverse finite part at the first exponent is
I_k(l)=FP∫_(−l)^1 (y+l)|y|^−2k dy
=l^(2−2k)/[(2k−2)(2k−1)]−1/(2k−2)−l/(2k−1).
It is strictly decreasing on l>0 and has a unique zero l_k∈(0,1), with l_k^(−n)=1+n(1+l_k), n=2k−2. At the same l_k, I_(k+1)(l_k)>0: for fixed 0<l<1 the function (l^−n−1)/n strictly increases over n>0 by strict convexity of the exponential. Thus choose a compact interval about l_k with I_k opposite signs on its endpoints and I_(k+1)>0 throughout. The uniform scaled limits just proved give, for each sufficiently small fixed positive τ, opposite actual-cluster A(0) signs at the endpoints and A′(0)<0 throughout the interval: the angular beta multiplier is positive and the highest A′ kernel coefficient is strictly negative.

Finally split each group into actual distinct circle pins with fixed individually labeled tiny angular offsets for the whole interval. Conditional internal Dirichlet shares yield effective triangles uniformly near the cluster triangles, with a common strictly interior origin disk. The [triangle finite-part continuity argument](EQUILATERAL_N4_ACTUAL_RESTORED_BRANCH.md) applies uniformly to both kernels (subtraction to the corresponding Taylor order). Therefore the endpoint signs and the strict A′(0)<0 margin on the compact interval persist after splitting. Take offsets smaller than the uniform margins of the angle inequalities: the between-block gaps near π are π−2τ and π−2lτ, with l bounded below; within-block offsets are distinct and fixed. This gives actual distinct pins, unchanged labels/order and no antipodal pair throughout, with origin strictly in the convex hull. IVT gives an admissible actual l with A(0)=0; at that point A′(0)<0. Multiplying by the physical ±ℓ√ε changes the first surviving half-power to exactly ε^3/2 with a nonzero coefficient. The ordered direct chord is nonzero (directs in blocks B,C). No simplicity of the A(0) zero in the actual pin parameter is needed or claimed.
