# N4 actual zero of the first restored square-root coefficient

This resolves the first-coefficient tuning question at the smallest even terminal number. It does not determine the next coefficient at the N4 zero. The leading thin-strip moments vanish, but an exact next thin contribution has strict negative sign and diverges, opposite to the positive equilateral coefficient.

Place the two ordered direct unmoved pins at e^(−iθ), e^(iθ), and the subdivided unmoved pin at −1. For 0<θ≤π/3 all three are distinct and nonantipodal and enclose origin strictly: the successive gaps are 2θ, π−θ, π−θ. At θ=π/3 this is the separately verified positive equilateral configuration of [the equilateral proof](EQUILATERAL_N4_ACTUAL_RESTORED_BRANCH.md). Let A₀ denote the normalized analytic constant that becomes the first physical ε^1/2 coefficient after multiplying by the height factor. For the original signed N4 channel,
A₀=Γ(3/2)/4 · FP∫ W [9T^−5/2−T^−3/2],
where W is the original product of power weights and T=|Z|². This is the p=0 analytic constant; explicit positive ε terms do not contribute, as checked directly in the N4 rational kernel.

## Exact thin coordinates and subleading finite part

Let t be the total share of the two direct pins and y the signed internal share difference. Their grouped measure is B_E(3/2,3/2) t²(1−t)^−1/2 dt times the probability law μ(dy)=(2/π)√(1−y²)dy on [−1,1]. Set v=(1−t)/t, c=cosθ and s=sinθ·y. Then T=[(v−c)²+s²]/(1+v)² and for either radial exponent R=5/2 or 3/2 the inner factor is
∫₀∞ g_R(v)[(v−c)²+s²]^−R dv,  g_R(v)=v^−1/2(1+v)^(2R−7/2).
The grouped weight factor B_E(3/2,3/2)=π/8 is retained exactly.

Take a fixed small symmetric cutoff in x=v−c, valid uniformly for c near 1. Outside this interval the v integral is bounded uniformly, including v=0 by exponent −1/2 and v=∞ by total decay v^−4. Inside, expand g_R(c+x). Odd terms integrate to zero. For R=5/2 the constant and quadratic terms give the distribution powers
(4/3)g_(5/2)(c) s^−4 + (2/3)[x²]g_(5/2)(c+x) s^−2,
and the fourth-degree term is bounded by O(1+|log|s||). A remainder O(|x|⁵) is absolutely integrable against the kernel uniformly down to s=0. For R=3/2 the constant term gives 2g_(3/2)(c)s^−2, quadratic degree gives O(1+|log|s||), and higher remainder is uniformly integrable. For exact distribution normalization, each convergent whole-line-in-x beta formula of degree j=0,2 is initially applied in (j+1)/2<Re R<(j+2)/2 with s in a bounded compact interval. This strip is absolutely integrable at the 2D origin and at x infinity. Meromorphic continuation gives equality with the original two-dimensional finite part at the specified nonresonant half-integer R; subtracting the whole-line tail outside the fixed x cutoff adds only a regular bounded function. Multiplication by g_R(c) and its indicated coefficients is legitimate as they are independent of s in this symmetric geometry. The quartic/quadratic log terms respectively are already locally integrable in two dimensions. Thus this decomposition computes the same finite part as radial cutoff in the original T, without an extra contact convention. Averaging the log remainders over y gives O(1+|log sinθ|).

The exact semicircle moments by beta continuation are FP E_μ[y^−4]=0 and FP E_μ[y^−2]=−2, using B_E((z+1)/2,3/2)/B_E(1/2,3/2) for E|y|^z. In particular the leading sin(θ)^−4 term vanishes identically, but the next sin(θ)^−2 term does not. At c=1,
[x²]g_(5/2)(1+x)=(3/32)·2^(3/2),   g_(3/2)(1)=2^−1/2,
so 6[x²]g_(5/2)(1+x)−2g_(3/2)(1)=√2/8>0. The shift c−1=O(sin²θ) changes the averaged sin^−2 coefficient only by a bounded amount. Combining all exact normalizations gives
A₀(θ)=−π Γ(3/2)/(64√2) · sin(θ)^−2 + O(1+|log sinθ|).
Therefore A₀ is strictly negative for sufficiently small finite θ.

The finite part is real analytic on this actual no-antipodal interior path by [the full-angle finite-part theory](FULL_ANGLE_ANALYTICITY_AND_MODEL_OBSTRUCTION.md). At θ=π/3 its sign is positive in the same original N4 scalar normalization. The intermediate value theorem therefore gives an actual θ∈(0,π/3) where A₀=0, without any collision, orientation switch or antipodal crossing. At that shape the physical ε^1/2 coefficient vanishes; the two direct pins remain separated and have a nonzero ordered conjugate chord. The proof gives no sign for A′(0) at the tuned θ or simplicity in θ, so it does not yet claim a first surviving ε^3/2 term at N4.

A separate [directed certificate](N4_ACTUAL_THREE_HALVES_BRANCH.md) proves the next half-power is indeed first at a root in a specific interior bracket.
