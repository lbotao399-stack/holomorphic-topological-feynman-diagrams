# Complete finite thresholds for one outlier in an odd parallel worldline graph

Let m=n+1≥3 be odd, n even, with one heat time t and n unit heat times. Mark the t edge. With unit Gaussian Z and F_a(z)=2Φ(√a z)−1, the mass is M_n(t)=2^(−n)E[F_t(Z)^n], initially t>0. This is the same oriented two-vertex graph as the two-profile audit, but now no factor F₁ or sign is needed because n is even.

## Exact density representation and all finite branch points
Put a=(n+1)/2. From F_t(z)=√(2/π)√t z∫₀¹e^(−tz²v²/2)dv, performing the half-line Gaussian integral gives
M_n(t)=Γ(a)t^(−1/2)/π^a ∫₀^n ρ_n(q)(q+1/t)^−a dq,
where ρ_n is the probability density of the sum of n squares of independent uniform [0,1] variables. The prefactor differs by a factor two from the tied-pair sign component normalization, since the valence differs by one. Continue through upper Im t>0. Put x=−1/t, and near the knot x=j set z=j−x=j+1/t, on the lower z-half-plane.

As in the odd two-profile audit, inclusion-exclusion in squared coordinates w_i=v_i² gives on each q=j, j=1,...,n, a new one-sided density onset d_j(q−j)^β_j[1+O(q−j)], β_j=(n+j)/2−1, d_j=(−1)^j binomial(n,j)2^(−n)π^((n−j)/2)/Γ((n+j)/2), plus locally analytic functions. This formula does not require n odd. Indeed the shifted simplex exponents are 0 on the j shifted w_i and −1/2 on the remaining coordinates; at the upper endpoint j=n extend the density as zero above support as guaranteed by inclusion-exclusion. The density is analytic between consecutive integers.

The local beta finite part yields at each x=j the leading nonanalytic term
[−i(−1)^j binomial(n,j)√j /(2^n π^((j+1)/2))] H_((j−1)/2)(z),
where H_p(z)=Γ(−p)z^p for p noninteger, and H_p(z)=(−1)^(p+1)z^p log z/p! for nonnegative integers, up to analytic background. This follows from integrating the onset against (q−x)^−a, multiplying by Γ(β_j+1)/Γ(a) and the original prefactor at t=−1/j (t^(−1/2)→−i√j). All coefficients are nonzero. Therefore every finite t_j=−1/j survives: odd j gives an integer power (j−1)/2 times log, even j gives half-integer power (j−1)/2. No possible leading cancellation arises because only the j-th onset starts there and earlier density pieces are analytic on that chart. The integral is locally continued by contour deformation at all non-knot interior points of the density support, and is holomorphic off that support for the chosen branch. The origin t=0 is itself regular, with leading term 2^(−n)(2/π)^(n/2)(n−1)!! t^(n/2), since n is even; the Taylor radius at the origin is 1/n by Gaussian domination and the genuine nearest t=−1/n threshold.

## Endpoint at infinity and independent exact derivative recursion
Writing w=1/t and subtracting the dominated-convergence limit yields
M_n(1/w)=2^(−n)−[2^(1−n)√w/√(2π)] ∫₀∞ [1−F₁(x)^n] e^(−w x²/2) dx.
The integral is holomorphic for Re w>−1 by Gaussian-tail domination, and its value at w=0 is strictly positive. Thus infinity is a genuine nonzero square-root deficit in w, no logarithm, and becomes removable in √w. The Taylor radius of the deficit divided by √w is exactly 1 via the logarithmic t=−1 threshold.

A direct Gaussian integration by parts gives the recursion, with M₀=1,
M_n'(t)=n(n−1) M_(n−2)(t/(1+2t)) / [4π(1+t)√(1+2t)].
Proof: differentiating contributes 2^(−n)n/√t times ∫ z F_t^(n−1) φ(z)φ(√t z) dz. Move z into differentiation of the Gaussian product and transfer to F_t; the derivative 2√t φ(√t z) then gives a new Gaussian measure of variance 1/(1+2t), normalization 1/[2π√(1+2t)], and expectation 2^(n−2)M_(n−2)(t/(1+2t)). The recursion reproduces the n=4 known arcsine derivative and independently checks the first two numbered knots: at t=−1, the transformed argument returns to 1 on the upper sheet, with M_(n−2)(1)=2^(2−n)/(n−1), giving logarithm coefficient −i n/(2^n π); at t=−1/2 the transformed argument reaches infinity and gives the square-root coefficient n(n−1)2^(2−n)/(π√2) in (t+1/2)^(1/2), consistent with the density coefficients after converting z. At positive infinity it yields deficit coefficient n(n−1)M_(n−2)(1/2)/(2√2π) in √w, equal to the integral formula after two ordinary integrations by parts.

## Unit labels and scope
Each individual unit-edge mark has U_n(t)=[2^(−n)−M_n(t)]/n, since the total mark sum is the jump of the product of all m primitives, namely 2^(−n). Hence every listed threshold survives in every individually marked profile; the coefficients are −1/n times those of M_n for unit marks. A weighted sum with weight a_t for the outlier and total weight a_1 over unit marks cancels branching exactly when a_t=a_1/n, in which case it is constant. This classifies this one-outlier family and its principal analytic endpoint geometry only, not numerical period arithmetic or other graph topologies.

The Gaussian derivative and the recursion were separately replayed at n=2,4,6,8 and matched to more than 39 decimal places. The [tied-pair classification](WORLDLINE_ODD_TWO_PROFILE_THRESHOLDS.md) uses the same cube-square density with a distinct correction term.
