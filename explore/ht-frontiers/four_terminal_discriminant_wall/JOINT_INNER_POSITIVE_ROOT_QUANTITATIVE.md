# Quantitative actual positive-phase root in a joint approach to λ=1/3

Write b=1+h, t=1−λh, λ=1/3+ε with ε>0. The positive-phase Bessel layer has the additional exponentially small scaled root from the preceding proof. That becomes a genuine jointly approaching **actual finite-pin** simple root under the explicit sufficient hierarchy
`h/[ε exp(−1/(3ε))] → 0` as ε↓0.
Its actual phase obeys
`h ξ_inner ∼ 6 exp(−γ−9/4) exp(−1/(3ε))`.
This is local existence, simplicity, and matched location of this root. It does not assert the absence of additional real zeros, does not cover the crossover when h is comparable to the exponentially small scale, and is not about negative phase.

The new exact algebraic fact is that all corrected normalized U_j and their first z and k derivatives are identically zero as polynomials in x at z=1,k=1/2. Equivalently, in the exact finite shifted polynomial U_j(1−hu,1−hZ,1/2−hK), a monomial h^r u^m can only occur when r−m≥2. The prior check also gives r≥j+3, with leading m≤j+1. The standalone order-two replay verifies the vanishings by exact symbolic evaluation (the j=3 polynomial actually vanishes to order at least four in pin variables, not needed).

Let Φ(X,λ) denote the exact positive-phase layer in the preceding proof, and let Φ_h=h^(−3)e^(−X/h)F_s(X/h;1+h,1−λh). For λ near 1/3 and h≤X≤X₀<1, the same endpoint expansion yields uniform bounds with constants c,C>0:
`|Φ_h−Φ|≤C h X^(−2)+C X^(−1)(1+|log X|)e^(−cX/h)`,
`|∂_X(Φ_h−Φ)|≤C h X^(−3)+C X^(−2)(1+|log X|)e^(−cX/h)`.

Here is the explicit source of the powers. With x=1−hu, v=1−hw, the common real weight away from the negligible x<1/2 endpoint is bounded by a constant times u^(−1/2)(1+u)^(−3/2)e^(−cX(u+w)). A monomial u^m in its u integral costs O(1), O(1+|log X|), or O(X^(1−m)) for m=0, m=1, or m≥2, respectively. The w integral costs O(X^(−1)). For any non-leading term h^(r−j−3)X^j u^m with m≥2, use h≤X and r−m≥2 to bound the integrated loss by h X^(r−m−4)≤h X^(−2); the m=0,1 cases are weaker. The coefficients of the leading terms change by O(h) because Z and K tend smoothly to 1 and λ/4.

Changes of x^(−1/2), v^j, the tilted denominator, and the exponential are bounded by factors C h u, C h w (this term is absent for j=0), C h, and C h X u w, respectively, times an exponential e^(−cX(u+w)). Using the leading degree m≤j+1 gives the same h X^(−2) bound. In the possible m=1 logarithmic angular term j≥1 supplies an extra X; for the exponential term the additional u already removes that logarithm. Differentiation in X adds at most one further X^−1 after integration: a polynomial derivative or one more u or w. The physical strip x<1/2 and the omitted limiting regions u>1/(2h) or w>1/h have exponential cost e^(−cX/h). Their polynomial factors in X/h can be absorbed by decreasing c. This proves the two displayed estimates, keeping the harmless logarithm for the limiting angular cutoff.

At the inner layer root X_in(λ), take a fixed small relative bracket X=(1±r)X_in. The preceding exact Bessel analysis gives opposite sign margins of order ε/X_in for Φ at its faces and a positive derivative of order ε/X_in² throughout the bracket (for sufficiently small fixed r). This follows from E increasing with slope asymptotic to 2ε/Y there, and from the positive prefactor e^(Y/2)/(πX). The displayed errors are smaller than these margins when h/(ε X_in)→0. Indeed |log X_in| is of order ε^−1, so the exponential tail errors also vanish relative to the margins. Hence the physical profile has a simple root in every such sufficiently small relative bracket, proving the matched location. The limit λ→1/3 gives α→2/3, so dividing the inner Y constant 4 exp(−γ−9/4) by α gives the stated 6 exp(−γ−9/4).

Exact symbolic order-two replay: [pin-order checker](verify_joint_inner_positive_root_order_two.py). Predecessor: [exact joint layer](JOINT_SMALL_RATIO_POSITIVE_PHASE_BESSEL_LAYER.md) and its exact homogeneous coefficient replay.
