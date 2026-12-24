# Positive collision-root escape at b↓1: the exact Bessel scaling constant

This theorem concerns the **regularly normalized analytic t=1 collision fiber** of the corrected physical four-terminal coefficient, not the directly coalesced graph or the joint t→1, b→1 physical limit. Let ξ_+(b) be its unique real root, positive for b sufficiently close to 1. Then
`((b−1)/(2b)) ξ_+(b) → X_* >0`
as b↓1, where X_* is the unique positive solution of
`(X_*−1) K_0(X_*/2) + X_* K_1(X_*/2)=0`.
Here define K_ν(a)=∫₀^∞e^(−a cosh v)cosh(νv)dv. Numerical diagnostic X_*≈0.1953036228575, so ξ_+(b) diverges as about 0.3906072457/(b−1). The numerical value is illustrative; the limit and unique characterization are analytic.

## Exact scalar equation from the collision density

Put q=(1+1/b)/2 and ε=1−q=(b−1)/(2b). The preceding collision density proof gives
`ρ(y)/g = M(q)[2q m(q)−1]/4 − (1/(4π))∫₀ʸ √[x(1−qx)]/(1−x)^(3/2) dx`,
where g=(1−1/b)^2(1+1/b)>0, M is the normalized tilted arcsine mass and m is the corresponding mean. Integrate this density against e^(ξy) and exchange the two ordinary integrals. At a positive-phase zero, after dividing by ∫₀¹e^(ξy)dy, the exact equation is
`π M(q)[2q m(q)−1] = I_ε(ξ)`,
`I_ε(ξ)=∫₀¹ √[(1−y)(y+ε(1−y))] y^(−3/2) (1−e^(−ξy)) dy / (1−e^(−ξ))`.

Write the two usual elliptic angular integrals as K(q)=∫₀^(π/2)(1−q sin²θ)^(−1/2)dθ and E(q)=∫₀^(π/2)(1−q sin²θ)^(1/2)dθ, distinct from the Bessel K_ν above. The substitution x=sin²θ gives πM(2qm−1)=2K(q)−4E(q). As ε→0, this is `log(16/ε)−4+o(1)`. For a direct proof of the constant, r=cos θ converts K to ∫₀¹[(1−r²)(ε+(1−ε)r²)]^(−1/2)dr. Replacing the second factor by (ε+r²)^(−1/2) costs O(ε log(1/ε)) by a uniform relative estimate. Subtract the elementary arsinh integral, leaving `∫₀¹[(1−r²)^(−1/2)−1]dr/r=log 2` by dominated convergence. E tends to 1.

## Matched positive phase

Evaluate at ξ=X/ε for any fixed X>0. First subtract the ε=0 integrand with the same ξ. The baseline integral is
`log ξ + γ + 2 log 2 − 2 + o(1)`,
by substituting ξy in the (1−e^(−ξy))/y piece and using `∫₀¹[√(1−y)−1]dy/y=2log 2−2`. Here γ is the Euler constant, equivalently the constant from the elementary exponential-integral limit. In the difference, y=εu yields the finite limit
`D(X)=∫₀^∞ [√(1+1/u)−1] (1−e^(−Xu))du/u.`
The full transformed difference integrand is dominated by the displayed nonnegative integrable function, since the extra factor √(1−εu)≤1 and the numerator inside the radical is 1−εu≤1 on its support. Near zero the majorant is O(u^(−1/2)), and at infinity O(u^(−2)). The denominator 1−e^(−X/ε) changes only o(1). Hence the limiting scalar balance is
`log X+D(X) = log 4 − 2 − γ.`
The left side is continuous strictly increasing, tending to −∞ as X↓0 (D→0) and to +∞ as X↑∞. Its unique X_* brackets the true scaled zero: for any 0<X_<X_*<X^+, the two asymptotic test phases X_/ε and X^+/ε give opposite strict signs for all sufficiently small ε. By the already proved unique collision root, this proves convergence without assuming a priori bounds on the scaled root.

## Bessel reduction

Differentiate D under its convergent integral and put u=sinh² v. This gives
`D′(X)=e^(X/2)[K_0(X/2)+K_1(X/2)]/2 −1/X`.
Indeed cosh(2v) appears in the exponential, and the e^(−2v) term splits into cosh(2v)−sinh(2v); the latter integrates elementarily. Differentiating the defining Bessel integrals and integrating one derivative in v verifies
`d/dX { e^(X/2)[(X−1)K_0(X/2)+X K_1(X/2)] } = (log X+D(X))′`.
The integration constant follows from K_0(a)=−log(a/2)−γ+o(1) and aK_1(a)→1 as a↓0. These two estimates also follow directly from the defining integrals by putting r=e^v and comparing with the corresponding exponential integrals (for K_0 the error is O(a)). Thus the unique scalar balance is precisely the stated Bessel zero.

Only predecessor: exact normalized collision density and its C_coll formula in [the collision density and collar proof](COLLISION_DECREASING_DENSITY_AND_UNIFORM_COLLAR.md). No identification with the finite-t small-ratio joint layer is made.
