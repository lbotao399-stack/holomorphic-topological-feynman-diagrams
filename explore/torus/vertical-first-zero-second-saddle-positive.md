# Explicit unique-vertical first-order zero: the next shell coefficient is strictly positive

Fix Q=[[1,−5/8],[−5/8,4]], with t=√detQ=√231/8 and shortest dual λ=1/t. Then for the same real-average lateral Laplace reconstruction,
D_Q(ρ)−ρ²F_med(ρ²) ∼ (π√t/4)[137327/426888 + (116/160083)(4π)²] ρ^(5/2)e^(−2π/(tρ)) >0.
The earlier ρ^(3/2) coefficient is exactly zero, but the first shell survives at the next algebraic power. This is a fixed-shape result. All longer reciprocal modes remain at a strict exponential gap, and m2 is included below.

## Universal second-order formula when first moments are nonzero
Use the triple massive denominator split, normalized phase-weighted simplex brackets, ξ=2π/(tρ), κ=ξρ=2π/t, center c̄ and variance V. Let H denote the smooth multiplier of the group and evaluate all its derivatives at w=(−i,0). For a fixed shifted mass M=√(1+ρ²V) the common triple Fourier envelope is π√(π/2)ξ^(3/2)M^(−5/2)e^−ξM/4. Its first correction operator on the multiplier is
L₁(H)=(15/8)H+(3i/2)H_x+H_yy/2
at M=1. The 15/8 is the standard K₂ first coefficient; the x moment follows from i(∂ξ+M) on the radial Fourier kernel, and the y² moment from −(1/ξ)∂ξ, giving M/ξ. The latter two reproduce these coefficient values with the convention exp(−iξx).

When the unweighted phase average vanishes, all second-order terms independent of simplex weights disappear. The weighted second ξ⁻² coefficient is therefore
(κ²/2) E[c̄ᵀ Hess H c̄] + (κ³/2) E[V∇H·c̄] + (κ⁴/8)H E[V²]
−κ²[5H/4+i H_x/2+L₁(H)/2] E[V] −κ E[∇L₁(H)·c̄].
The fourth term tracks the M^(−5/2) envelope and the evaluation point −iM as well as the variance times the first correction; the last term tracks translating L₁. These terms are necessary because the individual center and variance first moments here do not vanish even though the two groups' first coefficients cancel. Formula follows by multiplying e^−ξ(M−1), M^(−5/2), the Taylor of H at (−iM,0)−ρ c̄, and ξ⁻¹L₁ of the shifted multiplier. Fixed-saddle analytic contour and Gaussian expansions have uniform remainders over the compact simplex as in the previous diagonal proofs.

## Exact arithmetic at the frozen shape
In vertical orthonormal coordinates sources are a=(t,3/8), b_source=(t,−5/8), d=(−3/(8t),1), with group labels 1,±1. The multiplier can be written H_I=−2(c₀ x²+c₁ xy+c₂ y²)/[s(s+4)], where c₀=−3/8, c₂ is the paired transverse source component, c₁/t=1−(3/8)c₂/t². The exact rational replay hepp_HT_torus_vertical_zero_second_saddle_replay.cjs/.json integrates the phase moments as Laurent polynomials in (4πi)^−1, taking longitudinal centers tX and transverse centers Y/8 with integer transverse labels 3,−5. It then substitutes the displayed universal formula with exact derivatives. For audit,
5H/4+iH_x/2+L₁(H)/2=−9c₀/8+c₂/3,
(L₁(H))_x=i(103c₀/54−8c₂/9), (L₁(H))_y=−(35i/12)c₁.
The resulting relative m1 second coefficient (sum of both triple groups) is
25799/47432 + (116/160083)(4π)².
Here the first group's constant is −65719/1707552 and its (4π)² coefficient is 59/160083; the second group's are 142069/243936 and 19/53361. These exact values retain the finite phase-variance terms that cannot be dropped at this selected locus.

The m2 simple-pole multiplier is H₀=(d·e)((a+b_source)·e)/27=−1/36, e vertical. In relative triple units this subtracts 2/9, leaving the coefficient stated at top. The per-vector Fourier envelope at this order is (π/4)√(π/2)ξ^−1/2 e^−ξ; sum the two reciprocal vectors and multiply by ρ² to obtain π√t/4. The reciprocal vertical pair is strictly shortest as shown in the general selection note; all higher shells and m≥3 are exponentially smaller. The exact Abel center and massless-vs-lateral matching already proved transfer the coefficient to the full actual-minus-median correction. No moving-shape scaling or other cancellation-locus point is inferred here.
