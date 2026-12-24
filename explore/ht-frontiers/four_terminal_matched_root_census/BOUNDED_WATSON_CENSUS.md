# Boxed full real-phase census in the moving refined threshold ratio window
Let ε=η−1/6→0+, δ_c exact physical D(0)=0 threshold, τ=(δ_c/ε)^(3/2), and Θ=log(δ/δ_c)/τ. For any fixed bound |Θ|≤M and sufficiently small ε (depending on M), the **entire finite real phase axis** consists of exactly:
- Θ≤0: one simple negative root and one simple old positive root.
- 0<Θ<Θ_f(ε): two simple negative roots and one simple old positive root.
- Θ=Θ_f(ε): one genuine negative double root and one simple old positive root.
- Θ>Θ_f(ε): just the one simple old positive root.
Here Θ_f is the [physical Watson-window double fold](WATSON_FOLD.md), Θ_f∼16Γ(3/2)/(81√3). The statement includes arbitrarily small moving positive Θ. It does NOT cover unbounded Θ, including the exact nominal ratio δ=L_c r_ε (which differs from δ_c by much more than τ). It assumes no global physical curvature outside the tested phase windows.

## Positive and small/moderate negative completeness
The bounded Θ band implies λ=δ/r_ε→L_c and ℓ=log(L_c r_ε/δ)=O(r_ε/ε²) by the corrected threshold drift. On every compact original phase interval the matched profile is positive: its bracket at L_c is K_match(ξ)−K_-<0 for each finite ξ, and B<0. On all remaining positive phases the [positive bridge](POSITIVE_BRIDGE.md), compact scaled positivity, and uniform old-root/far-right theorem leave exactly one old positive simple root.

For negative phase S=−ξ in X≤S≤ε^−2, use raw-H-normalized finite parts. The bracket is ℓ−[K_-−K_match(−S)] plus an error which is exponentially small after dividing by B even at S=ε^−2 (polynomial finite-part losses only). The exact Watson deficit K_-−K_match(−S) is bounded below by c S^−3/2 for S≥X large fixed, hence ≥c ε³. It dominates ℓ and the error. Thus the bracket is strictly negative and H>0 on this entire moderate negative interval.

## Before the core and inside it
Put S=−ξ, σ=δ S/ε, v=σ^−1/2. In ε^−2≤S≤c ε/δ, apply the homogeneous origin Watson expansion. Normalize W=S e^−S G_phys by √a ε√δ/2. The leading positive term is Γ(3/2)S^−3/2. Its negative d correction is relatively O(δ S/ε), while |D0| after normalization is O_M(τ), relatively O_M((δ S/ε)^(3/2)). Higher moments and the far cutoff remainder are uniformly smaller, since S≥ε^−2 and log(1/δ)∼1/(6ε). Choose c>0 sufficiently small depending on M, yielding strictly positive phase sign before the compact Watson core.

On each fixed compact σ core use the verified mixed C² cubic comparison: in v, normalized P=Θ/2−(4η/3)Γ v+(Γ/2)v³+O_C²(δ_c/ε²), Γ=Γ(3/2), so strict convexity holds throughout any fixed positive v interval. Choose c sufficiently small to have positive v derivative at v=1/√c and positive value there. At a sufficiently large σ cutoff C_i, v=1/√C_i has negative derivative. The stationary value is strictly increasing in Θ on the core (partial Θ derivative positive), and the only stationary zero is the prior actual fold.

## Deep negative interval and the Θ=0 boundary
For S≥C_1 ε/δ, choose C_1 large fixed. The exact cutoff expansion and its derivatives give W(S)=D0+dΓ S^−1/2+e_1 Γ(5/2) S^−3/2+O(√δ S^−5/2), with negligible exponential cutoff losses. Its S derivative has leading −dΓ S^−3/2/2>0. The e_1 term is relatively O(ε/(δ S))≤O(1/C_1), the remainder relatively O(1/(δ S²))≤O(δ/ε²), so W is strictly increasing throughout this unbounded interval and tends to D0. All estimates are at fixed ε and Θ with uniform constants. D0 has exact sign Θ by the audited threshold monotonicity.

Choose κ>0 sufficiently small depending on C_1, so at S=C_1 ε/δ the normalized cubic (and actual W) is negative for all Θ≤κ in the bounded band. The compact core has opposite signed faces and strict convexity, hence exactly one simple root. For Θ≤0, W starts negative and increases to D0≤0, so has no deep zero. For 0<Θ≤κ, W starts negative and increases to D0>0, so has exactly one deep simple zero. This handles tiny positive Θ without pretending C¹ convergence on fixed σ resolves the escaping root.

For Θ≥κ use a separately larger C_2 so D0 dominates d and e at S=C_2 ε/δ uniformly, yielding positive face. Beyond it W is increasing, so no deep zeros. The compact core has positive faces, a unique stationary min, and the audited monotone min-value condition gives exactly two simple / one double / none before / at / after Θ_f. The two cases agree at κ. These windows, with the earlier moderate and positive estimates, exhaust all finite ξ under bounded Θ.

## Uniform asymptotic of the root escaping farther as Θ→0+
This is a stronger audit of the small positive Θ case. Normalize W by √a δ²/√ε and express it in v for 0<v≤1/√C_1. The exact same Watson expansion has
W/(√a δ²/√ε) = (Θ/2)[1+O(δ/ε²)] − (4η/3)Γ v[1+O(δ)] +(Γ/2)v³[1+O(δ/ε)] + O((δ/ε²)v⁵).
The first v derivative of the last error is O((δ/ε²)v⁴): log-S differentiation of the Watson error preserves its order and ∂v=−2S/v ∂S. Exponential cutoff losses meet the same power bound uniformly all the way to v=0 since S=ε/(δ v²), and affine constants grow at most polynomially in δ^-1. Crucially, the D0 error is relative to Θ, even if Θ is arbitrarily small, by integrating the uniform exact endpoint slope from the exact δ_c before multiplying by its positive factor. Thus for Θ→0+ the unique far zero satisfies
v_far = [3/(8η Γ(3/2))] Θ [1+O(Θ²+δ/ε²)],
with a strictly negative first v derivative bounded away from zero. At Θ=0 it exits the finite-phase axis at v=0 only (the other negative root remains finite in σ). This quantitative local escape is consistent with, and sharper than, the uniform deep monotonicity.
