# Intermediate matching for the physical negative phase branch below the refined threshold
Let ε=η−1/6→0+, δ_c the exact physical D(0)=0 threshold, τ=(δ_c/ε)^(3/2). For δ<δ_c put Δ=log(δ_c/δ)>0 and S0=(Γ(3/2)/Δ)^(2/3). If τ≪Δ→0, then there is one simple negative physical root on every fixed multiplicative window around S0 for S=−ξ, with S/S0→1. This covers the intermediate gap between fixed-Θ refined Watson and algebraic undershoot. The proof matches the local branches where estimates overlap; no all-real-phase assertion.

On the resolved intermediate subwindow τ≪Δ≤ε², put u_0=(δ/ε) S0→0. The actual root has
S/S0=1+1/S0−(16η/9)u_0+O(S0^−2+u_0²+δ/ε²).
In particular, if Λ=(δ/ε)S0²→λ∈[0,∞), then S−S0→1−(8/27)λ. This finite shift retains both the +1 from the ordinary Watson next moment and the negative correction from the very-far square-root density term. Only fixed multiplicative root windows are used.

## Full homogeneous density jet and Watson expansion
The pinned algebra gives the entire first δ polynomial in Z at b=(1−δ)^−1,t=(1−ηδ)/(1+ηδ):
Z=32 δ x(6η−1)(x−1)^5+O(δ²).
On x≤1/2, den/δ tends to 384(x−1)^5 and L(x)∼(1−x)/(aδ), a=η+1/2. Therefore the regular derivative R=x^(1/2) D′ has
R=√(aδ)[ε x/(2(1−x))+δ R_rem(x)]
with R_rem uniformly smooth with all fixed x derivative bounds on this cutoff. Its value at 0 is −2η/3+O(δ) from the independent exact Z(0) jet. Thus
D−D0=√(aδ){ε[x^(3/2)/3+x^(5/2)/5+O(x^(7/2))]+δ[(-4η/3+O(δ))x^(1/2)+O(x^(3/2))]}.
This expansion is uniform across the entire cutoff. Inserting into the already justified left Laplace cutoff and dividing S e^−S G_phys(−S) by √a ε√δ/2 gives, with C=Γ(3/2),
−Δ[1+O(δ/ε²)] + C S^−3/2[1+3/(2S)+O(S^−2)]
−(8η/3)C (δ/ε) S^−1/2[1+O(δ)] + O((δ/ε) S^−3/2)
plus exponentially small cutoff/affine terms. The D0 estimate is from integrating the exact physical threshold derivative around δ_c; it holds relative to Δ even for exponentially small Δ. The Watson remainder and first log-S derivative have matching orders by exponential moments. The positive coefficient 3/2 comes from Γ(7/2) times the x^(5/2) density coefficient. For Δ≤ε², S≈S0≥c ε^−4/3; thus cutoff terms polynomial in δ^−1 and S are still exponentially negligible even relative to Δ and its relevant small correction scales, since log(1/δ) is of order 1/ε.

On the scale x_S=S/S0 in a fixed compact interval around 1, divide by Δ and use u_0=δS0/ε. The bracket becomes
−1+x_S^−3/2[1+3/(2S0 x_S)]−(8η/3)u_0 x_S^−1/2+O(S0^−2+u_0/S0+δ/ε²).
All errors have the same first log-S derivative bound. Under Δ≫τ, u_0→0 and opposite faces plus the derivative sign yield exactly one simple root in each fixed multiplicative window. Taylor inversion around x_S=1 gives the stated shift, absorbing u_0/S0 by S0^−2+u_0². If Λ is bounded the remaining S-scale error vanishes: S0 times δ/ε²→0, S0 u_0²=Λ²/S0→0.

## Patching the adjacent regimes
For Δ≥ε² tending to zero, use the already proved algebraic undershoot finite-part root theorem with ℓ=log(L_c r_ε/δ)=Δ+O(r_ε/ε²)∼Δ. Its unique-window root converges relatively to the same S0. Along Δ~ε² both statements apply and identify the same physical root by uniqueness in overlapping fixed multiplicative windows. Towards the other end, the refined Watson comparison holds for κ=Δ/τ in any bounded interval around any sufficiently large fixed K. Its simple cubic zero at Θ=−κ obeys σ/(C/κ)^(2/3)=1+O(κ^−2/3), directly balancing its cubic and constant terms. The intermediate estimate above also gives unique-window signs and simplicity already for Δ/τ≥K large fixed, by choosing K so u_0 is sufficiently small; it does not assert relative convergence to one for κ fixed. On κ∈[K,K+1] the two local controls therefore identify the same physical branch. No root continuation is inferred by crossing an uncontrolled phase region.

## Pinned symbolic identity
Checks prefix only, no density dispatch. Independent exact replay passed.
Run [the exact replay](check_jet.py) as described in [the audit index](README.md).
