# Exact full physical digon-star profile formula without removing the root facet

Use the finite-width opposite-digon star geometry, fixed positive root height A, source divergences λ_i, orientations and parity-compatible physical labels of DIGON_STAR_EXACT_FINITE_WIDTH.md. All g at free sites may be arbitrary bounded continuous even profiles; in particular g_u(A) need not vanish. The complete original normalized inward lower chain is exactly

    K = ε_orient ∏_i λ_i
        [ 1_{k odd} g_u(0) ∏_i g_{v_i}(0)
              − g_u(A) ∏_i ⟨W_A,g_{v_i}⟩ ],

where the real probability density is

    W_A(v) = (1/(4A)) min(1,A²/v²).

This is an exact point-profile and averaged-profile relation with joint Schwinger cutoff removal, not a narrowing approximation. The multigraph and its physical labels are specific to this digon star; nothing here extends the simple K4 profile widths.

## Root-time face and exact normalization

The lower a/b faces already have magnitude 1/2 per common-sign hemisphere before adding their relative orientation (−1)^(k−1), producing the first term above. On the lower c=ε face the opposite relative orientation follows from the two inward coordinate sides of dr∧dc (with r=|u|). For fixed local angles and real Gaussian heat coordinates, change positive u to w_c=(u−A)/sqrt ε. Then u→A and v_i→A V_i/U_i. The negative u face is pushed to w_c→−∞ and contributes zero. For U_i>0 and finite w_c, the time constraints are eventually satisfied in the joint limit because all s_i=u²/U_i² are finite positive. The cutoff integrands are bounded by the product full Gaussian times the bounded profiles under this change, so dominated convergence is valid without a cutoff rate and regardless of profile support width.

For each independent pair, U_i>0 has probability 1/2. The root-time face uses the full normalized w_c Gaussian, not its half. The original real time-slot conversion 2^k thus exactly cancels the product positive-sector probability 2^-k, leaving the coefficient −1 in the common orientation. The exterior hol angles give independent uniform α_i in (0,1). Fixed root-edge bridge source transfers are invisible as before; the entire hol source dependence here is the product of the leaf λ_i.

## Universal leaf ratio kernel

At fixed α, the Gaussian U=(sqrt α w_b−sqrt(1−α) w_a)/2 and V=(sqrt α w_b+sqrt(1−α)w_a)/2 have equal variance and correlation ρ=2α−1. Their ratio V/U has the same conditional law for U>0 as its unconditional law, by the simultaneous sign flip. With independent standardized Gaussians Z_1,Z_2 that law is ρ+sqrt(1−ρ²) Z_2/Z_1, so its density is

    sqrt(1−ρ²) / [π(1+y²−2yρ)].

Average over the uniform ρ induced by α. Set ρ=cos θ. For |y|<1, expand the Poisson kernel:

    (1−2y cos θ+y²)^−1
    = [1+2 Σ_{n≥1} y^n cos(nθ)]/(1−y²).

Against sin²θ dθ on (0,π), only n=0 and n=2 survive, giving exactly π/2 before the overall 1/(2π) density factor. At y=±1 the integrals are still finite and evaluate identically; for |y|>1 factor y² and substitute 1/y. Thus the dimensionless ratio density is (1/4)min(1,y^-2), and scaling v=A y gives W_A above. The conditioned leaf ratios are independent across leaves and independent of the limiting root value, so the product of averages follows.

## Exact sign and cancellation for broad profiles

For real sources of fixed nonzero product, use the common orientation sign as reference. If k is odd, and each profile satisfies 0≤g_v(x)≤g_v(0) with all values at zero positive, the reference-normalized amplitude is nonnegative. It is zero exactly when g_u(A)=g_u(0) and all leaf profiles are constant: W_A is strictly positive on the whole line, and continuous nonconstant leaves then have strictly smaller average than their maximum at zero. If k is even, there is no a/b term and the amplitude is nonzero of opposite sign whenever g_u(A)>0 and each leaf has positive average. For general bounded real profiles the displayed product identity itself gives the exact cancellation criterion; complex amplitudes are obtained by linearity in the same profiles and sources.

For an explicit **single fixed physical assignment switching sign with a broad profile** take any odd k, center and all but one leaves constant one, and the remaining leaf profile

    g_τ(v) = 1/2 + τ[exp(−β(v/A)²)−1/2],    −1≤τ≤1, β>0.

These profiles are even, continuous and nonnegative, never requiring a shrinking support. The exact normalized bracket is τ[1−J(β)], where

    J(β)=⟨W_A,exp(−β(v/A)²)⟩
        = sqrt(π)/(4 sqrt β) erf(sqrt β)
          + e^(-β)/2 − sqrt(π β)/2 erfc(sqrt β).

The expression follows by splitting the even integral at |v|=A and integrating the inverse-square tail by parts. Its deficit is at least (1/2)(1−e^(-β)), since W_A has mass one half at |v|≥A. At β=1 the two endpoint profiles τ=±1 therefore give exact strict opposite amplitudes with magnitude >|∏λ_i|/4; τ=0 gives exact cancellation. This is a physical **profile** switch at fixed source, graph and original convention, not the unresolved source switch for a single simple K4-based label.

The check_digon_star_high_facet_profile_kernel.py replay checks the kernel and normalization arithmetic, with the time-face map and orientation inherited from the independent digon-star proof.
