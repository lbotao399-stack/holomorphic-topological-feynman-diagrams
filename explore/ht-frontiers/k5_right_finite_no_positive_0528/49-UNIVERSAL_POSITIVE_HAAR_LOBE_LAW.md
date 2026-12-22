# Universal positive-Haar lobe probability and shear tail

Use the same actual prephase signed radial-Haar density and exact local two-threshold shape theorem, near the right K5 onset. For any active local chart (or its exact axial-swap pair), restrict the ACTUAL positive Haar mass to that chart and normalize it to probability. No normalization of the underlying density is invented: this is a conditional probability computed from the already pinned physical carrier. Any common source-only phase cancels.

For the current shape, write τ=v² and τ_c>0 for the maximal positive cutoff of that branch. Use the analytic angular Morse deficit coordinate ξ so U=M(r,e,γ,τ)−ξ² exactly; then M is positive for 0≤τ<τ_c and equals a(r,e,γ,τ)(τ_c−τ) with a>0 analytic. Define
    T=τ/τ_c,     X=ξ/√M(r,e,γ,τ).
T lies in [0,1] and X in [−1,1]. In the limit of small positive branch detuning, the joint law converges in total variation to independent
    T ~ Beta(3,5/2),     f_X(x)=3(1−x²)/4.
The convergence is O(sqrt(detuning)) on the signed angle chart; it improves to O(detuning) after squaring X or marginalizing over the angular sign.

## Proof using the actual physical carrier

The exact onset carrier, with spectator integrated (allowed because the signed axial factor is independent of positive spectator coordinate), is τ² A(shape,τ,ξ) [M−ξ²]_+ dτ dξ in the local Morse chart, with A positive analytic and smooth through τ=0. Substitute τ=τ_c T and ξ=√[a(τ_c−τ)] X. The density in T,X, up to its total coefficient τ_c^(9/2), is exactly
    T²(1−T)^(3/2)(1−X²) · a(shape,τ_c T)^(3/2)
       · A(shape,τ_c T, √[a(shape,τ_c T)τ_c(1−T)] X).
For the current shape compare the last two factors to a(shape,0)^(3/2) A(shape,0,0)>0. Smoothness and local compact bounds make their relative error O(√τ_c) uniformly up to the boundary, independently of how the other branch detunes. Normalize to obtain O(√detuning) total variation. Summing the last factor at ±X cancels the term linear in ξ and gives O(τ_c) uniformly for the angle-squared and shear marginals. The additive measure transformation is exact in the physical Fermi variable; the prior seed-vs-actual analytic Jacobian is included in A. Different choices of orientation of ξ change only the sign of X. A source-only phase changes neither law nor the Fermi shear coordinate.

In energy-budget coordinates, (T,(1−T)X²,(1−T)(1−X²)) is Dirichlet(3,1/2,2) in the limit. Thus the mean fractional shear, angle deficit, and remaining score budgets are respectively 6/11, 1/11, and 4/11. Equivalently the last component is the limiting normalized positive score U/M(shape,0). The Beta law places its T-density mode at 4/7 (or v/v_c density mode at squared ratio 5/8); this is a probability-marginal mode, not the pointwise raw density maximum or marked-score peak, which involve different weights.

## Invariant shear tail and moments

The exact finite transverse relation is |λ|=1/v−v. With v_c=√τ_c,
    |λ| v_c = T^(-1/2)−τ_c sqrt(T).
Hence it converges in law to T^(-1/2), supported on [1,∞). Its limiting upper tail is asymptotic to (105/16)L^−6 as L→∞, because B(3,5/2)=16/315 and the T density starts with (315/16)T². Every real moment q<6 converges to
    E[(|λ|v_c)^q] → B(3−q/2,5/2)/B(3,5/2);
examples q=1,2,4 are 945π/2048, 9/4, 63/8. Uniform domination follows from bounded analytic amplitudes times T² near zero; for negative q the normalized shear is bounded away from zero on a small active lobe. All q≥6 moments diverge already for every fixed sufficiently small active detuning within its positive chart: T→0 remains positive in the angular interior, A stays positive, and the lower T² density makes integral T^(2−q/2) diverge. Thus the sixth-moment threshold is not an artifact of interchanging a limit and an unbounded observable. This is a statistic of conditional positive Haar mass, not the signed Haar integral or the Haar measure alone.

## Two-branch combination

Under small unequal-leg comparable detuning, condition on each active angular family and rescale by that family's own physical cutoff. Both conditional laws converge to the same Beta/Dirichlet limit, so the common rescaled shape is universal, while the mass branching probabilities are the earlier two-threshold fractions ∝(ζ±1)_+^(9/2). Exact axial swap makes the two copies within a family equal. When only one family is active it carries the whole positive probability. No law is defined on inactive sides with zero positive mass.

Dependencies: exact physical carrier and τ² Morse integration, already staged in ht_k5_right_onset_actual_positive_haar_mass_20261222.md and [the exact Haar carrier](29-POSITIVE_HAAR_REGULARITY.md), and earlier unequal-leg branch continuation. No new quadrature.


Run `python 50-check-positive-lobe-law.py` for the exact limiting normalization and shear moments. The angular variable is the scaled Morse coordinate, not the original angular density without its Jacobian.
