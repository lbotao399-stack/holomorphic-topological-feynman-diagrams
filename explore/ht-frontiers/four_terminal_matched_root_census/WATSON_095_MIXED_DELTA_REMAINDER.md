# Exact mixed Watson derivative on a small physical box at the t=.95 seam
Author two directed exact replays EXIT0.  Fix η to the actual verified t=.95 terminal fold's η; let its margin-tight δ_f,v_f be the exact phase point from the earlier seam contraction. Allow genuine nonzero physical variations δ/δ_f∈[1−10^−12,1+10^−12], |v−v_f|≤1/5000 at this fixed η (hence ε fixed), with S=ε/(δv²) and physical z,k determined by δ,η. The actual normalized P throughout this small closed box satisfies
∂Θ∂v P∈[.059589448,.065833956],
where Θ=log(δ/δ_c)/τ with actual δ_c and τ=(δ_c/ε)^(3/2). The leading cubic's ∂Θ∂v is exactly zero, so this is a rigorous nonzero mixed effect. The order-10 exact Watson jets instead give ∂Θ∂v P_10∈[.078587293,.079417892], and its true mixed remainder ∂Θ∂v(P−P_10)∈[−.019828443,−.012753337] uniformly. Thus order 10's proved phase-only C¹ optimum at the earlier fixed δ does not provide comparable mixed agreement. This is not a mixed-η result (η remains fixed), not a large δ window, and not a Watson-branch identification.

## Exact analytic differentiation
Write D=∂/∂logδ at fixed η,v. Then S_D=−S, ξ_D=S, z_D=−δ, k_D=−ηδ/2. For N the full positive angular-to-normalized prefactor used earlier, N=96δ z²sqrt(1−q)(1−k)^3/π ·sqrt(η+1/2)δ²/sqrt ε. Therefore
g=D log N=3−2δ/z+δ(k+(1+z)η/2)/(2(1−q))+3ηδ/(2(1−k)).
With P=S H_ang/N one obtains
∂Θ∂vP = (2τS/(vN))·[(1+g)H−(3+g)S Hξ+δH_z+ηδH_k/2+S²Hξξ−SδHξz−SηδHξk/2].
This differentiation uses ∂Θ=τD at fixed η and actual δ_c; no δ_c derivative is needed because ε is fixed. To bound this signed bracket, compute exact angular phase derivative arrays at tight rational reference ξ_c for the common physical δ-box. Sum the exponential kernel at each exact q endpoint **before** enveloping in q: the actual kernels ∫x^i s^j exp(ξ_c xs)/(1−qx)^(3/2+d) are positive and increasing in q. This order prevents a false dependency blowup from enveloping every alternating term before summing. Coefficient-level polynomial combination for the full bracket preserves verified signs without guessing cancellation. Independent analytic phase Taylor remainders follow from |exp|≤1 over the negative-phase region and monomial absolute bounds W0≤80, W_q≤2000. Exact bivariate parameter scope is enforced by directed ξ h-window check.

For order 10, write angular jets a_h times S^(−(h−1/2)), h=1..10. Each a_h comes from exact small-x coefficients of U_j and (1−qx)^−3/2(1−x)^−1/2. Differentiate these polynomials with z_D,k_D,q_D, including all prefactor drift. Term h contributes τ(2h−1)(δ/ε)^(h−1/2) v^(2h−2)/N times [D a_h +(h−1/2−g)a_h]. The exact D0 constant has zero phase derivative, but actual τ and normalization are retained. Difference of independently enclosed source and jets gives the strict uniform negative remainder above.

## Pinned angular arrays for the mixed box
Takes immutable scaled_u.json. Author EXIT0; arrays printed as outward integers ×10^18, passed directly into second replay. Bound exp tail with denominator factor 2000 (q≤.94). H, H_z, H_k include angular denominator derivative polynomial. No finite difference or sampled q interpolation.
See [`watson_t095_mixed_angular_jets.py`](watson_t095_mixed_angular_jets.py).

## Directed mixed window and jet comparison
Takes same pinned input. Uses actual threshold brackets (first script of t095 actual threshold proof, reproduced in initial portion), exact angular arrays from first replay, and the chain rule above. Author EXIT0, mixed intervals ×10^9 exactly as quoted. No guessed remainder.
See [`watson_t095_mixed_remainder.py`](watson_t095_mixed_remainder.py).

### Independent replay
Use Python 3 and the same pinned `scaled_u.json` as in [the exact t=.95 continuation](TERMINAL_MINIMUM_THROUGH_T_0_95_AND_WATSON_SCOPE.md). Each linked script takes that source file as its sole positional argument. All cold runs in this bundle passed. Fixed-parameter phase results and fixed-eta mixed results do not imply an overlapping late-corner Watson identification.
