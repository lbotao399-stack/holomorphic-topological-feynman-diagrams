# Phase-invariant comparison of the actual signed and positive Haar masses

In the equal-opening, unequal-leg family a_±=(r±e)e^(±iπ/4), let S=I_s<0 be the signed full Haar mass near the right onset, P_+=I_+ its positive part, and M=I_++I_- the total variation of the same signed density. Define
    J=P_+/(-S),   P=P_+/M,   B_s=S/M .
Because M=−S+2P_+, identically
    P=J/(1+2J),   B_s=−1/(1+2J),   1+B_s=2P.
All three quantities are invariant under any common positive source-only phase or shape normalization, even if that phase depends on both r,e. No such external phase is assumed below. Quantitative negative S and exact prephase P_+ coefficients enter only through ratios.

## Critical shape slice: no quadratic balance response

At fixed r=r_*, exact two-branch shape formula gives P_+=t^(9/2)D(t), t=|e|, D positive analytic with D(0) in (1.96539e−6,1.96547e−6). Meanwhile S is even analytic and S_*<0; its nonzero quadratic prephase response is irrelevant after taking the ratio. Thus J=t^(9/2)A(t), A(t)=D(t)/[−S(r_*,t)] analytic, with
    .12382448 < A(0) < .12382974.
The phase-free normalized signed balance satisfies 1+B_s ∼2A(0)t^(9/2), coefficient in (.2476489,.2476595), and is C^4 but not C^5 across e=0. In particular it has zero first and second shape derivatives there, unlike the raw prephase signed mass Hessian. Expanding the exact ratio,
    P=t^(9/2)A(t) −2 A(0)^2 t^9 + O(t^10),
with the first integer-power normalization correction coefficient strictly negative, in (−.0306677,−.0306650). The half-integer sequence in t^(9/2)A(t) is retained rather than truncated in this expression, so several earlier half-integer terms may occur. This integer correction is forced by total variation normalization, not a new contribution to the Haar integral.

Along the moving first-onset crease r=r_c(e) all finite placements are nonpositive and P_+=0. There J=P=0 and B_s=−1 exactly, even though the raw prephase signed observable evaluated along that crease has a linear |e| kink. Thus the crease kink is not a feature of this phase-invariant cancellation fraction.

## Above onset and exact two-edge scaling

For fixed δ=r−r_*>0 sufficiently small and e near zero, P is real analytic and even in e, so its first derivative vanishes. Its leading second derivative is positive:
    ∂_e² P(r,0) ∼ [2 C_pair,* (63/4)c²/(-S_*)] δ^(5/2),
with coefficient in (2.19823,2.19831). Indeed the numerator Hessian gives order δ^(5/2), whereas any contribution involving S_ee and multiplication by the numerator itself is O(δ^(9/2)); the nonlinear rational denominator likewise only changes higher order. Expressed in the intrinsic signed threshold half-splitting coordinate σ, the relative susceptibility (∂_σ² P)/P ∼ (63/4) δ^−2 is independent of the choice of leg-split parameter and external phase.

With exact mean m and absolute threshold half-splitting d, set r=m+dζ. Then
    P(r,e) / [(C_pair,*/(-S_*)) d^(9/2)]
      → (ζ+1)_+^(9/2)+(ζ−1)_+^(9/2)
uniformly on compact ζ intervals, including both edges. The leading radial fraction at e=0 has coefficient C_total,*/(-S_*)∈(.088218,.088221) times δ^(9/2). This is a normalized, phase-insensitive comparison of signed and positive Haar observables; it is not a statement about the sign of any externally phase-restored raw signed curvature.

Dependencies are the exact unequal-leg two-threshold mass formula, shape-axis coefficient and the directed signed prephase S_* bound. No new quadrature. Fresh exact scalar replay EXIT0:


Replay the exact coefficient intervals with `python 40-check-phase-invariant-balance.py`. See [the two-edge positive mass](35-HAAR_CROSSOVER_AND_REGULARITY.md) for the common measure and thresholds.
