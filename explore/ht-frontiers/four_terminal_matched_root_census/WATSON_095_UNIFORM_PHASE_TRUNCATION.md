# Exact uniform finite-seam Watson remainder and optimal order among the first fourteen
Author three independent-input directed exact replays EXIT0; no GitHub. Consider the actual terminal finite double fold at t=.95 with its fixed physical δ,η (not varying them), exact Watson phase v=√(ε/(δS)), and actual (v_f). On |v−v_f|≤1/5000, the ten-jet true-coefficient Watson truncation P_10 is uniquely best in `max(sup|P−P_n|,sup|∂_v(P−P_n)|)` among the first fourteen orders n=1,…,14. Exact normalized remainder enclosures for n=10:
P−P_10∈[.000073114,.000073852],
∂_v(P−P_10)∈[−.001893305,−.001759293].
Its C¹ sup norm is in [.001826298,.001893305], while n=9 already has lower bound .002549313, and every other of the fourteen is worse by an exact strict comparison. No claim of optimality among n>14, no model fit, and no uniform mixed parameter derivative comparison or Watson-branch match. The remainder is uniform in this specified phase interval, not just the fold-point residual.

## Proof of the rigorous remainder without assumed cancellation
Re-run the existing directed 2×2 terminal seam with 160-bit outward sin-free angular moments; output exact center rationals and same radius 2^−56. These tighter brackets drastically shrink the high-order jet intervals. Exact physical δ,η,ε and normalizer are then enclosed; compute signed jets from actual angular source and exact D0 (not nominal λ). No effect is taken from empirical cancellation, and no discarded terms are fitted.

Independently enclose actual Hξξ throughout |ξ−ξ_center|≤.0091 by exact phase Taylor of Hξξ through degree 6. The shifted coefficients H^(2),...,H^(8) at the rational center come from directed arcsine/Schwinger angular moments at actual z,k. Remainder uses explicit absolute bound on H^(9) over that phase strip: e^(ξxs)≤1, |ξ|≤9.65, angular weight ≤80, and sum absolute monomial coefficient times binomial Leibniz factors. The directed result Hξξ∈[1.750756,1.787602]×10^−7 is an actual uniform check. The third script verifies the phase window |v−v_f|≤1/5000 maps into this ξ strip, including seam uncertainty.

At true fold H=Hξ=0. Twice integrate the above curvature to bound H and Hξ over the finite phase window. For S=ε/(δv²) and N=positive constant normalization at fixed parameters,
P''(v)=[(6S/v²)(H−S Hξ)+(4S²/v²)(−2Hξ+S Hξξ)]/N.
Exact directed bound P''∈[3.074242393,3.179188502] throughout. For each truncation, compute its curvature interval from the signed, exact Watson coefficients and subtract from this true curvature interval, getting uniform R_n''. Then integrate around the known zero-value/zero-slope *actual* fold:
R_n(v_f)=−P_n(v_f), R'_n(v_f)=−P'_n(v_f),
R'_n(v)∈R'_n(v_f)+[−w,w]R_n'',
R_n(v)∈R_n(v_f)+[−w,w]R'_n(v_f)+[0,w²/2]R_n''.
The resulting upper C¹ norms are rigorous; the anchor values give lower norms independently. The strict minimax comparison therefore has no inference from the first fourteen truncated values resembling zero. In particular even the best tested order has nonzero controlled phase residual, and existing mixed effective Watson uniqueness is still absent.

## Tight seam replay
Takes pinned scaled_u.json; prints exact rational centers. It is a repeat of the final .95 endpoint contraction only.
See [`watson_t095_tight_seam.py`](watson_t095_tight_seam.py).

## Actual uniform angular curvature replay
Takes same input. Output Hξξ at 10^13 scaling [1750756,1787602], EXIT0.
See [`watson_t095_phase_curvature.py`](watson_t095_phase_curvature.py).

## Exact remainder/minimax replay
Takes same input. Uses curvature enclosure from previous proof; prints rational outward bounds at 10^9 scaling, verifies order 10 unique among the first fourteen, and prints EXIT0.
See [`watson_t095_uniform_phase_truncation.py`](watson_t095_uniform_phase_truncation.py).

### Independent replay
Use Python 3 and the same pinned `scaled_u.json` as in [the exact t=.95 continuation](TERMINAL_MINIMUM_THROUGH_T_0_95_AND_WATSON_SCOPE.md). Each linked script takes that source file as its sole positional argument. All cold runs in this bundle passed. Fixed-parameter phase results and fixed-eta mixed results do not imply an overlapping late-corner Watson identification.
