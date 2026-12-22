# Terminal minimum beyond .90 to .95 and the remaining effective Watson seam
All angular groups, correlated tail groups, high-precision seams and eta-orientation groups passed independent cold replay. Continuation t∈[.90,.95] with unique strict local finite minimum in eight exact .00625 slabs, identified at t=.90 by an independent overlap contraction into previous verified chart. Endpoint t=.95: ξ∈(−9.6305767951,−9.6305767950), z∈(.9230080672,.9230080673). Do not assert actual matching to the late Watson-created fold. Do not infer a full real census along these high-ratio slabs.

## Why an effective Watson seam is still missing
At exact t=.95 seam, using v=1−2k, δ=1−z, η=v/δ, ε=η−1/6, S=−ξ, σ=δ S/ε, exact outward enclosures are:
- .16636855<ε<.16636856,
- 2.78165147<δ/ε²<2.78165150,
- 4.45683203<σ<4.45683205.
The known leading Watson cusp-fold comparison uses a mixed controlled error O(δ_c/ε²) as ε→0+, with no effective numerical threshold supplied. Thus the present finite-t endpoint does not by itself give any certified overlap with that asymptotic theorem. This is not a proof that numerical overlap cannot occur; it is a concrete loss of the small-parameter quantitative premise for declaring one. To match rigorously, either provide an effective mixed C²/C³ comparison and an explicit domain of uniqueness in (ε,Θ,σ) that intersects a certified finite continuation, or continue much deeper with exact adaptive charts. Crucially the true threshold δ_c(ε) must be bracketed to o(δ_c τ), τ=(δ_c/ε)^(3/2), because its displacement from nominal L_c r_ε is much larger than the fold-scale τ. Merely witnessing a numerical ratio δ/r_ε≈L_c, or mapping an asymptotic ε sequence without simultaneous physical constraints, cannot identify the branch.

## Controlled high-q continuation logic
As in .90 chart, use exact H_z<0 over each full box, opposed z faces, and conditioned determinant −(J+σ_0 H_z H)>0 where J=H_z Hξξ−Hξz Hξ. On the actual H=0 ratio graph this yields J<0; then Hξ rises along phase (J/H_z>0), and opposite signs of R=Hξ−λ_face H give unique strict minimum. Each internal phase/rate pairing is enforced by a fixed-t directed contraction within both adjacent z/ξ boxes. Positive finite branch A coefficient derives from C+λ_tail H<−1/20000 on entire boxes (see receipt), rather than assuming unconditional C sign at off-graph corners. The latter was already false in prior .90 chart. Right tail is negative from U3(1)<0 on these compact physical boxes; absent an all-real root count no independent-branch exclusions are claimed.

## Exact angular replay
Pinned scaled_u.json; argument group 0..3. Higher geometric denominator guards and base angular cutoff 700, with finite exp cutoff 95. All eight phase/ratio boxes meet directed J and H signs. Minimum conditional −(J+σ_0 H_z H) lower integer over 2^96: 33421862755553584273 >0.
See [`terminal_minimum_090_095_slabs.py`](terminal_minimum_090_095_slabs.py).

## Correlated negative-tail replay
Same input and group. Joint mean-value sign test on C+λ_tail H; exact elliptic arcsine moments and first derivatives, used only on H=0 to transfer tail sign.
See [`terminal_minimum_090_095_tail_guard.py`](terminal_minimum_090_095_tail_guard.py).

## All exact seams, including .90 inherited branch
Same input. 160-bit outward arithmetic, tightened contraction radius 2^−56, high angular cutoff 1450 and exp cutoff 105. EXIT0 all nine; worst norm ceiling×10^9 125774652, residual ceiling×10^18 1. Last phase×10^10 [−96305767951,−96305767950], z×10^10 [9230080672,9230080673].
See [`terminal_minimum_090_095_seams.py`](terminal_minimum_090_095_seams.py).

## Optional orientation of alternate η-chart
Same input/group. On fold z′(k)=−H_k/H_z, and H_z<0. Thus η decreases iff −2(1−z)H_z−(1−2k)H_k>0. This guard is grouped at polynomial coefficient level. See appended validation status; if it passes it certifies using η as a regular alternative continuation parameter on this finite interval, but still does not link to Watson regime.
See [`terminal_minimum_090_095_eta_orientation.py`](terminal_minimum_090_095_eta_orientation.py).

## Completed independent receipts
All four angular and all four correlated tail groups EXIT0, all nine fixed-t seams EXIT0. Last uniform correlated threshold guard accepted 133 boxes, depth 8, floor 50102057664613930095472/2^96 beyond requested 1/20000. Therefore C<−1/20000 at exact connected minimum on all t∈[.90,.95]. Finite orientation and high-q seam proof complete, no extrapolation into Watson regime.

All four η orientation groups independently EXIT0. Eight exact guards pass unsplit, minimum margin 23108904599812370086683786/2^96>0 for −2(1−z)H_z−(1−2k)H_k. Thus η is a regular strictly decreasing analytic coordinate on this actual finite fold segment, covering η≈.439818603 to η≈.33303522 in reverse temperature order. The endpoint ε,δ/ε²,σ intervals in main text are exact rational consequences of t=.95 endpoint brackets. These numbers constrain any effective normalized chart; they do not themselves imply analytic identification with the small-ε Watson fold.

For reproducibility use the same pinned `scaled_u.json` as in [the preceding certified continuation](TERMINAL_MINIMUM_THROUGH_T_0_90_CONDITIONAL_CHART.md). Run `python SCRIPT scaled_u.json GROUP` for each angular, tail, and orientation script with GROUP=0,1,2,3; the seam script uses only the polynomial argument. All 13 jobs passed separate directed cold replay.
