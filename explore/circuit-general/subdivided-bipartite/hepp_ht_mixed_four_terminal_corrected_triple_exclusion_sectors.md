# Corrected exact triple-root exclusions in three separate sectors

The following are proved with the actual finite separated source and the corrected physical tilt:
- Every b≥10, 0<t<1 is free of finite real zeros of multiplicity ≥3.
- Every 36/25≤b≤149/100, 0<t≤1/4 is free of such zeros. This uses the independently correct density-only bridge in the separate 1.44 packet.
- The rectangle 153/100≤b≤3, 1/5≤t≤6/25 is also free of such zeros. This is **not** an exact three-root count, and it does not exclude double roots.

The previously proposed wider triple-exclusion ranges and exact-three corridor must not be inferred. In particular the old sign F(-8)<0 on the last rectangle is invalid for the physical expression.

## Correct common kernel

Put z=1/b, k=t/(1+t), q=(1+z)k. The exact Q_j derived from the finite rectangular jets are stripped into polynomials U_j after positive pin factors; U_j already carry a factor (1−qx)^p_j, with p=(2,2,1,0). The correct physical masters are U_j(1−qx)^(1/2−p_j), not U_j(1−qx)^(-1/2). The replay rewrites these exactly as \widetilde U_j(1−qx)^(-3/2), with \widetilde U_j=U_j(1−qx)^(2−p_j). Its tilted binomial coefficients are (2n+1) binomial(2n,n)/4^n, while the arcsine moment coefficients are unchanged. Hence at a chart with q≤Q the omitted tilt tail is bounded by
Q^(M+1) [(2M+3)/(1−Q)+2Q/(1−Q)^2].
All positive normalization factors are independent of phase.

## Checks and proof

For b≥10 the phase −1 checker establishes G'(-1)>0 over the complete chart. It uses phase degree 32, tilt degree 65, and Q=.55. If C≤0 the decreasing density is strictly negative and G''<0. If C>0, G'' has at most one zero with multiplicity, its sign positive at the far left and negative at the far right. The negative tails of G' together with the positive sample then force exactly two simple stationary points. In particular no triple can occur.

For 1.44≤b≤1.49 and 0<t≤.25, the origin checker establishes G(0)>0>G''(0), using tilt degree 44 and Q=.34. For the 1.53–3 corridor, the third checker instead establishes G(1)>0>G''(1) using phase degree 32, tilt degree 44 and Q=.33. All replays use exact rational moments, explicit phase/tilt Taylor tails <10^(-6), and rational tensor Bernstein tests. The checked source equations are for F at these finite phases, then multiplied by positive exp(−xi) to obtain the G signs.

In both latter sectors the independently certified density has the same one-change structure when C>0; C≤0 would instead imply strict concavity. If a triple existed, it would be the unique curvature zero and the global maximum of G' would be zero there. G would thus be strictly decreasing apart from that isolated stationary point. The tested negative curvature places the putative triple strictly to the left of the test phase, and G would be strictly negative at the test phase. Its certified positive value contradicts this. No extension outside the three stated sectors is claimed.


The low-pin test uses the [density-only bridge](hepp_HT_mixed_four_terminal_density_bridge_to_144.md). The unbounded part is sharpened by the [separate b≥4 certificate](hepp_ht_mixed_four_terminal_corrected_triple_free_large_ratio_4.md).

- [b10 exact replay](hepp_ht_mixed_four_terminal_corrected_triple_exclusion_sectors_b10_replay.py)
- [lower_ratio_low_pin exact replay](hepp_ht_mixed_four_terminal_corrected_triple_exclusion_sectors_lower_ratio_low_pin_replay.py)
- [corridor exact replay](hepp_ht_mixed_four_terminal_corrected_triple_exclusion_sectors_corridor_replay.py)
