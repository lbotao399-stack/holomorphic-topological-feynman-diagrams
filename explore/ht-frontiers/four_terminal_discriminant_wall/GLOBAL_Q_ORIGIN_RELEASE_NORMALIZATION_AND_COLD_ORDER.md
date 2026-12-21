# Physical normalization and release linkage for the global origin theorems

Let M(q) be the normalized arcsine mass ∫₀¹dx/[π√(x(1−x)(1−qx))], and let m(q) be its tilted mean. The source in both packets is the **corrected actual regularly normalized physical angular coefficient F_s**, not a separately evaluated coalesced graph. Its exact origin value and derivative in the regular physical phase variable ξ are
`F_s(0)=M(q)(1+z−q)²/[3q(1+z)³] P_O(q,z,m(q))`,
`∂ξF_s(0)=M(q)(1+z−q)²/[q²(1+z)³] R(q,z,m(q))`.
Here P_O is the explicit quartic constructed in the origin pin census replay. R is the derivative polynomial constructed in each transversality replay from the exact angular row `[x(1+z)^5 U_0+(1+z)^5 U_1]/2`. The factor 1/2 is the exact angular v moment; it is not a phase normalization choice. Both scale factors are strictly positive on the whole separated physical domain. Thus both packets make claims about the actual phase origin and phase derivative with no sign-only normalization gap.

The first theorem classifies all simple **pin-coordinate** roots of F_s(0). The second proves that all of them are also simple as phase roots and that no finite real phase multiple root can occur at ξ=0. Both statements are global over the physical pin domain, not merely on q=162/215. Neither counts general off-origin real roots or complex roots.

Required public collision-origin antecedent: `COLLISION_DECREASING_DENSITY_AND_UNIFORM_COLLAR.md` (same directory), section “Exact phase sign in the normalized collision fiber”: q_O∈(.907502803,.907502804) is the unique root of (8q−1)m(q)=4. The normalized corrected source is reconstructed in all scripts. The entire upper/lower finite-part classification is not needed for phase-origin counting or phase transversality; it is used only in the optional endpoint separation comment in the first proof.

Run these standalone exact commands from the repository root:
1. `python explore/ht-frontiers/four_terminal_discriminant_wall/verify_global_q_fiber_origin_atlas.py`
2. `python explore/ht-frontiers/four_terminal_discriminant_wall/verify_global_q_phase_origin_transversality_midrange.py`
3. `python explore/ht-frontiers/four_terminal_discriminant_wall/verify_global_q_phase_origin_transversality_endpoint.py`

The compact transversality checker uses floats only to propose exact Bernstein bracket endpoints; all accepted sides, coverage and phase signs are rational. The endpoint checker closes the weak q→1 margin by exact factor removal and strict divided-difference sign, so the compact boxes are not extrapolated. The source origin and transversality packets previously verified at one fixed q become optional useful special cases, not prerequisites to these global origin statements.

An independent cold source reconstruction passed all three listed scripts in the specified order, including the strict high-q endpoint guard and phase-transversality boxes. The conclusion rules out a physical finite multiple real root at phase zero; it does not classify folds or off-axis complex roots.
