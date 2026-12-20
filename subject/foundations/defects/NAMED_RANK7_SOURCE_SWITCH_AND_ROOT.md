# A single physical simple-graph source switch, with a unique finite-width root

Use the simple rank-seven graph of ODD_EAR_NAMED_PHYSICAL_WINNER.md with the **correct original-measure gluing normalization** of ARTICULATION_ORIGINAL_MEASURE_NORMALIZATION.md. Its full edge order and fixed physical labels are:

* odd core (01,02,03,12,13,23): (D,D,N,D,D,N);
* ear (04,41): (D,N);
* even leaf K4 (45,46,47,56,57,67): (D,D,N,D,D,N);
* high fixed positive-root edge r0: N.

The actual integrated hol divergence vector in site order 0 through 7 is

    λ(v) = (−1,+1,0,0,−1,+1,v,−v),    −1≤v≤0.

The shared ear/leaf site 4 stays at divergence −1: the central ear has zero source, the leaf active terminal contributes −1 there and +1 at site 5. Only the two nonshared passive leaf-site divergences 6,7 vary. Thus this is not a global source sign reversal or rescaling, and the odd marked-center factor does not change.

Take bounded continuous even profiles with absolute value at most one. Require compact marker support in [−δ,δ] and value one at zero only at sites 0 and 5; the other six can be any fixed such profiles with value one at zero (including constants). For every

    0<δ/A≤10^-138

the complete named physical original inward lower-chain amplitude has strict opposite real signs at v=−1 and v=0, relative to one fixed orientation. Moreover it has exactly one zero v_δ on this interval, that zero is simple, and

    |v_δ − (1−cube_root(4))| < 2.52·10^-6.

This is a finite-width simple-graph **source** switch for the two-block rank-seven topology. It is not a switch from varying the middle block source in the older rank-nine path, and makes no profile equivalence assertion for noncentered projective marks.

## Exact localized source polynomial and fixed-label margins

The named odd-block marked physical coefficient A_odd has strict magnitude >1/42 by the endpoint-loaded mixed Wick sign and ear image doubling in ODD_EAR_NAMED_PHYSICAL_WINNER.md. The independent even leaf with named DDNDDN label has localized coefficient E_ref F(v), with |E_ref|=1/9, by DETACHED_K4_GENERAL_SOURCE_CUBIC.md and the leaf specialization in BRIDGE_SOURCE_BROAD_LEAF_CONES.md. Here

    F(v)=(v−1)^3/2+2.

The two-block original gluing factor is one in magnitude: the surviving surrogate marked-unmarked term has factor 1/2 and the extra original real time-slot conversion contributes 2. Thus the whole localized amplitude is ±A_odd E_ref F(v) with a fixed orientation independent of v. At v=0 the bracket is +3/2 and gives magnitude >1/252; at v=−1 it is −2 and gives magnitude >1/189. F'(v)=(3/2)(v−1)^2≥3/2 throughout [−1,0], so the localized slope has one strict sign and magnitude >1/252 on that whole interval. The exact localized root is 1−cube_root(4).

## Sparse markers and derivative of the finite-width error

The two marker sites force any surviving connected detached unbalanced low chart with no free marker coordinate to contain the odd core and the even leaf: it must include the articulation 4 to connect sites 0 and 5. In the leaf, a partial K4 containing its articulation and marker has positive degree deficit; in the center, a connected induced subset with b old sites and j=1 ear has deficit 2(b−1)−binom(b,2)+(2−a) where a≤2 is its number of active endpoints, which vanishes only for b=4. The deficits add across articulation. Hence the only equality case is the entire detached low graph. Rooted compatible configurations put any constrained marker at ±A and are unsupported; a free marker in every other relevant chart is clipped exactly as in the sparse multi-ear proof. The six broad profiles evaluate at zero in the surviving full low term and are otherwise estimated only by sup norm.

Apply the fractional column-Hadamard width argument of SPARSE_MARKER_FRACTIONAL_WIDTH.md with E=15,n=8,h=7, q=24 and θ=23/24. The exact integer C_θ is <10^124 (B=899,H=5405400). Its proof counts d affine slots only up to h, and the exact polynomial degree h−d for the real y factors. With δ/A≤10^-138, (δ/A)^θ<10^-132. Throughout v∈[−1,0], ||λ(v)||_1≤6<E, so the full omitted-prefix error magnitude is <10^-8. Cutoffs are jointly removed first; this is a width-to-localization error bound, not an epsilon convergence rate.

The same estimate differentiates in v. On every chart the coefficient is homogeneous of degree h in the source through h linear hol angular rows. Differentiating replaces one of these h slots by its source derivative, whose ℓ1 norm is exactly two (opposite changes at 6,7); all other slots obey the same source bound. The affine chart domains, marker clip, real profiles and Gaussian determinants do not depend on v, so this polynomial differentiation is justified by the same integrable majorant (or by coefficientwise interpolation). Thus the omitted-prefix derivative is bounded by

    (h/E)·2·C_θ (||λ(v)||_1/E)^(h−1) (δ/A)^θ
      < (14/15)·10^-8.

Neither the exact sign margins nor the slope can be reversed by these errors. The actual coefficient is continuous and strictly monotone up to the same global orientation; its opposite end signs give a unique transverse zero in (−1,0). At that zero the localized value has magnitude <10^-8, and the mean value theorem with localized slope >1/252 bounds its distance from the localized root by <252·10^-8. This proves the interval claimed at finite width, without equating either root exactly to its limit.

## Separate obstruction: why the offcenter projective ear mark is not the switch

The exact global erfc ear-channel inequality of EAR_COMPARISON_ALL_CONDUCTANCES.md used a noncentered, scale-invariant *normal-coordinate* BV mark f_H. In the full collapsed low term any **fixed physical** profile g instead enters as g(sqrt(t_low) y) in the scaled ear normal, multiplied by the real orientation sign. As t_low→0 at fixed finite normal coordinate, a bounded BV g has one-sided limits, so this converges on the two half-rays to two constants. For a physical even continuous profile those constants give exactly g(0) sign(y). Even with unequal one-sided limits the effective split derivative is only a centered atom; the constant part cannot fill the passive ear split. Thus the two ear image kernels in that full low slot are equal at localization, and the ear chord with D label selects their zero difference. At fixed continuous profiles dominated convergence follows from the affine chart bounds; this paragraph does not claim a cutoff theorem for all discontinuous BV profiles. Other finite-width prefixes need not agree and are not controlled by the offcenter projective channel inequality. The explicit named source switch above uses the actual N ear chord and the independent exact physical leaf polynomial instead, avoiding any assumed equivalence of normal-coordinate and fixed physical marks.

The exact replay check_named_rank7_source_switch.py verifies the source cubic, normalized margins, fractional width constant and derivative/root comparisons.


[Diagram and localized source curve](../../../figures/rank-seven-source-switch.svg). The plotted factor is not the finite-width value.
