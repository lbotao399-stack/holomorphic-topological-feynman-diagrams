# Fixed-shape paired torus contrast: complete primitive-source shortest-action ledger

## Conditions and interpretation

This ledger concerns the same signed scalar contrast actual minus the specified real average of lateral Laplace values, with two independent primitive integer sources, an arbitrary nonzero real covector, and any fixed real SPD Gram. Each geometric shortest reciprocal *pair* is unoriented ±k. Its ordinary geometric action is 2π times its reciprocal length. A quoted cap j means the first nonzero relative Watson coefficient occurs no later than S_j, not necessarily at it; a first S_j contributes physical radius power j+1/2 multiplying its exponential. In every nonzero case there is a definite first fixed-shape action. No cap asserts a moving-geometry uniform lower bound, a new undeformed BV term, or a gauge anomaly.

Label types in one normalized reciprocal frame: D = distinct nonzero absolute axial projections; E = equal nonzero projections; O = opposite nonzero projections; Z = exactly one zero. Both labels cannot vanish by source independence.

Geometry: if two shortest pairs are independent they form a reciprocal basis. Otherwise a nontrivial centered coset representative with basis coefficients ≤1/2 in absolute value would be shorter. Their mutual cosine lies in [−1/2,1/2]; every further pair has squared normalized length ≥u²+v²−|uv| in integer basis coordinates. The only possible third shortest pair occurs at the cosine endpoints, giving the hexagonal shell; a fourth is impossible. Exact background: [hepp_HT_torus_complete_shortest_shell_first_action_theorem.md](hepp_HT_torus_complete_shortest_shell_first_action_theorem.md) and public `explore/torus/modewise-massless-Laplace-and-massive-Poisson-test.md`.

## One geometric shortest pair

| Type | First-action classification | Exact result |
|---|---|---|
| D | Geometric action, ≤5 for all real shapes/d and ≤4 at algebraic normalized transverse geometry. The global bound 5 is sharp; an index-seven witness has first jet exactly S5, and it is not an exact null. | [sharp all-real distinct theorem](hepp_HT_torus_unique_D_sharp_global_cap5_algebraic_cap4.md); separate [sharp fifth-jet witness](hepp_HT_torus_unique_D_index7_exact_transcendental_fifth_jet_witness.md). |
| Z | Geometric action, ≤4 for all real shapes/d by signs, not algebraicity. | [hepp_HT_torus_unique_Z_all_real_four_jet_sturm_sign_closure.md](hepp_HT_torus_unique_Z_all_real_four_jet_sturm_sign_closure.md). |
| E | Unequal norms: geometric action ≤2. Equal norms: S1 if d has an axial component; otherwise every harmonic of this axis is exactly erased. | [hepp_HT_torus_equal_opposite_projection_exact_invisibility_classification.md](hepp_HT_torus_equal_opposite_projection_exact_invisibility_classification.md). |
| O | Unequal norms: geometric action ≤3. Equal norms: S2 if d has a transverse component; otherwise every harmonic of this axis is exactly erased. | [hepp_HT_torus_equal_opposite_projection_exact_invisibility_classification.md](hepp_HT_torus_equal_opposite_projection_exact_invisibility_classification.md). |

For either erased E/O axis, reduce the second basis vector to (θ,H) in the length-one erased-axis frame. When θ=0 or |θ|=1/2 the transverse reflection preserves the lattice and the **full contrast vanishes**. Otherwise the first action is exactly 2π λ_k sqrt(θ²+H²), the action of the unique nearest non-axis pair. That pair must be D, so the sharp global cap ≤5 (≤4 at algebraic normalized geometry) applies. Exact perpendicular-branch/lateral matching remains valid even when the full lattice is not reflection-symmetric: [next-action theorem](hepp_HT_torus_unique_invisible_axis_exact_next_action_or_full_null.md). The older index-nine E result is a concrete example, not a second restriction: [hepp_HT_torus_general_primitive_sources_exact_action_gap.md](hepp_HT_torus_general_primitive_sources_exact_action_gap.md).

## Two geometric shortest pairs (open two-way tie)

| Types | First-action classification | Exact result |
|---|---|---|
| D/D | Geometric action by ≤52 except equal-norm matched/swapped signatures with purely odd covector, where the full contrast vanishes. Transcendental shear away from the reflection classes survives by ≤3. Matched even component survives by ≤3. | [hepp_HT_torus_DD_all_real_shear_square_det_and_derivative_closure.md](hepp_HT_torus_DD_all_real_shear_square_det_and_derivative_closure.md); [matched norm and swap proof](hepp_HT_torus_four_two_pair_dependencies_compact_review.md#1-equal-norm-swapped-signatures) (includes the square quarter-turn alternative). |
| D/E | Geometric action ≤3. | [distinct/equal proof](hepp_HT_torus_four_two_pair_dependencies_compact_review.md#2-de-exact-third-jet-closure). |
| D/O | Geometric action ≤4. Use N³ for the unnormalized O K² row; the final exclusion uses C0. | [hepp_HT_torus_all_distinct_opposite_two_pair_exact_C0_jet4_closure.md](hepp_HT_torus_all_distinct_opposite_two_pair_exact_C0_jet4_closure.md). |
| D/Z | Geometric action ≤50, square by ≤3. The exact partial fraction removes the repeated propagator pair before the phase calculation; the separate fourth-jet problem is not asserted solved. | [hepp_HT_torus_DZ_exact_partial_fraction_full_action_no_gap.md](hepp_HT_torus_DZ_exact_partial_fraction_full_action_no_gap.md). |
| E/O | Nonzero shear: geometric action ≤2. Square: S1 unless the covector is transverse to the E axis, in which case the full contrast vanishes by integral reflection. | Matched-axis subsection in [equal/opposite proof](hepp_HT_torus_four_two_pair_dependencies_compact_review.md#3-general-eo-and-the-primitive-individually-matched-case). Individual matching is independently checked in [independent exact orthogonal replay](verify_orthogonal_matched_two_pair.py). |
| E/Z | Geometric action ≤3. | [hepp_HT_torus_two_pair_scope_ledger_and_mixed_equal_zero_jet3.md](hepp_HT_torus_two_pair_scope_ledger_and_mixed_equal_zero_jet3.md). Use its E/Z proof; its historical D/O and D/Z scope comments are superseded. |
| O/Z | Geometric action ≤4. | [hepp_HT_torus_two_pair_opposite_zero_exact_jet4_closure.md](hepp_HT_torus_two_pair_opposite_zero_exact_jet4_closure.md). |
| Z/Z | Complementary zero slots; primitive magnitudes 1, equal source norms. Swapped reflection: even component survives by ≤3, purely odd covector gives full zero. | [matched norm and swap proof](hepp_HT_torus_four_two_pair_dependencies_compact_review.md#1-equal-norm-swapped-signatures). |
| E/E or O/O | Impossible by source independence: a−b or a+b would have zero projections on both reciprocal basis vectors. | Geometry directly. |

Here “purely odd” in the equal-norm cases means d·(a+b)=0. It denotes a full contrast symmetry null only where the table says so; equal norm or a vanishing lower jet alone is not a null.

## Three geometric shortest pairs (hexagonal tie)

Unequal norms: geometric action always survives. E-containing triples need at most S2, all other triples at most S3. Equal norms: the complete contrast vanishes exactly for a purely odd covector and two source lines in the same hexagonal dihedral orbit. Otherwise geometric action survives (≤3 with nonzero even component; first S6 for purely odd off-orbit). Exact full theorem and audit: [hepp_HT_torus_complete_hex_triple_arbitrary_real_covector_rank.md](hepp_HT_torus_complete_hex_triple_arbitrary_real_covector_rank.md) and [hepp_HT_torus_hex_triple_cold_audit_and_checker_index.md](hepp_HT_torus_hex_triple_cold_audit_and_checker_index.md). Original prescribed rational pairings have their own stronger scoped theorem [hepp_HT_torus_all_primitive_hex_triples_standard_rational_pairings_closed.md](hepp_HT_torus_all_primitive_hex_triples_standard_rational_pairings_closed.md).

The linked coefficient calculations and fixed-geometry physical comparison establish the displayed cases; the caps need not be optimal.
For the sharp hexagonal jets and the square off-orbit first fourth jet, use the [explicit angular appendix](hepp_HT_torus_hex_sharp_low_jets_and_square_odd_angular_appendix.md).
