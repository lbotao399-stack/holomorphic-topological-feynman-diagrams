# Complete shortest-shell theorem for the fixed-source compact torus amplitude

Fix any positive-definite real 2×2 Gram Q, fixed sources a=(1,1), b=(0,1), and physical covector d=(1,−1). Let λ=min_{k∈Z²\{0}} sqrt(kᵀQ⁻¹k). Write C(ρ;Q) for the real actual amplitude minus the **specified real average of positive-direction lateral Laplace values**, in the campaign's normalization; when the real obstruction is absent use the common continuation in that same prescription. No comparison to a different median prescription, general resurgence, gauge anomaly, other diagram, or moving Gram is asserted.

For every fixed Q the first nonzero physical Poisson action of C is exactly 2πλ. More specifically there is a real nonzero A(Q) and an exponent α in {3/2, 5/2, 7/2} such that
\[
C(\rho;Q)=e^{-2\pi\lambda/\rho}\rho^\alpha[A(Q)+O_Q(\rho)].
\]
If the shortest shell contains the vertical primitive pair (0,1), normalize c=Q12/Q11. Then α=3/2 unless c=−5/8, in which case α=5/2. Otherwise compute the signed sum S₂ over **all** shortest reciprocal pairs using the actual label formulas; α=5/2 if S₂≠0 and α=7/2 if S₂=0. For the latter α=7/2 case the signed summed S₃ is proved nonzero. In this normalization A=π S₂/(4√λ) at α=5/2, or A=S₃/(8λ^(3/2)) at α=7/2. Both light circle sectors (m1 triple residue and m2 simple residue) are included. In particular no equal-action cancellation leaves an all-order gap. Every triple has α=3/2 if it contains the vertical pair, and 5/2 otherwise. The limit −ρ log |C(ρ;Q)|=2πλ follows immediately for each fixed Q, not necessarily uniformly near moving equality curves.

## Why the geometric and source strata exhaust the possibilities

Paired reciprocal vectors are treated as unoriented ±k. A shortest vector is primitive. Any two independent shortest representatives form a lattice basis, since otherwise a nontrivial centered coset representative with both basis coefficients at most 1/2 in magnitude has length strictly below λ (strict triangle inequality for independent generators). Their normalized mutual cosine t lies in [−1/2,1/2] by checking their sum and difference. Writing another vector in integer basis coordinates (u,v), its normalized squared length is at least u²+v²−|uv|. If either coordinate has magnitude >=2 then this lower bound is at least 3 (complete the square); equality at squared length one occurs only for axes and, at a cosine endpoint, precisely one additional unoriented sum/difference. Thus every shell has one, two, or three pairs. Three pairs have the hexagonal angle and may be represented by k,l,l−k with t=+1/2 after changing one sign.

For any primitive (x,y), projected labels are (n,j)=(x+y,y). The conditions nj=0 or n=±j are exactly the four unoriented primitive directions
\[
(0,1),\qquad (1,0),\qquad (-1,1),\qquad (-2,1).
\]
Indeed, the corresponding four equations in (x,y) are x=0, y=0, x+y=0, and x+2y=0. This exhausts zero/repeated signed phase labels. Negative n or j does not generate an additional case: the polynomial proofs use true integer labels, not ratios with an untracked sign. In particular changing basis order changes determinant sign together with signed transverse frame and does not insert a new correction. On a fully nonresonant two-pair shell both horizontal coordinates can be oriented positive. Equal positive coordinates imply x=X=1 by unimodularity and are explicitly covered by the bounded exact input. Otherwise sort 0<x<X, retaining δ=±1 exactly as in the F/R proof.

## No-gap case split and finite proof dependencies

The supporting proofs listed below are provided in this same directory.

1. **Vertical present, any cardinality.** The first relative coefficient vanishes only at c=−5/8. For that c, complete the square in the reciprocal norm: the pair (1,−1) ties (0,1) only at b=Q22/Q11=5/4; for b>5/4 vertical is unique, and for b<5/4 not shortest. At b≥5/4 all |first coordinate|≥2 are excluded by 4(b−25/64)>1. The remaining first-coordinate-one nearest choice is (1,−1) alone. At b>5/4 S₂=10/9; at b=5/4 the companion's zero-a S₂=56/27, giving 86/27. In particular a vertical triple never meets the vertical leading zero. Proofs: hepp_HT_torus_possible_larger_action_exact_audit.md and hepp_HT_torus_arbitrary_shear_second_transition_and_vertical_erratum.md.

2. **One pair, no vertical.** Horizontal and zero-a conditional S₃ computations are in hepp_HT_torus_possible_larger_action_exact_audit.md (also hepp_HT_torus_negative_shear_single_shell_crossing_family.md and hepp_HT_torus_positive_shear_crossing_and_axis_obstruction.md for the exact horizontal signs); each has S₃ nonzero whenever S₂=0. For the opposite-label pair the dedicated coefficients in hepp_HT_torus_opposite_label_full_closed_fan_no_gap.md give an independent direct calculation: set d₀=A−B≠0 in its aligned frame; S₂=0 implies B=(28−5d₀²)/(12d₀). The resulting S₃ is
\[
-\frac{25d_0^8+3622d_0^6+229200d_0^4+769888d_0^2+614656}{31104d_0^4}<0.
\]
All other labels satisfy the resultant/Sturm argument in hepp_HT_torus_all_unique_shortest_shells_no_action_gap.md, including B=0, cubic coefficient failure, and determinant bound T<4/3. It uses 684 exact small primitive Sturm cases plus the explicit large-label rational bound above R=24.

3. **Two pairs, no vertical, at least one repeated/zero label.** Dispatch opposite first (complete closed fans in hepp_HT_torus_opposite_label_full_closed_fan_no_gap.md), then zero-a (hepp_HT_torus_zero_a_label_full_closed_fan_no_gap.md), then horizontal with companion (m,1). The excluded values m=0,−1,−2 were already dispatched (vertical, zero-a, opposite respectively), so positive horizontal m≥1 uses all_positive_shear_seams_no_action_gap.md and negative horizontal m≤−3 uses hepp_HT_torus_negative_horizontal_and_all_resonant_ties_no_gap.md. Each proof concerns the complete two-pair signed S₂,S₃; no constituent contribution is assumed positive.

4. **Two pairs, fully nonresonant.** Exact cubic/quintic Watson coefficient derivation and signed F,R normalization are in hepp_HT_torus_general_two_pair_criterion_and_bounded_exact_scan.md and hepp_HT_torus_two_pair_global_shear_and_near_orthogonality_obstruction.md. The characteristic-zero rational reduction, with safe treatment of spurious endpoint factors, finite geometric scan and exact determinant-specialized elimination, is hepp_HT_torus_two_pair_portable_exact_certificate_10000_and_rational_only.md. Then hepp_HT_torus_all_rational_two_pair_cosines_excluded_endpoint_divisibility.md excludes every remaining rational cosine by v−εu | 3Eε and the explicit archimedean contradiction. This final endpoint theorem does not rely on the sieve/asymptotic rarity argument, any of the p-adic exotic classification, or numerical extrapolation.

5. **Three pairs, no vertical.** If all labels distinct/nonzero, hepp_HT_torus_all_triple_shortest_shells_no_gap_divisibility.md shows the complete signed leading coefficient is 4[10D³+8D²W+3E²]/(27E²), never zero. Otherwise use opposite, then zero-a, then horizontal closed endpoints as in case 3. In the horizontal-only family, m must be such that both other pairs are distinct/nonzero; the same verified pair of endpoint polynomials applies for both signs of m (explicit replay below), and neither numerator has a rational root. Any endpoint exiting those label hypotheses is dispatched earlier and is not obtained by a formal coincident-phase limit.

The analytic bridge from the signed finite jets to the actual real-subtracted amplitude is the strict gap remainder of hepp_HT_torus_possible_larger_action_exact_audit.md, “Exact action-gap criterion,” with local analytic mass-one Watson expansion plus a strictly longer action from every excluded mode. This is a statement after the exact massless/real-average subtraction, not a power expansion of either summand on its own. A nonzero lower jet dominates any algebraic prefactor multiplying a strict exponential remainder. The separate imaginary lateral jump (when present) has Borel scale exp[−π/(√det Q ρ²)] and does not enter this fixed-shape real action.

## Genericity and tuned powers

On an open unique-pair chamber the generic powers are 3/2 for the vertical chamber and 5/2 elsewhere. The nonvertical S₂ vanishing locus is proper real algebraic in the normalized source frame: the two transverse components can vary locally independently subject to a nonzero determinant; the fully distinct-label numerator contains the nonzero A³ coefficient 15j. The horizontal/zero-a/opposite polynomials are explicitly nonidentically zero as well. On a fixed nonvertical open two-pair seam, α=5/2 except at finitely many cosines (there α=7/2). For fully nonresonant seams the F cubic coefficient is nonzero by the determinant/integer factor argument of the rational-only proof (so at most three zeros). For the opposite and zero-a fans the leading coefficient polynomials and their nonidentity are directly certified in those notes. For the horizontal-only fan the t³ numerator coefficient after removing the nonzero universal factor is 52m²(m²+3m+1), never zero. The triple powers have no exceptional cancellation. Dependence of the sign or next coefficient is through the **signed** formulas, not just the spectrum of reciprocal lengths.

These fixed-Gram statements do not rule out moving real equality curves, on which different orders/shells cancel after t or Q changes with ρ. They also do not assert a uniform lower bound near a shell crossing, coincident action, or Gram degeneration.

## Cold executable regressions

The first check supplies the unique opposite-label positivity certificate. The second verifies both signed horizontal-only endpoint polynomial formulas over all integer m allowed by the distinct-label hypotheses, as well as the open-seam leading coefficient nonidentity.

Independent [exact endpoint replay](verify_complete_shell_endpoint_formulas.py).

See also the [independent arbitrary-root-to-rational audit](cold_rationality_reduction_audit.md), the [independent rational exclusion audit](independent_rational_exclusion_audit.md), and the [exact moving zero](hepp_HT_torus_uniform_two_pair_rho_layer_exact_moving_zero.md) which shows why the fixed-Gram theorem is not uniform.
