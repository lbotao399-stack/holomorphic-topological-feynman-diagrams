# Portable exact certificate: targeted 10,000 scan and rational-only reduction

**Scope.** Fixed-source torus amplitude, fully nonresonant open two-pair shortest shell. This packet makes no claim that rational common roots are impossible. It proves that any remaining integer-labeled signed S₂/S₃ simultaneous zero has rational cosine, with (v ∣ 2x²X²) and (v>|X²-x²|/7) for reduced (t=u/v). It independently verifies the bounded and geometric components on which that claim rests. It does not rely on any network resource or unstaged local file.

## How to replay

Run the standalone `verify_full_scan_and_rational_reduction.py` (Python 3 and SymPy):
```
python verify_full_scan_and_rational_reduction.py
```
The default replays the exact 10,000 first-coordinate search (60,794,970 determinant orientations; 327 fully nonresonant geometric survivors, all gcds without an interior root) and the symbolic/rational reductions. No bound on y,Y is imposed. A faster smoke test is `python verify_full_scan_and_rational_reduction.py --limit 3000`; it does **not** on its own close the small-coordinate range needed for the general rational-only statement. Optional `python verify_full_scan_and_rational_reduction.py --audit-watson` additionally derives the generic j=1 third Watson coefficient from polynomial endpoint phase moments, including the light simple pole, instead of trusting the already checked polynomial. The determinant and arithmetic assertions all use exact integers or exact rational polynomials; no numerical roots are used.

The Python literal strings are only self-contained code blocks executed sequentially in isolated namespaces. The script is deterministic apart from elapsed-time reporting. The full 10,000 search previously completed; the optional Watson derivation can be slower. The certification is tied to the exact source polarizations a=(1,1), b_source=(0,1), d=(1,−1), with the physical covector transformed contragrediently.

## Proof map and exact source names

- [Generic two-pair coefficient extraction](hepp_HT_torus_general_two_pair_criterion_and_bounded_exact_scan.md): exact signed F/G normalization, generic phase moments, and homogenization from j=1. The original symbolic generic endpoint construction, including the m2 correction, is in [distinct-label next coefficient](hepp_HT_torus_distinct_label_cubic_next_coefficient_nondivisibility.md) and [positive horizontal seam phase replay](hepp_HT_torus_all_positive_shear_seams_no_action_gap.md).
- [Geometric algebra](hepp_HT_torus_two_pair_global_shear_and_near_orthogonality_obstruction.md): (G-15P²hF=-8δR), exact shear target, near-orthogonality (0<|t|<7/|X²-x²|), and the compact F identity. The bundle verifies the polynomial identities and rational inequalities directly.
- [Arithmetic aspect exclusions](hepp_HT_torus_two_pair_arithmetic_extreme_and_balanced_aspect_exclusions.md): exact extreme bound (X^4<8x^5) for a possible common zero when X≥40; the balanced argument forces (l-k=(36,-23)) if (x≥300,(X-x)^3≤x²/4). The original large-x sign argument in that note is not needed here: the bundle uses two exact fixed-difference resultants instead.
- [Targeted exact scan](hepp_HT_torus_two_pair_targeted_unbounded_vertical_exact_scan_10000.md): determinant enumeration with exact one-shear filter. This closes all |first-coordinate| ≤10,000 with no vertical bound, hence by the extreme condition all min first-coordinate ≤1045 globally.
- [Rational-only reduction](hepp_HT_torus_two_pair_only_rational_cosine_can_remain.md): fixed-difference resultants (only nonpositive rational x roots), F/R endpoint quotient sign ruling out cubic common root, and uniform dominance at the forced leftover rational F root ruling out a shared irreducible quadratic. See the source note for the proof of the analytic inequalities, not just the replay. No claim is made for the remaining rational possibilities.
- [Resultant parity dependency](hepp_HT_torus_two_pair_resultant_parity_obstruction.md): determinant-one basis A≠0 proof, endpoint factor/multiplicity classification, and separate modular exclusions.
- [Bounded denominator defect theorem](hepp_HT_torus_two_pair_bounded_denominator_defect_no_gap.md): conditional closure for bounded defect after the rational-only theorem; not needed to prove the latter.

The linked proof notes and standalone executable are included in this directory. No external analytic or numerical oracle is used by the exact replay.

## Standalone executable

Standalone executable: [`verify_full_scan_and_rational_reduction.py`](verify_full_scan_and_rational_reduction.py).

## Reproduction status

The packaged default full run completed successfully: the exact 10,000 scan took approximately 93 seconds on the verification machine, environment-dependent, and all symbolic and rational checks passed. A separate `--audit-watson --limit 2` run independently recovered the generic j=1 Watson polynomial and passed its exact assertion (approximately 113 seconds for that optional symbolic phase). A `--limit 3000` smoke run also matched the earlier exact count. Thus the ordinary package and the optional upstream coefficient derivation were both executed, not just inspected.
