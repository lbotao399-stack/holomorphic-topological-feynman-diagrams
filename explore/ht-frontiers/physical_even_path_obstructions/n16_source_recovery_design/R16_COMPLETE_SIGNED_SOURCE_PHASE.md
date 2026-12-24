# Cold verification of the complete positive-source phase at sixteen loops

This is the accepted, fixed-source r=4 graph in the strict even-return family. The four old active widths, the old return and the sixteen added widths are integrated over their independent positive axes; the other old widths and external direction are prescribed, as in the accepted source tensor construction. Write w=ξ/4, y=1/g₀, X=V₈/4 (V₈ is a sum of eight independent unit Uniform variables). The accepted directed coefficients represent P(z)=10^28·4^(-7)Q(4,4z,0) in Q=−F orientation; the corresponding amplitude after stripping fixed nonzero factors is G(w,y)=E P(w+yX). The physical statements here are only about zeros of this fixed-source integrated family. The box uses a positive normalization, so the absolute stripped amplitude is 4⁷·10⁻²⁸ times G. See the [exact preparation receipts](R16_COMPLETED_EXACT_PREPARATION.md) and the [strict uniform-sum theorem](../n12_complete_source_phase/ALL_ORDER_SINGLE_CROSSING_SLOPE.md).

## Verified exact inputs and cold receipt

The box SHA is d859fadd369da2a97df9610816d338d546916eb4d20fc47130c2f3efb6036ca0 and the accepted 25-file seal SHA is 8bbce6db41c9f9bbcf1e3ebdd38baf79e34155e449ff2829280c2f47bc08e100. Configuration hash is 077b9e82b9172b96d8d5886984aef98c5b419af61485df186a66a8336a258db8. The independent verifier builds moments by alternating differences of monomial antiderivatives and Bernstein rows by raising lower-degree controls, not by importing the original verifier. It outward rounds the rational input endpoints at 96 bits, then uses exact rational signs alone. There are two central intervals and two middle-strip rectangles, and no higher-y subdivision is needed. Optional --check-seal hashes all 25 files; portable sign-only replay uses the frozen box/config alone. This audit does not rerun numerical directed integration.

All actual high intervals k3…k7 are contained in the independently propagated predecessor enclosure route. No interval intersection is required, and this containment is not an identity proof. The canonical accepted box, not predecessor replacements, is the only input to the signs below.

The two boundary zeros of B(y)=G(0,y) satisfy
  0.0025214755 < y_low < 0.0025468169,
  6.0387241597 < y_high < 6.0994148548.
These are exact rational endpoints written as terminating decimals. In increasing g₀, define g_first=1/y_high and g_second=1/y_low. Their exact enclosing intervals are
  (2500000000/15248537137, 10000000000/60387241597),
  (10000000000/25468169, 2000000000/5042951),
respectively. There are **zero** strictly positive raw-source roots for 0<g₀≤g_first, **one** for g_first<g₀≤g_second, and **two** for g₀>g_second. Every counted root is simple. Both entries at ξ=0 are transverse; no interior fold occurs. Each extant branch rises strictly with g₀. At g₀=1 the single raw source lies in the exact bracket (1261/50,1009/40)=(25.22,25.225).

## Complete domain proof

Let δ=0.0027980035 and edge=5.8877560557. The exact tests give P(0)<0<P(δ), P′>0 on [0,3δ], and P>0 on [δ,7.3031357853]. Beyond that interval the reciprocal polynomial s^7 P(1/s) is strictly increasing in s, and P(7.376534135)<0. Thus a single raw reversal H exists between these last two rational numbers and P has strict positive/negative sign on either side within [δ,∞). The leading coefficient is negative.

At any zero with w≥δ and y>0, the support [w,w+2y] must strictly straddle H; otherwise the expectation has nonzero definite sign. The eight-Uniform density vanishes at its endpoints. Its negative ordinary score is strictly increasing in the argument, and its negative scale score is increasing, strictly outside the first spline cell, by the checked all-m cardinal recurrence and log-concavity lemma. Subtracting the scores at H in the signed expectation gives G_w<0 and G_y<0. The upper support reaches a genuine strict scale interval near its endpoint even if H is in the flat first cell. Hence all zeros in w≥δ are downward and there can be at most one. Since c7<0, G→−∞ at fixed y as w→∞. Therefore a root above δ exists iff G(δ,y)>0, with a connecting root exactly at δ if equality holds. This accounts for the whole upper strip without an invented finite cutoff.

For 0<y≤δ, all arguments with w≤δ are in [0,3δ], so G_w>0 and G_y>0, while G(δ,y)>0. The low strip contributes exactly one positive root if B<0 and none if B≥0 (origin root excluded); the upper strip contributes one. Exact B′>0 and low bracket signs give one transverse low boundary zero. On δ≤y≤edge, full tensor-Bernstein positivity holds on w∈[0,δ], leaving only the upper root.

For y≥edge, let s=1/y. The two reciprocal-rectangle gates give s^6 G_w(w,1/s)<0 and ∂_s[s^7G(w,1/s)]>0 throughout 0≤w≤δ, with the polynomial limit used at s=0. Thus at a zero G_y<0, since there the second expression equals −s^5G_y. The w=0 restriction gives a unique transverse high-y B zero from B(edge)>0 and the high bracket signs. If B≤0, strict decrease in w rules out low-strip roots and makes G(δ,y)<0, ruling out an upper root. If B>0, the sign of G(δ,y) gives exactly one low root when negative, the single connecting root when zero, or exactly one upper root when positive. No new branch is lost at δ or y=∞.

At the low source root in the low-y strip both derivatives are positive; on the upper branch both are negative, either by the score comparison or by the reciprocal low-w gate. Therefore implicit differentiation gives dw/dy<0 and dξ/dg₀>0 on both physical branches. The derivatives remain nonzero at both boundary entries and render the crossing through ξ=0 transverse. This proves the stated 0/1/2 count in g₀, with the endpoint inequalities oriented as above rather than as in y.


## Sharper exact point brackets and portable replay

Against the unchanged directed box, the boundary thresholds sharpen to the rational intervals (0.00253226, 0.00253604) (low reciprocal gauge) and (6.06861, 6.06953) (high reciprocal gauge). In increasing gauge this gives 0.16475740 < g_first < 0.16478239 and 394.31554 < g_second < 394.90416. At g₀=1 the unique positive raw source satisfies 25.22011 < ξ < 25.22455. These are outward brackets, not estimates of exact root values. They follow from the strict interval signs in the six-point companion replay.

Run:

```sh
python3 check_r16_phase_gates.py coefficient_box.json phase_config.json
python3 check_r16_phase_cold.py coefficient_box.json phase_config.json
python3 check_r16_point_signs.py coefficient_box.json
```

The cold run with all generated files also passed with `--check-seal`. That flag requires the original generated artifact layout; the large tensors are not stored here. These checks establish the entire positive-source phase for the stated example, not arbitrary old widths or full vacuum integration.
