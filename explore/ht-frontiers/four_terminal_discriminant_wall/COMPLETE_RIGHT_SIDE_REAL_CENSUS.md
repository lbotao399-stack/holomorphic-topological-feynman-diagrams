# Complete right-side finite real discriminant and fold census

For the corrected physical separated four-terminal amplitude on **b ≥ 500/201**, with 0<t<1 and finite real phase, every multiple zero is classified below. The threshold ratios are the actual independently enclosed points:
- b_c: the finite versal triple cusp, b_c near 2.96977201305827;
- b_e: the analytically continued t=0 minimum boundary entrance, b_e near 4.41761251131568;
- b_tau: the unique ratio-projection turn of the identified minimum arm, b_tau near 4.75374413981058;
- b_end: the analytically continued t=0 maximum boundary exit, with 288.73402547<b_end<288.73402555 from the independent q=0 exact replay.

| Fixed ratio | Number and type of physical multiple-root pins |
|---|---|
| 500/201≤b<b_c | none |
| b=b_c | exactly the one triple cusp |
| b_c<b≤b_e | two ordinary double-root pins: minimum, then maximum |
| b_e<b<b_tau | three ordinary double-root pins: minimum, minimum, then maximum |
| b=b_tau | two ordinary phase doubles: ratio-tangent minimum, then maximum |
| b_tau<b<b_end | one ordinary maximum |
| b≥b_end | none |

The boundary roots at b_e and b_end occur at t=0 and are not physical separated pins. The gate turn near b=3.95149 is a turn of zero maximal phase slope at positive profile value, not an additional discriminant point. The classifications concern real finite phase only and say nothing about the domain b<500/201, complex roots or collision boundaries.

## Linked exact ratio covers

The proved no-fold gap runs from 500/201 to the actual b_c, with independent local single-triple fiber at b_c. From b_c through 13/4, through 18/5, through 19/5, through 39/10, through 21/5, and through 22/5 the overlapping full t-fiber proofs give exactly the two ordinary folds. The terminal comparison chart [22/5,177/40] locates the first third-fold entrance exactly at b_e. The strict minimum concavity and ratio comparison chart [177/40,241/50] passes through the actual b_tau and yields the exact 3/2/1 census there. All these bootstraps use overlapping proved ratio intervals and inclusive rational t fences, not graph line-of-sight.

The final missing intervals [241/50,6] and [6,20] are both now covered by a single stationary maximum on their entire physical pin fibers. For [241/50,6] the exact negative fixed minimum-side witness is phase −3.1 throughout 0≤t≤.7. The exact positive/negative slopes at phases −.8,.5 enclose the unique maximum, its physical height strictly decreases in t there, and the t=0 height is positive by the fixed source phase −.4 witness. The whole late phase bracket [−2,2.5] has negative profile through .7≤t≤.94, with strict left positive slope and right negative slope and curvature. Thus the maximum is already negative at .7 and crosses once; no minimum can cross because its value is below the negative fixed phase witness. The previously certified .94≤t<1 sector closes the pin fiber. Author exact replay EXIT 0 for this bridge; signed minimum-side witness margin >.00192570, max height t-direction margin >.33413380, late negative profile margin >.01572136.

The [6,20] argument is the same with negative phase −4.4 minimum-side witness and the .65 handoff, independently replayed exactly. From b=20 to infinity the uniform reciprocal z chart proves the unique maximum decreases strictly through the early physical t direction and later stays negative, while its analytically continued t=0 height changes sign precisely at the independently located b_end. The compactified z=0 face is only used for uniform comparison, not a physical ratio pin. These last three adjacent covers join the actual min-turn result to the exact terminal escape without any remaining unclassified interval on this side.

## All-real root counts and topology

On every fiber before the upper tail-sign transition, the strict positive left and negative right physical tails and the single-change curvature cap determine either one or three simple roots at ordinary pins. For b_c<b≤b_e there are three simple roots exactly between the minimum and maximum folds. For b_e<b<b_tau there are three before the early upward minimum, then one until the second, downward minimum, three until the maximum and one afterward. At b=b_tau the minimum touches zero at t_tau without changing the three-simple-root count on either nearby side; exactly at t_tau its ordinary double is accompanied by one simple. For b_tau<b<b_end there are three until the maximum and one afterward. The no-fold cases have one simple whenever C>0, none when C≤0. At every ordinary fold the double is accompanied by one simple; at the cusp the single triple exhausts the cap. The C≤0 stage is zero-free on all covered ratios by the exact endpoint/tail calibrations, and at C=0 a hypothetical finite simple root would persist into the zero-free side, contradicting the proved absence of roots there.

The independently identified analytic minimum arm accounts for all listed minimum folds: by continuity through its connected t graph it has the known crossings, and the exact fixed-ratio census leaves no extra ones. The already identified analytic maximum arm has one phase double over every b_c<b<b_end; the complete census leaves no others. Both meet only at the actual cusp. Therefore the named cusp component exhausts the full projected and lifted finite-real discriminant to the right of the separating gap. This proves that it is the only component in the covered right region, not a claim of globally only one or two components when smaller ratios are included.

## Exact replays and dependencies

[Through the later ratio turn](CENSUS_THROUGH_LATER_TURN.md), then run ([4.82,6]) `python verify_single_fold_to_six.py`, ([6,20]) `python verify_single_fold_six_to_twenty.py`, ([20,∞)) `python verify_far_ratio_to_infinity.py`, and the independent zero-pin terminal enclosure `python verify_terminal_boundary_endpoint.py`. These are separate directed exact checks. The unbounded-ratio checker streams equal integer coefficient sums and evaluates boundary derivative faces directly to avoid storing several full derivative tensors. The formulas and exact guard thresholds are unchanged. See also [the far-ratio proof](terminal_maximum_far_ratio.md).
