# Physical four-terminal root census in the joint equal-ratio and late-time corner

Set \(\epsilon=\eta-1/6>0\), \(\delta=1-1/b\), and let \(r_\epsilon\) be the small positive root of the [limiting scaled profile](../FOUR_TERMINAL_JOINT_CORNER_LOCAL_ROOT_CENSUS.md). Let \(L_c=4e^{\gamma-2}\) and \(\lambda=\delta/r_\epsilon\).

**Completed uniform result.** The [all-matched-ratio census](UNIFORM_MATCHED_CENSUS.md), including the [unbounded subcritical](UNBOUNDED_SUBCRITICAL.md) and [unbounded supercritical](UNBOUNDED_SUPERCRITICAL.md) proofs, covers every fixed compact subset of positive matched ratios on the stated asymptotic path. The three exact thresholds give the type and multiplicity of each finite real root. The earlier claims below describe the component proof windows.

- **Separated ratios.** On any fixed compact set strictly below \(L_c\), there are exactly [two simple physical real roots](SEPARATED_BELOW.md), one bounded and one at positive phase of order \(1/\delta\). On any fixed compact set strictly above \(L_c\), there is exactly [one simple physical real root](SEPARATED_ABOVE.md), the old positive root. The proof covers the far negative tail, not only a compact interval.
- **Bounded refined window at the tail threshold.** Let \(\delta_c\) be the [corrected physical endpoint threshold](../FOUR_TERMINAL_JOINT_CORNER_CRITICAL_TAIL_DRIFT.md) and \(\Theta=\log(\delta/\delta_c)/(\delta_c/\epsilon)^{3/2}\). For every fixed bounded \(\Theta\) range, the [whole real-axis census](BOUNDED_WATSON_CENSUS.md) retains the old positive root and resolves the separate negative branches: one simple for \(\Theta\le0\), two simple for \(0<\Theta<\Theta_f\), one double at the [actual fold](WATSON_FOLD.md), and none above it. This includes a moving arbitrarily small positive \(\Theta\); that root escapes farther into the negative tail. This window does not extend to all unbounded \(\Theta\).
- **The zero-phase threshold is different.** At \(L_0=4e^{\gamma-8/3}\), the [exact zero-phase drift](ZERO_PHASE.md) has a negative shift. At the nominal ratio \(L_0\), the bounded root is already on the negative side. This does not identify the \(\Theta\) fold or the onset of the old root.

The windows use independent estimates: [finite-phase matching](../FOUR_TERMINAL_JOINT_CORNER_MATCHED_FINITE_PHASE.md), [positive small-scaled-phase bridge](POSITIVE_BRIDGE.md), [uniform old-root tail](FAR_RIGHT.md), and [Watson jets](WATSON_JETS.md) with an [intermediate negative branch](INTERMEDIATE_BRANCH.md). No global-atlas or global-curvature premise is used. The completed result treats ratios approaching \(L_c\) by matching the two unbounded regimes to the bounded refined census. Ratios tending to zero or infinity are not included.

### Exact coefficient replay

The four exact symbolic checkers were independently replayed. Let `U` be [the pinned angular input](../../../certificates/ht-four-terminal-global-to-seven-tenths/inputs/scaled_u.json); let `D` be [the isolated symbolic density generator](density_symbolic.py). It contains only the polynomial prelude defining the physical density numerator and denominator; the checkers do not dispatch the older cell atlas. From this directory, with Python 3 and SymPy:

```sh
python3 check_right.py "$U"
python3 check_zero.py "$U"
python3 check_watson.py "$D" "$U"
python3 check_jet.py "$D"
```

### Adjacent regime \(\lambda\to0\)

The [born positive root](VANISHING_RATIO_LOCAL.md) is uniquely simple on its fixed multiplicative window with \(\xi=\lambda^{-1}-1/2+o(1)\), without a restriction on the rate of vanishing. No root remains at bounded phase, and the other old positive root is separate. When \(\epsilon^2\le\lambda\to0\), the [real-axis extension](VANISHING_RATIO_FULL_AXIS.md) proves these are exactly the two real roots. The all-rate local result does not assert a global count for \(\lambda<\epsilon^2\).

### Full adjacent census at arbitrary vanishing rate

The [adaptive nonpositive phase estimate](VANISHING_RATIO_NEGATIVE_BRIDGE.md) and [relative-error positive phase bridge](VANISHING_RATIO_ARBITRARY_AXIS.md) remove the former rate restriction for the full-axis statement. For every \(\lambda\to0\) on the stated joint path, including super-exponentially small ratios, there are exactly two simple real roots and both are positive. The older polynomial-rate proof remains a simpler subcase. No conclusion for \(\lambda\to\infty\) is inferred here.

### Uniform two-parameter completion

The [divergent-ratio proof](DIVERGENT_RATIO_AXIS.md) shows that when \(\lambda\to\infty\), \(\epsilon\to0^+\), and \(\delta\to0^+\), only the old simple positive root survives, without requiring \(\log(1/\delta)\sim1/\epsilon\). Together with the vanishing and compact ratio results, it gives the [complete six-row phase census in a common two-parameter rectangle](JOINT_RECTANGLE_CENSUS.md). There is no rate condition coupling \(\epsilon\) and \(\delta\) within this rectangle. Its cutoff is existential, not numerical; the theorem is for this graph and joint corner, not arbitrary paths with \(\eta\le1/6\) or nonreal roots.

### Independent subcritical physical side

For \(0<\eta\le1/6\) and sufficiently small \(\delta\), the [subcritical physical proof](SUBCRITICAL_AXIS.md) gives exactly one simple positive root on the whole real phase axis, uniformly in that \(\eta\) range. This includes the phase parameter \(\eta=1/6\) and does not use a supercritical limit argument. The \(\eta=0\) angular value is a limiting boundary, not a separately normalized physical claim.

The [two-sided rectangle and signed old-root shift](TWO_SIDED_RECTANGLE.md) combine the independent physical proofs across \(\eta=1/6\). In addition to the count, the first physical phase correction of the old branch is strictly negative throughout \(|\eta-1/6|\le1/100\). The exact four-gate replay uses the pinned angular input and a compact root interval \((2,9/4)\), not a guessed root.

The first shift of the persistent old branch is now certified strictly negative throughout \(0<\eta\le1\). See the [first closed parameter range](OLD_SHIFT_TO_HALF.md) and the [second range](OLD_SHIFT_HALF_TO_ONE.md). The second proof bounds the reduced moment coefficients directly and does not divide by the polynomial \(B\) when its sign changes. This is the old-branch location correction, not a new whole-axis count outside the joint-corner rectangle.

The [large-\(\eta\) extension](OLD_SHIFT_ABOVE_ONE.md) closes the **old-branch first-shift sign for every finite positive \(\eta\)**. It is a fixed-\(\eta\) physical expansion uniform on compact \(\eta\) sets; only its coefficient, not the joint phase expansion, is shown to approach \(-31/14\) as \(\eta\to\infty\). The rational fixed and moving box checks passed independent pinned replay.
