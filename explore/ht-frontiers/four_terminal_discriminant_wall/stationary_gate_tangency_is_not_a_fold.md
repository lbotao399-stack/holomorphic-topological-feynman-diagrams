# An actual intermediate stationary-gate tangency, without a physical fold

The normalized physical four-terminal profile has a genuine quadratic turn of its **stationary-inflection gate** at an exact enclosed point in the open radius-10⁻⁷ box centered at
(b,t,xi)=(3.951493896027316,.3782788743389818,−1.631462349038802).
There the maximal phase slope and its t derivative both vanish: A=A_t=0 for A(b,t)=max_xi G′(b,t,xi), while A_b>0 and A_tt>0. The profile value there is strictly positive. This is therefore not a physical double-root pin; a whole neighborhood has exactly one simple real physical root. In particular the single monotone stationary gate used near the cusp does not extend unchanged beyond this intermediate ratio.

## Exact enclosure and analytic identity

Work in the p-specific independently checked physical F normalization of the certified cusp tube; G=e^(−xi) F. Put D=F_xi−F. The exact replay finds a unique zero in the stated box of (D,D_xi,D_t), using the inverse of the rational center Jacobian as interval fixed-point preconditioner. The largest inward Jacobian row norm is below .002386, and the maximum centered residual divided by the radius is below .000202. The replay also bounds F in (.05355,.05359), D_b>0, D_xixi<0, and D_tt−D_(xi t)^2/D_xixi>0 throughout that box. The centered master uses correct residual tilted powers and exact rational beta/arcsine moments.

The sharp decreasing-density and all-ratio constant results apply on a neighborhood: b is above threshold and t<.81, so C>0. Hence G″ has at most one sign change, and the checked D_xixi<0 at D=D_xi=0 makes that phase the unique inflection I and the global maximum of G′. The inflection graph persists analytically. At the enclosed point stationarity gives A_b=e^(−I)D_b and A_t=0, and differentiating once more in t gives
A_tt=e^(−I)[D_tt−D_(xi t)^2/D_xixi].
The A=0 locus is therefore locally an analytic ratio graph b=b(t) with b′=0 and b″=−A_tt/A_b strictly negative, in (−9.224,−9.199). For b just below the enclosed b_* there are two distinct stationary-gate pin values near t_*, whereas just above b_* there are none locally. Their full t separation is 2 sqrt(2/|b″|) sqrt(b_*−b)+O(b_*−b), with exact leading coefficient in (.931,.933).

## Why the gate turn is not a physical fold

At the gate point G has one stationary phase, and its value there is positive. Take a small phase bracket about it where F>0 and where G′ is strictly negative at both ends. Those signs persist for nearby pins. The one-turn shape of G′ and the continuing inflection inside the bracket place any stationary phases within that bracket. Every such stationary value is therefore positive. The left physical tail is positive and the right one negative, and there is no stationary zero. It follows that there is exactly one simple real physical root on a pin neighborhood: G either decreases throughout or its intermediate extrema both stay positive. The gate points change the number of stationary phases, not the number of physical zeros. This proof makes no claim about other A=0 points farther from the enclosed ratio turn.

## Explicit physical no-fold box

The no-fold neighborhood can be made explicit: use the entire max-norm radius-10⁻⁷ pin rectangle about the displayed rational (b,t) center. On both exact phase fences xi=center±1/25 the replay encloses D<0; at the left G″>0 and at the right G″<0. On the entire phase bracket the centered value/derivative estimate gives F>.04219 uniformly. Thus the single curvature crossing lies inside the bracket, every stationary phase is inside it, and all stationary profile values are positive. The strict physical tails give exactly one simple real root on the entire pin rectangle. The expanded exact replay exits 0.
