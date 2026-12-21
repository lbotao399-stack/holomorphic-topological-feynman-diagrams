# Exact global finite-part sign on the physical fixed-q line

Fix q=162/215 and parameterize by z=1/b, t=q/(1+z−q). The physical domain is precisely 109/215<z<1. The normalized real source finite part C has exactly two zeros on this entire line:
`a ∈ (.528,.529), d ∈ (.8112,.8113).`
It is negative on both outer pieces, positive on (a,d). The root a belongs to the upper pin-constant curve (b>7/5 there), and d belongs to the lower pin-constant curve (b<7/5 there). This is a finite-part theorem, not by itself a count of bounded real-phase roots.

Let m be the complete elliptic tilted mean of x, namely the average with arcsine density and factor (1−qx)^−1/2. The exact normalized physical C sign is the sign of `−(A+B m)` with A and B given in the replay. Substitution of the literal physical fixed-q coordinates gives the quartic, up to the positive denominator z³(215z+53)²:
`P(z)=(1−z)(323575 z³+552765 z²−283155 z−92441)+(164045 z⁴+47824 z³−697590 z²+304664 z+46225)m.`
The replay reconstructs the rational identity from A and B, encloses m by the positive complete-elliptic series and geometric remainder, and transforms the quartic to degree-four Bernstein coefficients on the full closed z interval. Their signed order is −,+,+,+,− with exact strict interval inequalities. The classical Bernstein/Descartes variation bound gives at most two zeros counted with multiplicity in the interval (substitute the monotone rational coordinate that maps the physical interval to the positive half-line). Exact opposite-sign bracket endpoints prove both roots exist and are simple, and the endpoint signs give the order.

The literal A,B expressions are pinned in [the exact source checker](verify_full_second_left_tail_both_constant_signs.py); the same finite-part sign convention is established in [the all-ratio constant classification](../../../subject/foundations/nonlaman/mixed_four_terminal_all_ratio_constant_classification.md). Only this finite-part sign and the quartic's simple roots are needed here. No bounded-phase-root census or refined escape scaling is asserted from this calculation.

Independent exact BigInt replay reproduced all six endpoint signs and all five Bernstein control signs.
