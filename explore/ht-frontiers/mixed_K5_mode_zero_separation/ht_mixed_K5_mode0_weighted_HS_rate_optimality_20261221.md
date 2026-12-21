# Rational weight allocation and scoped rate ceiling for global mode0 HS

Companion to ht_mixed_K5_mode0_global_weighted_HS_repair_20261221.md,
SHA f9f0f1f6d011fd17a207e5386f1962ec1be8c24573f4597224bb600b8414b24d.
This optimizes the explicit sufficient dyadic-HS estimate, not
the physical mode0 error or the intrinsic rank of its kernel.

Allocate powers a,b to x,y on ordinary xy; powers 1-b,c to y,u
on ordinary yu; and powers 1-c,1-a to u,x on half ux.
Let m be the minimal common-anchor exponent in the square
edge error estimate, so its trace convergence degree is m/4
when m<2 and individual mass criteria are strict. Three
particularly constraining common anchors give
[
 6a+6b+m\le6,\qquad
 -4b+8c+m\le2,\qquad
 -2a-8c+m\le-2.
]
They are respectively ordinary xy at negative x, ordinary yu
at positive x, and half ux at positive x as follows from the
actual powers (3/2,1/2,1), (3/2,1,1), (1/2,2,1).
Individual integrability on half ux requires a>1/6 at the
negative x anchor of x, and c>3/8 at the positive x anchor of u.

Combine the three inequalities with positive weights
1/4,3/8,3/8 to obtain (m\le3/2-3a/4<11/8\).
This is an elementary exact dual ceiling for this rate recipe.
Conversely choose a just above 1/6 and
[
 b=3/4-7a/8,\qquad c=7/16-11a/32,
 \qquad m=3/2-3a/4 .
]
All three active rates saturate; all other common-anchor rates
are strictly bigger (verify at a=1/6 where b=29/48,
c=73/192 and by continuity). All individual site powers are
strictly below threshold for these nearby admissible choices.
Thus for any arbitrarily small positive loss in the exponent,
the sufficient global bound from the companion theorem can reach
(O(N^{-11/32+\text{loss}})); the hidden constant may diverge
as a tends to its excluded critical value. This is not a claim
of an actual rate lower bound.

A simple stable rational choice is
(a=7/40,b=3/5,c=61/160). Its actual ordinary common-edge
margins are both at least 27/20, the half common margin is
at least 7/5, and the least positive individual mass margin
is 1/20. Therefore one can state the clean explicit
(O(N^{-27/80})) global trace error using the same positive
Neumann or time-cut Gaussian approximation, without an
ideal-anchor supremum and without claiming a small numerical
constant or a finite period endpoint.
