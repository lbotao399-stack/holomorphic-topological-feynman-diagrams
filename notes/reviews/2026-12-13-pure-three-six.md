# Internal check of the sixth map in the neutral two-flavour complex

I checked the [sixth-order argument](../../explore/physics/3d-induced-level/pure_three_six_complete.md)
by evaluating a smaller necessary condition. The
[independent implementation](2026-12-13-pure-three-six.py)
uses the grouped two-loop paths and cycles from the
[fourth-order calculation](../../explore/physics/3d-induced-level/pure_three_four_complete.py)
with ordinary negative-exponent differentiation on poles.
For the last row I set all unmarked momenta and the second
marked momentum to zero. Only strictly positive powers of the
first marked momentum are needed.

If the marks in order are $\psi_{i,d},\psi_{l,e}$, a term
of degree $d-j>0$ in this specialization has multiplier
$$
 \frac{(-1)^{i+l}}{q_i q_l}\binom dj
$$
and two added scalars $\phi_{3-i,j},\phi_{3-l,e}$,
including their constant terms when an index is zero. The
exchanged assignment has the opposite orientation. With
both new scalar factors included, the original count of
each scalar relative to the corresponding partner count
has increased by two. Thus after removing the marks and
omitting all constant factors, the condition for retaining
both poles is that each species occur in at least three
positive scalar positions. This gives a direct test without
differentiating any Laurent symbols.

In the order-six equation the direct term on $X$ leaves the
spectator $c_3$, while a classical boundary has zero double
curl. The signs on the two remaining terms agree when the
first two lift equations use successive coefficients with
plus signs. Corrections by boundaries cancel by
$Q_2^2+DQ_4+Q_4D=0$. The separation by derivative order
must take place **before** specializing the marked momenta.
In the full calculation the free positions distinguish those
orders, since the primitive contribution has simple double
curl and all other terms come from the two-curl formula on
cycles. The restricted source and target primitive lists
therefore test a necessary condition at the original weight.

Even on this specialization the [ranks](2026-12-13-pure-three-six.json)
increase from 399 to 400 at $b=2$ and from 398 to 399 at
$b=-2$. The test at $b=3$ likewise gives 399 to 400.
Species exchange covers the reciprocal ratios. This verifies
the exclusion of the positive double charge and agrees with
the direct polynomial obstruction at the other ratios.

~~~sh
python3 -B notes/reviews/2026-12-13-pure-three-six.py | cmp - notes/reviews/2026-12-13-pure-three-six.json
~~~
