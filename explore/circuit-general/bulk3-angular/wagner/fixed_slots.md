# Six original edge slots work before the sources are known

Use the [oriented bulk3 census](../../fiveloop/enum_d3.json) and its
[unit sources, currents and word convention](../README.md#current-and-orientation-conventions).
A graphwise recovery means a linear combination of words that is one
pointwise, before multiplication by the bare integrand. Coefficients
may depend on the sources and directions but are independent of all
resistances. The graph list is fixed before choosing the frame.

**Theorem.** In each of the following four families use just its five
displayed graphs. On all twenty permit the same zero-based edge slots
$$
             8,\ 10,\ 12,\ 13,\ 14,\ 15.
$$
For every nonsingular rational source frame and every ordered list
of nonzero rational directions, all five numbers
$$
             1,\quad\zeta(3),\quad\zeta(5),\quad\zeta(3)^2,\quad\zeta(7)
$$
are rational linear combinations of the corresponding original word
integrals in **each** family. The list may be empty and repetitions are
allowed. Six is the minimum for five fixed graphwise recoveries per
family, even if the only currents tested are exact Ohmic solutions on
positive resistances.

| Family | Fixed indices in row order | Bare coefficient rows |
|---|---|---|
| V8_1 | 97, 98, 100, 102, 109 | [First table](../path_bare.csv) |
| V8_2 | 206, 208, 209, 211, 212 | [Second table](../more_bare.csv) |
| V8_3 | 279, 280, 283, 285, 287 | [Second table](../more_bare.csv) |
| V8_4 | 320, 325, 326, 327, 328 | [320](320.json), [325](325.json), [326](326.json), [327](327.json), [328](328.json) |

The [earlier adaptive result](../../../../notes/reviews/2026-12-13-more-bare.support.md)
allows the five graphs to vary with the frame. The general upper bound
on individual V8_4 words remains the [weight-eight alternating bound](../star-triangle/weight-eight.md).
The present theorem gives an inclusion for their span. It uses no
assumption about rational independence of periods.

## Constructive proof

Delete the six slots. For every displayed graph the four sources now lie
in four distinct components. For each component containing a source,
sum Kirchhoff's equations over it, counting outgoing edges positively.
The resulting four signed rows on the six slots read the four sources,
in order. The [certificate](fixed_slots.json) gives all eighty rows.
For each direction, evaluating that direction on the first three source
vectors gives a nonzero triple. Take the first nonzero entry and divide
the corresponding cut current in that direction by this entry. The result
is one at every positive resistance. Multiplying in the prescribed order
gives the required word combination.

After integration divide by the fifth power of the determinant of the
first three sources. This restores the unit bare row by multilinearity
in the five cycle blocks. Left multiply the resulting column of five
numbers by the inverse of the coefficient matrix in the certificate.
The inverse is given over the rationals for each family, in displayed
column order. For example the V8_4 determinant is
$$
 -\frac{557809944109156762612584152413}
 {1209114914161727272963697699493563596800000000000000000}.
$$
This proves the assertion for arbitrary lengths, including repeated slots.

## Necessity for actual currents

Suppose two sources are still connected in the complement. Choose one
direction to inject one at the first and remove one at the second,
zero elsewhere. Extend this balanced dipole to a rational basis of the
three-dimensional balanced space. This is a nonsingular frame. Put
resistance $T\ge1$ on every allowed slot and one elsewhere.

For fixed injections the Ohmic flow minimizes the sum of resistance
times squared current. Indeed the difference from any other flow is
divergence-free and hence orthogonal to the potential differences.
For the dipole the complementary path is a competitor of energy at
most eleven. Every selected current in this direction has absolute
value at most $\sqrt{11/T}$. In each other direction a single fixed
tree flow of unweighted energy $E$ bounds the minimum by $ET$.
Each selected current in that direction has absolute value at most
$\sqrt E$. Every allowed word containing the dipole direction therefore
tends to zero when $T$ increases without bound. This rules out a
pointwise identity equal to one, even using mixed words of any fixed
positive length containing that direction.

It remains to count slots, without using any integral values. Test
all $\binom{16}{5}=4368$ choices against all 93 V8_4 graphs. Just 12
choices separate all four sources on at least five graphs. None of
these 12 do so on five of the 38 V8_3 graphs. A smaller choice can
always be enlarged. This proves the minimum, including the freedom
to choose any historical graph list in advance. This argument only
excludes graphwise recovery before integration.

Run `python -B fixed_slots.py | cmp - fixed_slots.json` here.
The [independent check](../../../../notes/reviews/2026-12-13-fixed-slots.md)
counts enclosing cuts directly and verifies the four matrices.
