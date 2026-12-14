# Four wheel tensors distinguish rational and real direction tests

The [uniform graph test](2026-12-13-twistor-uniform.md) leaves
27 nine-edge candidates for the family of 424 tensors. Number
them from 1 to 27 in the order of `all_nine.survivors` in the
[cut data](2026-12-13-twistor-uniform.json).
On graphs 435, 442, 454 and 484 each candidate allows constant
padding and realizes all four formal channels in **every nonzero
direction over a solvable extension** of the rationals.

Over the reals, exactly two of the 27 survive these four graphs,
candidates 24 and 26. They also pass over the algebraic closure
on the four graphs. Thus any single nine-edge choice satisfying
the stated requirements for every real direction on all 424
graphs must be one of
$$
 (2,3,4,7,10,11,12,14,15),\qquad (2,4,5,7,10,11,12,14,15).
$$
This is a necessary condition on the full family. The new point
is that the algebraic obstructions in the dimension count have
**real** witnesses.

## Exceptional directions

The [calculation](2026-12-13-nine-fields.py) gives the following
complete list of exceptions on the four graphs. Each row is
one Galois orbit of six projective directions. Within a row the
same six directions apply to every listed candidate.

| Orbit | Graph | Candidates | Real directions |
| ---: | ---: | --- | ---: |
| 1 | 435 | 2, 9, 16 | 6 |
| 2 | 435 | 22 | 4 |
| 3 | 435 | 27 | 4 |
| 4 | 442 | 1, 3, 7, 8, 10, 14, 15, 17, 21, 25 | 4 |
| 5 | 442 | 22 | 6 |
| 6 | 454 | 6, 7, 13, 14, 20, 21, 22, 27 | 4 |
| 7 | 454 | 23 | 2 |
| 8 | 484 | 4, 5, 7, 11, 12, 14, 18, 19, 21 | 4 |

All eight sextics have full symmetric group, with joint group
$S_6^8$. Thus there are exactly 48 different exceptional
directions, of which 34 are real. For a fixed nonzero direction
at most ten candidates fail on any of the four graphs combined,
with equality at each real direction of orbit 4. At least 17
of the 27 therefore work simultaneously at any specified
direction. Every defective graph and candidate pair has only
six exceptions, so every word of prescribed directions containing
seven projectively distinct ones realizes full span on **all**
the candidate sets. Indeed use a good slot for the first moment
and pad the remaining slots with constant combinations. No
commutation of operators is needed here, only multiplication of
the scalar readings.

## Proof and exact checks

Use the three channel differences killing the bare vector from
the [pencil test](2026-12-13-uniform-pencils.md). For each of the
nine chosen edges they form a row of three linear forms in the
source direction. Flatten these rows to choose a rational basis,
which preserves the rank test after specialization. With at least
five basis rows, the replay checks that the three-row minors span
all ten degree-three monomials. With four basis rows, take the
four cubic minors and apply the
[commuting multiplication matrix calculation](2026-12-13-wheel-rank.md#solving-the-exceptional-directions).
In each such case this gives an irreducible sextic $P$ and an
explicit polynomial $g$, with exceptional directions precisely
$[1:t:g(t)]$ for roots $t$ of $P$. Division in the rational
polynomial ring verifies every substitution. Repeated orbits
are checked by equality of the full certificates, including
$g$. The real counts use Sturm's sequence from $P,P'$ by
successive negated remainders and the signs of the leading
terms at both infinities.

For each sextic the prime factorizations in the
[receipt](2026-12-13-nine-fields.json) certify irreducibility,
a transposition after taking a power and a five-cycle, as in
the [arithmetic check](2026-12-13-wheel-rank.md#arithmetic-checks).
For the eight discriminants the matrix of nonresidue indicators
at $2003,2011,2017,2027,2029,2039,2053,2063$ has determinant
one over $\mathbb F_2$. The [product criterion](2026-12-13-cubic-fields.md#a-product-criterion)
gives the joint group. A source point in two different orbits
would have coordinate ratios lying in the intersection of the
two splitting fields, contradicting its degree six. An extension
contained in a solvable Galois extension cannot contain even one
of these degree-six points, since its normal closure has group
$S_6$.

From this directory one may reproduce the full polynomials and
check the arithmetic receipt against the four ordered coefficient
arrays. The input also accepts a wheel archive directory.

~~~sh
base=../../explore/circuit-general/twistor-completion/first
python3 -B 2026-12-13-nine-fields.py "$base/wheels.json" "$base/prior.json" --indices 435 442 454 484 --export /tmp/four-sextics.json | cmp - 2026-12-13-nine-fields.json
~~~
