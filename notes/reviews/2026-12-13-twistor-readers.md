# Constant combinations and cubic pencils on six twistor tensors

For each of the [six historical tensors](2026-12-13-twistor-first.md)
the [selected edge sets](../../explore/circuit-general/twistor-completion/first/readers.json)
pass an independent test using cut sums and symbolic determinants.

Remove the six selected edges from the original graph. The remainder
has four connected components. In the first three components sum
the signed incidence rows on the removed edges to obtain a three by
six matrix. Their three charge sums form a square matrix whose
determinants, in case order $56,58,60,61,62,63$, are
$$
                   5,-9,-5,24,-10,-36.
$$
Multiplying the incidence sums by the inverse charge matrix gives
the three constant combinations recorded in the
[receipt](2026-12-13-twistor-readers.json). Their pointwise values
on the six currents are the three coordinate vectors by conservation.
The replay checks these same identities against both integrated
channels of the first currents. Consequently a subsequent prescribed
nonzero rational direction can contribute a scalar one by an
appropriate rational combination of readings.

On the chosen triple write the first moments as two three-column
matrices, one for each channel. The determinant of their pencil
is an irreducible cubic over the rationals, checked by polynomial
factorization. It cannot vanish on any nonzero rational pair of
pencil coefficients, including the point at infinity. Thus the
two channel columns of readings in any prescribed nonzero rational
direction have rank two. A second triple sharing two edges gives
a nonzero resultant with the first, so the four-edge statement
continues to hold over an algebraic closure. These arguments use
formal channel coefficients.

For minimality **when the construction uses constant combinations**,
let $k$ be the number of selected edges and $r$ the rank of the
cycle matrix restricted to them. Pointwise conservation combinations
have at most $k-r$ independent rows. Three independent constants
require $k-r\ge3$. A channel functional annihilating the nonzero
bare pair leaves three first-current columns in the cycle space,
since the integrated divergence is the source times the bare pair.
Universal first-direction rank two requires these columns to have
rank three. Otherwise a rational direction in their kernel would
leave just the bare line. Hence $r\ge3$ and $k\ge6$.
The replay verifies both ranks and the full six by six determinant.

The [full cut table](2026-12-13-twistor-cuts-121.json) also checks
every one of the 121 nonzero tetrahedral R1 tensors. The smallest
absolute charge determinant is one, and every resultant has at
least 424 bits. See the [separate common-index tests](2026-12-13-disjoint-121.md).

~~~sh
python3 -B 2026-12-13-twistor-readers.py --all | cmp - 2026-12-13-twistor-cuts-121.json
python3 -B 2026-12-13-twistor-readers.py | cmp - 2026-12-13-twistor-readers.json
~~~
