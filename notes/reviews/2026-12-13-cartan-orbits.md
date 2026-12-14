# Orbit ranks from the original 18 resistances

The [orbit calculation](../../explore/five-d-cs-costello/order-six/cartan/orbits.md)
takes all six test rows separately before making any shifts by
known powers. Its ranks sum to 65, and the three known tests have
rank sum 32. I checked the upper bounds directly on all original
velocities. The [second evaluation](2026-12-13-cartan-orbits.py)
recovers 24 of the 65 orbit rows in full from the signed split-edge
forms, covering every core and all 599 placements. This includes the
whole rank calculation at one example of each of the three outcomes.

## Before integration

Start with the list of the 598 surviving placements and reinstate
1308. Generate the original velocities by suppression both with and
without the archived 188 contacts. For each of the six powers in
order $0,3,5,2,4,6$ the velocity has 36 entries on 18 edges.
Stack these over each core without deleting any coordinate. The
integer matrix has rank six on the five planar cores. On every
other core the fifth and sixth powers vanish already in these
raw arrays. On the Petersen core every pair at powers zero and
three satisfies $5W_0+6W_3=0$. These elementary checks give all
three upper bounds without using the interior cut test on
the inserted velocities.

To identify the planar cases, choose the cyclic order of the three
neighbors at every vertex, up to simultaneous reversal. For each
of $2^9$ choices per core, take directed-edge cycles by sending
$uv$ to $vw$, where $w$ follows $u$ at $v$. Attaching a disk to
each such cycle gives an oriented closed surface by the prescribed
vertex orders. Its Euler characteristic is $10-15$ plus the number
of cycles. Every sphere embedding gives one of these orders, and
seven cycles suffice for the sphere. Exactly cores 51, 53, 56, 59,
64 have such orders, one choice each. Every other maximum is five.
This test uses 7,168 rotation systems.

## Averaging the scalar densities

The ambient length contraction changes sign under an odd permutation.
At the same time the orientation of the positive integration chart
changes by that sign. The scalar multiplying the contraction is
therefore averaged without a character. Absolute Jacobians can
equivalently be computed on the unit length-sum simplex. Uniform
averaging after any allowed combination of individual placement
permutations is the same as averaging before. On every core the
dimension modulo the three known tests cannot increase on taking
the common average. Indeed the linear map of averaging sends the
known subspace onto the averaged known subspace and induces a
surjection of the corresponding quotient spaces.

Use the census automorphisms of the ten-vertex adjacency matrices,
acting by edge permutations. The independent calculation uses the
[123-node rational mark rule](../../explore/five-d-cs-costello/order-six/cartan/core.md)
with every original split length in the incidence and Pfaffian
calculation. The first seed of every core and every seed of
50, 64, 65 give 4,144 placement and length settings. This is
509,712 cubature point evaluations before the test columns.
Every reconstructed entry agrees modulo $1000000007$ with the
15-length replay using 64 tensor product nodes. The [receipt](2026-12-13-cartan-orbits.json)
records all 144 comparisons in the form of the reproduced values,
together with the hashes before adding placements and length settings.

Finally recompute the square minors on all 14 archived matrices and
the ranks of their three known columns. Every minor is a unit.
The full orbit rank thus attains the upper bound allowed even by the
uncut velocity matrices. Subtracting the known ranks gives the same
$65-32=33$ lower bound as the direct argument. This conclusion
concerns functions of the common lengths before integration.

Run from the repository root with the signed triangle stream.

~~~sh
python3 -B explore/five-d-cs-costello/order-six/cartan/star.py --rows /tmp/star.jsonl | cmp - explore/five-d-cs-costello/order-six/cartan/star.json
python3 -B notes/reviews/2026-12-13-cartan-orbits.py /tmp/star.jsonl | cmp - notes/reviews/2026-12-13-cartan-orbits.json
~~~
