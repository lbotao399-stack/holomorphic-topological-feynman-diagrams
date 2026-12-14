# A rational and algebraic distinction at graph 435

Among the [27 nine-label candidates](2026-12-13-twistor-uniform.md)
for the complete family, all 27 realize every allowed channel
for every nonzero rational direction on each of the first
[six tetrahedra](2026-12-13-twistor-first.md) and
[eight larger wheels](2026-12-13-twistor-wheels.md) in the
independent checks. On these fourteen examples **exactly 22 of
the 27** have the same property over the algebraic closure.
The five exceptions all fail at 435. The tests below use the
coefficients themselves and are conditional on the formal
channel convention. This statement about fourteen cases does
not assert sufficiency on the remaining cases.

Take a graph of class R$d$. Let $B$ be the nonzero bare channel
vector, and $Y_{eh}$ the channel vector of the first current on
edge $e$ in source component $h$. Choose $p$ with $B_p\ne0$.
For each $j\ne p$ form the three columns
$$
 Z_{ejh}=B_p Y_{eh,j}-B_jY_{eh,p}.
$$
The bare direction is available on the chosen labels in every
nonzero source direction by the cut test. Thus full rank for
every such direction is equivalent to
$$
           \operatorname{rank}\left[\sum_{j\ne p}x_jZ_{ejh}\right]_{e,h}=3
           \quad\text{for every } x\ne0 .
$$
Indeed a failure is precisely a nonzero functional killing the
bare and all first vectors at some nonzero direction. By the
constant combinations from the same cuts, every subsequent
prescribed nonzero direction permits insertion of a scalar one.
The full span at first order consequently persists at every
positive length in those ordered directions.

Clear denominators separately by row. Expand each three-row
determinant as a cubic in the $d$ coefficients $x_j$. Whenever
the resulting cubics span all $\binom{d+2}3$ coefficients, no
common projective zero exists even over the algebraic closure.
The [replay](2026-12-13-uniform-pencils.py) records this test
by the value 1 in the [receipt](2026-12-13-uniform-pencils.jsonl).
Other entries are primes. For these retain a basis of the cubics
with integer coefficients and remove the common divisor in each
cubic. Test every projective point over the indicated prime field
by setting the first nonzero coordinate to one. A rational common
zero would admit a primitive integer representative and give a
nonzero common zero in every such finite field.

At 435, numbering candidates from one in their
[stored order](2026-12-13-twistor-uniform.json), the primes are
41 for candidates 2, 9, 16 and 27, and 17 for candidate 22.
Deleting each of these five nine-edge sets from graph 435 leaves
six components. Hence the restricted cycle rank is $10-6=4$.
The rank-one cone argument requires at least five on this R3
graph over the algebraic closure, proving failure there.

Run from this directory on the ordered archives, or supply JSON
arrays of first tensors instead of archive directories.

~~~sh
python3 -B 2026-12-13-uniform-pencils.py /tmp/htftfirst /tmp/htf-wheels --indices 56 58 60 61 62 63 244 250 259 263 435 536 547 551 | cmp - 2026-12-13-uniform-pencils.jsonl
~~~
