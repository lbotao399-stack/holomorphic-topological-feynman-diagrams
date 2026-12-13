# Detecting the density of graph 29 with currents

Of the four zeros in the [historical table](historical.csv), three have
identically zero density. Graph 29 has nonzero density. Its bare integral
vanishes because exchanging vertices 1 and 3 preserves the sources and
reverses the oriented density. [graph29.py](graph29.py) verifies this
sign directly on all 330,186 monomials of the numerator.

**Result.** At the original sources on this graph, for any ordered list
of at least two nonzero rational directions in the holomorphic current
space, the span over original edge choices equals
$$
 \mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5).
$$
The [complete first tensor](graph29.json) has real rank two. With
only one insertion in a fixed nonzero rational direction, the rational
coefficient matrix on the three channels has rank exactly two.
This latter statement concerns coefficients, with no assumption on
arithmetic independence.

## Integrating before taking the symmetry quotient

All indices start at zero. Use the [linear minor](../twistor-linear-height/README.md)
with tree edges $0,1,2,5,8,9$ and denominator $U^7$. The first two
slots on vertices 2 and 4 are distinguished in the four branch edges
$5,6,9,10$, ordered as $25,26,45,46$. For every inserted current on
edge $e$ with direction $a$, multiply by
$$
 \frac{\sum_{T} y_{e,T}^a\prod_{j\notin T}t_j}{U},
 \qquad U=\sum_{T}\prod_{j\notin T}t_j.
$$
Here $T$ runs over 180 spanning trees and $y_{e,T}$ routes the original
sources on that tree. Keep the positive moment convention. Each
displacement derivative contributes an additional minus sign.

Group both the bare numerator and the inserted polynomials by the
four branch powers. For a pair of groups add their exponents and then
add one to obtain the four indices $a,b,c,d$. At level $q$ equal to
seven plus the word length the two series moves and one parallel
move produce a single edge joining 5 and 6 of index $a+b+c+d-q$.
The multiplier is
$$
 \mathrm B(a,b)\mathrm B(c,d)\mathrm B(q-a-b,q-c-d).
$$
All arguments and the final power are strictly positive. The terminal
graph is the wheel with hub 5 and four spokes. [Radial residues](../twistor-wheel-periods/wheel_terms.py)
give the three possible channels. The
[other evaluation](../../../notes/reviews/2026-12-13-graph29.md)
uses a different tree, first eliminates both bivalent vertices at
level seven with their source moments, then computes the reduced
currents by grounded Laplacians. The 362,436 shared wheel coefficients
and all integrated channels agree.

## Rank

The transposition exchanges edge pairs $(0,1),(3,7),(4,8)$ and
fixes all other edges. First moments change sign under it. The current
law at vertex 1 gives the moment on 0 as the sum of those on 3 and 4.
Thus two rows suffice at fixed direction. The interval determinant
in the [receipt](graph29.json) proves real rank two on edges 3 and 4.

In direction $(x,y)$ form a matrix with columns ordered as
$1,\zeta(3),\zeta(5)$ and rows the first moments on edges 3 and 4
and the repeated second moment on edge 3. Its determinant is homogeneous
of degree four. After multiplying by $58414533672403206144000000$
the integer quartic on the projective points
$(1,0),\ldots,(1,6),(0,1)$ has residues
$$
 3,5,1,3,6,2,1,6\pmod 7.
$$
Clearing denominators and taking a primitive integer pair therefore
rules out every nonzero rational zero. The two first rows already have
rank two. A divergence sum removes a prescribed slot at the cost of
its source entry. Vertices 0 and 1 have linearly independent sources,
so at least one such entry is nonzero. Thus a pair of proportional
directions recovers all three rows at order two. For two independent
directions the same argument recovers the first moments in both
coordinate directions. The [independent three-row minor](../../../notes/reviews/2026-12-13-graph29.md)
is nonzero. Removing further slots proves the claim at all higher
orders. The [wheel bound](earlier.md) supplies the reverse inclusion.

~~~sh
python -B graph29.py | diff - graph29.json
python -B ../../../notes/reviews/verify_20261213_graph29.py
~~~
