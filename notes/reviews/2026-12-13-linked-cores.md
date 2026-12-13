# Review of the 69 simple closures

The [independent replay](2026-12-13-linked-cores.py) reads the
[original census](../../explore/five-d-cs-costello/order-six/census/graphs_10.json)
and the 19 [local tables](../../explore/five-d-cs-costello/order-six/links/local.json).
It checks the ten-segment forms, the original nineteen-segment signs,
the scalar integrations and all colour sums against the
[integrated archive](../../explore/five-d-cs-costello/order-six/links/cuts.json).
All rational comparisons are exact.
The [receipt](2026-12-13-linked-cores.json) records the sampled forms,
signed charts, scalar counts by pole, and normalized result.

## Signs and local tests

Every local labelling is checked against its original chains, including
the marked vertices and both links. The verifier forms the ten-segment
incidence matrix with the two bivalent source vertices still present.
A grounded inverse gives the two coordinate currents and a third
unit crossing. Its voltage at the other socket determines $F/B$.
After subtracting the voltage of the unit crossing times the socket
current, the remaining components give $V/B,W/B$.
Here $B$ is the cycle determinant, checked against the grounded
conductance determinant times the product of all ten resistances.

An integral nullspace basis is oriented by its three chord columns.
With $d(\sum t)$ first and the six holomorphic rows next, append
three exterior rows to the ten-column matrix. The three crossing
rows give $Q$. For $L$ append two metric-differential rows and one
crossing row, summing the 27 ordered contractions with the inverse
metric. This uses all ten original coordinates. Divide by the sum
of the ten lengths and include $(-1)^{i+j}$ for moving the downstream
fractions on paths $i,j$ to the end. The denominator powers on $L$
are read from its time degree. All 76 exact tests agree.

For each whole graph put the left triangular cycle pair first,
then the three right cycles and the link cycle running through
the left diamond from its upper terminal to its lower terminal.
Take the determinant of the original grounded incidence rows stacked
over these six rows. Its absolute value must equal the spanning tree
count. Multiply its sign by the permutation taking original segment
order to left, right and the two links, including the moves of all
fraction columns to their local ends. The global convention contributes
one common minus sign, checked against the full exterior product.
This gives 37 positive and 32 negative orientations. The
[original exterior evaluator](2026-12-13-towers.py) reproduces the
predictions on two distinct nonzero charts of **each** graph.
The trace of this computation uses no sign from the integrated archive.

## Direct simplex and scalar reduction

The replay integrates the two-link expression before the
[completed-side polynomial simplification](../../explore/five-d-cs-costello/order-six/links/local.md#two-powers-of-the-determinant-cancel-after-closing-the-side).
Call the determinants and two-forest numerators on the five- and
eight-edge sides $A,F$ and $B,G$. The side lengths are the path
totals, with two downstream fractions per side. Define
$$
 H=F/A+G/B+e+f,\qquad U=ABH,\qquad
 (a,b,j,z)=\frac1H(F/A,G/B,f,e).
$$
Here $e,f$ are the two links, in socket order. In the normalized
source order $(1,0),(-1,1),(c,d),(-c,-1-d)$ let
$(u,w)$ be the left pair of source voltage numerators divided by $F$
and $(g,h)$ the right pair divided by $G$, each in its own local frame.
Write $L_A,Q_A$ and $L_B,Q_B$ for the two local numerators on
each side. Set
$$
 x=cbg-au,\quad y=j-aw-b(dg+h),\quad
 X=-x,\quad Y=c(j-aw-bh)-adu .
$$
The left angular data are $L=L_A(x,y)$ and $p=Q_A/F$.
For the right, with $\lambda=2$ or $3$ the local denominator power,
use
$$
 R=\frac{B^{2-\lambda}}G\,c^3 L_B(X/c,Y/c),
 \qquad S=Q_B/G^2 .
$$
This use of $c$ has no singularity because the local polynomial has
degree at most two in the socket current. Expanding directly gives
the following density, up to the orientation just checked,
$$
 -\frac{aG}{8 B\,A^{7/2} B^{7/2} H^{5/2}}
 \left[
 R\big(uL+(au+2cbg)p\big)
 +c^3 b S\big(3uL+(9au+6cbg)p\big)
 \right].
$$
The script keeps the two source variables formal. Before multiplying
the local expressions out, the local fractions and through paths
are checked in the original segment charts.

Separate scales $F/A,G/B$ and use the simplex $a+b+j+z=1$.
The two sides have respectively seven and ten segment lengths
including the four subdivisions. Their densities
$A^{-7/2}$ and $(G/B)B^{-7/2}$ thus have total scale degrees
zero and $1/2$ including the differentials. This gives the
scale-free shape weights $A^{-7/2}$ and $G^{1/2}B^{-4}$.
Each resulting angular monomial $a^m b^n j^r$ includes the
displayed factor $a$, hence $m\ge1$. Its simplex moment is
$$
 \frac{\Gamma(m)\Gamma(n+1/2)\Gamma(r+1)}
      {\Gamma(m+n+r+5/2)}.
$$
The factor $1/8$ is included separately.

On the left each monomial in $u,w,p$ has strictly positive degree.
For total degree $k$ the denominator is $A^{7/2} F^k$.
Complete the side with closing index $7/2$ and pole $7/2+k$.
On the right let $k$ now count the powers of $g,h$.
With a coefficient of $R$ the denominator powers of $(B,G)$ are
$(2+\lambda,1/2+k)$, and with $S$ they are $(4,3/2+k)$.
In each pair $(l,r)$ the closing index is $l$ and the pole $l+r$.
Divide by $\mathrm B(l,r)$ since integrating the added edge alone gives
$$
 \int_0^\infty t^{l-1}(G+Bt)^{-l-r}\,dt
 =\mathrm B(l,r) B^{-l}G^{-r}.
$$
The identical rule applies to $(A,F)$ on the left.

Each original subdivision increases its path index by one. The
downstream fraction integrals are ordinary unit-interval moments.
Both right fractions are integrated as polynomials before passing to
graph symmetries. This route uses the original $L_B,Q_B$, reaching
pole $19/2$ and up to four source voltage factors. The arithmetic
shares the [three-point formula](../../explore/circuit-general/cores/odd_three_point.py).
The replay multiplies its star polynomials by FLINT, with a common
monomial shift undone before applying the triangle measure.
It compares a representative in each nonempty pole group to the
direct evaluator. The checks include every coefficient of the
source polynomials in the archived frame.

## Convergence and trace sum

The script tests every proper nonempty set with cycles on the
completed graph. For an edge set of cycle rank $h$ at pole $q$,
it computes twice the index sum on that set minus $2qh$.
At each initial monomial the minimum is one, with the two
fractions still separate. The right initial monomials are the
terms in $L_B,Q_B$. On the left they are terms in either source
voltage numerator or in $Q_A$. Each further voltage factor increases
the index sum by at least $h$ on that edge set, as verified directly
on its support. The index inequalities thus persist when raising the
pole by one. This checks absolute convergence of this expansion at
the higher poles used here.

The [trace contraction](2026-12-13-parallel-links.md#trace-and-sign-checks)
joins and splits defining trace strings directly on the original
graph, with both orderings at each trivalent vertex, including
the external slots. It recomputes the automorphism order as well.
All $69\cdot2^{14}=1{,}130{,}496$ commutator choices, the 923 signed
source monomials and the 1,656 placements give the four rank powers
in the receipt. The optional stream test reproduces the same result
from the 472 representatives with 1,126 nonzero rank coefficients
removed by the calculation. It also checks the digest after their
removal.

Under the normalization in the receipt write the contribution as
$P(N^2)$, where $N$ is the rank. The rational interval bounds use
the two alternating arctangent series in Machin's identity and
are outward rounded after multiplication by $10^{23}$. The signs
of the four coefficients of the cubic $P$ in ascending degree
are $-,+,+,-$. The same bounds give
$$
 P(0)<0,\qquad P(1)>0,\qquad P(19^2)>0,\qquad P(20^2)<0 .
$$
By Descartes' rule of signs there are at most two positive roots.
The displayed inequalities already force one in each of $(0,1)$
and $(19^2,20^2)$. Thus the contribution at integer ranks is
strictly positive from one through nineteen and strictly negative
from twenty onward. Adding the earlier finite channels gives four
strictly negative real coefficients in the cumulative subtotal.
These signs apply only through this batch. Outstanding graphs can
still change every channel of the full sixth-order sum.

## Replay

From the repository root with Python, python-flint and NetworkX,
run the following comparison.

~~~sh
python -B notes/reviews/2026-12-13-linked-cores.py | diff -u notes/reviews/2026-12-13-linked-cores.json -
~~~

To repeat the additional sparse comparison, add
`--stream /tmp/htf-links-pass.jsonl` after the script name,
using the stream emitted by the
[central-edge reduction](../../explore/five-d-cs-costello/order-six/links/parallel.md#original-assignments-and-residual-stream).
