# Two periods for the six-point integral with the bond 45 absent

Take the [three-position normalization](../unaligned/README.md#conformal-completion-and-normalization)
of the integral $J$ in dimension 13. Use the following order of pairs.
$$
 01,\ 12,\ 23,\ 03,\ 02,\ 13,\ 04,\ 14,\ 24,\ 34,\ 05,\ 15,\ 25,\ 35,\ 45 .
$$
A pair carries the exponent of its distance, twice its usual position
power. At every vertex the exponents sum to 26. Impose the strict
bounds of 13 on each edge and 26 on each triangle. The first four
entries are odd and at least $-5$. Take all other entries positive
even except for the final zero.

**Theorem.** There are 322,108 labelled tuples. Their exact rational span is
$$
                    \pi^{5/2}(\mathbb Q+\pi^2\mathbb Q).
$$
This includes every strict tuple with the indicated parity, lower
bounds and zero pattern, independently of its use in the source sum.

## Exhaustion and reduction

The first six powers sum to 26 by adding the vertex equations at
$0,1,2,3$ and subtracting those at $4,5$. Thus the first five determine
the sixth. Enumerate the four rim powers up to rotations and reversal,
the diagonal $02$, then $04,14,24$. Vertex sums determine the remaining
spokes. Impose the strict tests, keep the least tuple under the
dihedral group and exchange of $4,5$, and count the distinct images of
each representative. This gives **20,811** orbits. The [verifier](bond.py)
checks the entire set against the support of the elimination.

Take the [divergence relation](../unaligned/README.md) with integration
variable $x$, centre $y$ and point at infinity $j$, using $y<j<4$.
This preserves $45=0$. Specifically if the increased pair $xi$ is $45$
its multiplying exponent vanishes, and the other changes all involve
$y$ or $j$. For every retained term the same strict inequalities hold.
At a finite neighbour $i$ distinct from $y$ a nonzero exponent must
therefore still be below 13 after increasing it by two. The flux at
that neighbour vanishes, as does the flux at $y$ by the unshifted
bound. At infinity the power of the radius in the flux is $p_{xj}-13<0$.
Thus the relations need no analytic regularization.

The [square certificate](bond.txt) gives one divergence per line.
The first fifteen base-18 digits are the base powers increased by
five, followed by three vertex labels $x,y,j$. Bases with a second
zero are allowed. To select rows one may enumerate valid triples and
keep independent rows modulo 1,000,003 with the shorter rows preferred.
Verification uses exact rational elimination from scratch and substitutes
all values back into the original equations. A pivot is found at every
column. It remains to evaluate the right sides.

## A missing spoke

Rotate and exchange centres so $04=0$. Delete vertex 4 by the
[three-point identity](../unaligned/README.md#the-four-boundary-families).
The three powers on $14,24,34$ are even. They must all be positive,
since two exponents below 13 cannot sum to 26. The gamma product
therefore contributes $\pi^{3/2}$ times a rational number. The three
shifts on $12,23,13$ are odd. The resulting odd triangle $013$
has hub 2 with even spokes and vertex 5 at infinity.

In the [triangle integral](../unaligned/star.py) the common gamma
factor is a rational multiple of $\pi^{-1}$. The radial poles are
integers because the spoke powers are even. The finite shifts
cancel by the zeros of the harmonic multiplicity, leaving only
$\pi^2,\pi^4$ before the gamma factor. Thus the result after the
star identity belongs to the asserted space. The verifier applies
this rule first whenever possible, on 8,022 distinct tuples.

## A missing diagonal

Take $02=0$ with all eight spokes positive. At each of $4,5$
apply the [four-point reflection](../unaligned/mzero.md)
pairing $0,2$ against $1,3$. In doubled powers the total increment
on $02$ is
$$
 p_{04}+p_{24}+p_{05}+p_{25}-26
 =26-(p_{01}+p_{12}+p_{23}+p_{03})=p_{13}.
$$
The edge $13$ loses the same amount. All eight spokes become
odd. The rim $1435$ now has both diagonals zero, and all four
spokes from the hub 0 are odd. Place 2 at infinity. The
[four-edge calculation](../unaligned/mzero.py) has two node
progressions of either parity, hence pole orders at most three.
The radial sum including multiplicity is rational plus a
rational multiple of $\pi^2$. The angular gamma normalization is
a rational multiple of $\pi^{-3/2}$, and the two reflections
contribute $\pi^4$ times a rational factor. This proves the same
bound on the other 3,840 boundary tuples.

## Sharpness and signs

The [receipt](bond.json) lists two power vectors and their coefficient
rows. In the basis $\pi^{5/2},\pi^{9/2}$ the determinant is
$129521/1585084524134400000$. Transcendence of $\pi$ gives equality
of the spaces. All 20,811 first coefficients and 20,412 second
coefficients are nonzero. The arrays in the receipt have a leading
zero slot for $\pi^{1/2}$ to record the normalization explicitly.

Bound $\pi$ by using 64 and 65 terms of the alternating series in
$4(\arctan(1/2)+\arctan(1/3))$. The addition formula gives this
identity since both angles are positive and their sum lies below
$\pi/2$. Bounding the coefficients of the squared and fourth powers
separately gives $J/\sqrt{\pi}>381746508491118060797/10^{30}$
for every interior row.

~~~sh
python3 -B bond.py | cmp - bond.json
~~~
