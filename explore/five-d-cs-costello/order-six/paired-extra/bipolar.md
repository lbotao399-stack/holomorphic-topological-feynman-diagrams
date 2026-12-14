# Bipolar flow volumes and bounds on the quadratic and quartic rank powers

Write $c_2,c_4,c_6$ for the missing coefficients in the
[three-point identity](../cartan/README.md#two-coefficients-per-even-order).
In the convention of that identity,
$$
 -17512610/1000<c_2<17512608/1000,\qquad
 -2210953/1000<c_4<2210953/1000 .
$$
The radii of the [earlier absolute-weight bounds](../logarithmic/README.md)
were $4201000/3$ and $389278/3$. The new enclosures still include
zero. Their radii below are sharp for a particular relaxation in which
each real geometric integral can vary independently within its volume
bound subject to four linear constraints.

## Counting current cells

Use the [paired momenta](../paired/README.md) in a specified
assignment. In each coordinate there is one unit source and one
unit sink. Choose signs independently to put the positive source
at the earlier slot in each pair. These reflections preserve
absolute volume. A bipolar orientation means a directed acyclic
graph with that source and sink as the only source and sink.
Outside a zero-volume set in chord coordinates every edge flow is
nonzero. Indeed each edge participates in some cycle since the
graphs are bridgeless. Such an edge coordinate has nonzero linear
part. Each electrical flow orients its edges by potential decrease,
so is bipolar by conservation.

For one orientation take the polytope of positive unit flows on it,
in fundamental chord coordinates with lattice covolume one. Suppress
each uncharged two-valent mark by adding the two resistances and
identifying their currents. This preserves the circulation lattice.
The resulting graph has 12 vertices, 17 edges and six loops. Its
volume is an integer divided by $6!=720$. Here is a direct algorithm
and proof.

In a topological order allocate the total arriving current at each
vertex among its outgoing edges, starting with one unit at the
source. Each split has two outgoing edges, so just the first
allocation is free. Merges have no free choice. For signed flows
without inequalities these coordinates and the chord coordinates
determine each other by integral affine maps, hence give the same
volume. There are six splits including the source. Integrate them
in reverse order with divided monomials. A split with input $s$
replaces
$$
 \int_0^s \frac{x^i}{i!}\frac{(s-x)^j}{j!}\,dx
   =\frac{s^{i+j+1}}{(i+j+1)!}.
$$
A merge with inputs $x,y$ replaces
$(x+y)^i/i!$ by $\sum_{j=0}^i x^jy^{i-j}/(j!(i-j)!)$.
Both operations preserve integer combinations. Starting with one,
the resulting degree six at the source gives the claimed integer.

Keep the two suppressed marks of the other coordinate as points
on the resulting directed edges. For each orientation test whether
a directed path leads from the other positive mark to its negative
mark, or in reverse. If both are on the same edge, use their order.
Accumulate the volume numerators into three bins $R_0,R_+,R_-$
according to no such path, forward, or reverse. Form $S_0,S_+,S_-$
by interchanging the two coordinates. A directed path fixes the
strict sign of the potential difference. The two potential
differences must agree, since they are the two pairings of the
source vectors by the symmetric grounded inverse Laplacian.
Consequently the joint volume is bounded by
$$
 v=\frac{(\sum R)(\sum S)-R_+ S_- - R_- S_+}{720^2}.
$$
This is an outer bound. Compatibility of the two path signs need
not suffice for a common resistance vector.

The [Gaussian section argument](../logarithmic/count.md#counting-positive-roots)
bounds the absolute normalized geometric integral $|K|/\pi^3$ by
this same $v$. Its regular positive root multiplicity after Gaussian
averaging is at most $2^{-6}$ for each joint choice of currents,
so one may restrict the final current integral to the cells above.
All path tests use the full ordering of the four original marks.
The [receipt](bipolar.json) sums the product numerators to
$190793805$, of which $6499433$ are excluded by reciprocity.
This improves 5,965 of 9,716 bounds.

## A sharp interval calculation

Use the order of powers $0,3,5,6,2,4$. The constant row $F$ for
each power is the [188 integrated polynomials](../cartan/shift.md#exact-subtraction)
on the paired detector, including the determining division by two,
minus the corresponding first column of the
[bare array](../cartan/resolve.json). Indeed the paired detector
has momentum row $(2,0,0,0)$. Use the cyclic detector at even powers
and the paired trace at odd ones. The [replay](bipolar.py) reconstructs
all six powers with the [signed exchanges](shift.md#rank-equations-and-signs)
before and after reduction. Known graph contributions agree, and
the remaining even weights agree with the original
[9,716 assignments](../paired/pending.jsonl). Keep the unsparsified
weights so that the three known equations are still available.

The power-six coefficient is strictly between $-1/696$ and $1/829$
by the [planar estimate](../planar/triangle/ternary.md). Subtract
the midpoint from $F_6$ and include the weight vector with one in
the fourth position and zeros elsewhere, bounded by half this
width. For each assignment the six weights form a vector $w_i$
and the unknown normalized integral $u_i$ satisfies $|u_i|\le v_i$.
With the additional variable equal to the midpoint minus $c_6$,
$$
 (0,0,0,0,c_2,c_4)=F+\sum_i w_i u_i .
$$
Combine proportional rows by writing each as a signed multiple of
a primitive integer row with positive first nonzero entry. Add
their bounds weighted by the absolute multipliers. This preserves
the full box image. The four constraint entries of a row are denoted
by $a_i$ and the desired entry by $b_i$.

For the target power $d$ pick a vector $p$ of four rational shifts.
Adding these multiples of the constraints gives center and radius
$$
 F_d+p\cdot(F_0,F_3,F_5,F_6),\qquad
 \sum_i v_i|b_i+p\cdot a_i|.
$$
The [exact centers](bipolar.json) and all constant entries use the
[basis](../bipartite/README.md) $1,\pi^2,\pi^4,Z,K$.

| Power | Shift $p$ | Radius |
|---|---|---:|
| $2$ | $(-68/81,1/9,-8/9,-1324/27)$ | $1473235356033629/84124267200$ |
| $4$ | $(-2/81,1/54,1/54,-371/27)$ | $1487958093757361/672994137600$ |

To verify sharpness in the box closure, set $u_i$ to its bound
times the sign of $b_i+p\cdot a_i$ whenever this number is nonzero.
Call the resulting sum of $a_i u_i$ the vector $q$. On the zero
rows combine proportional $a_i$ again and discard zero columns,
giving the four-row matrix in the receipt, one column per active
ray. The entries of 'dual_free' fix all but four variables. Solving
on the four pivot columns for total $-q$ gives 'dual_basic'.
For the opposite endpoint negate both lists. At either endpoint
correct the four pivot variables by the negative inverse pivot
matrix applied to $(F_0,F_3,F_5,F_6)$. The replay verifies strictly
positive slack in all active bounds after correction. Thus both
endpoints are attained for the closed relaxation. In the original
problem the extra variable has a strict bound and a nonzero shifted
coefficient, so both inequalities are strict.

For the interval check use 80 and 81 terms of the alternating
arctangent series at $1/2,1/3$ for $\pi/4$ and the same counts
in the two beta series. Use the first 80 terms for $\zeta(3)$
with tail at most $1/(2\cdot80^2)$, and 80 terms of
$2\operatorname{arctanh}(1/3)$ for $\log 2$ with the tail bounded
by the next term times $9/8$. The replay rounds the resulting lower
and upper endpoints outwards in thousandths.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B bipolar.py | cmp - bipolar.json
~~~
