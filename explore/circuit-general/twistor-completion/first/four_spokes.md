# All four-spoke first integrals and the real obstruction

There are 191 four-spoke scalar cores among the 555 [historical
graphs](../kernels.json). Five have identically zero density. For
the rest, retain the signs, the three source columns and all sixteen
ordered original edges. The following tables give all 8,928 vector
entries, in the channel order $1,\zeta(3),\zeta(5)$ with the last
entry zero at level one.

| Class | First computations | Completion | Nonzero graphs |
|---|---|---|---:|
| R1 | [250, 259, 263](wheels.json) | [69 tensors](wheel_r14.json) | 72 |
| R2 | [244](wheels.json) | [113 tensors](wheel_r24.json) | 114 |

The [first checks](../../../../notes/reviews/2026-12-13-twistor-wheels.md)
and [remaining R1](../../../../notes/reviews/2026-12-13-twistor-r14.md)
and [R2 checks](../../../../notes/reviews/2026-12-13-twistor-r24.md)
compare original grounded and tree calculations with the complete
signed arrays. For reproduction use the [wheel procedure](wheels.md)
with the indices in the corresponding table. The
[independent support test](../../../../notes/reviews/2026-12-13-w4-support.md)
returns to the original enumeration and seed, checks the vanishing
cases and tests the signs and ranks.

## One set of edges for all graphs

For every nonzero direction in the three source coordinates, contract
each selected edge with that same direction. Use the two formal
coefficient columns at level one and all three at level two. Work
without a supplied bare row. No independence assumption about the
real constants is involved.

* Over the rationals, labels $0,1,3,4$ work simultaneously.
* Over the reals the minimum is **five**. Adjoining label 6 suffices
  over every field of characteristic zero.
* With the four labels alone, over the algebraic closure there are
  exactly 684 exceptional projective directions in total. In each
  such direction precisely one graph drops rank. There are 390
  real directions. Every number field of degree less than six
  admits all four labels without exception.
* A single nine-set suffices at every positive order by the
  [constant-padding test](../../../../notes/reviews/2026-12-13-w4-support.md).
  This last statement permits arbitrary nonzero directions in
  successive slots. Its minimality concerns the pointwise padding
  method.

### The lower bound over the reals

Fix four labels. On an R2 graph consider the ordinary cycle space
restricted to those four coordinates. If its dimension is less than
four, a fixed nonzero linear combination kills all cycle corrections.
Kirchhoff's equations then give a linear form in the charge times
the bare row. Restrict the charge to any real two-plane in the kernel
of that linear form. After an invertible row change one row vanishes.
The determinant of the remaining three rows is odd on the circle
of directions in the plane. It has a zero by continuity, also when
it vanishes identically. This argument needs only the three available
source coordinates and three channel columns.

The [replay](four_spokes.py) computes the cycle space from the eleven
reduced incidence rows. Of the 1,820 four-sets only eighteen have
dimension four on every R2 input. For **each** of these eighteen
graph 244 alone supplies a real obstruction. The trace signatures
in the [receipt](four_spokes.json) give four real zeros on twelve
sets and two on the other six. A smaller support would extend to a
four-set, proving the lower bound.

### Exact exceptional schemes

For the four specified labels at R1, and the five specified labels
at R2, the [maximal minor test](wheel_rank.md#rank-test-and-sharpness)
is nonsingular modulo $2147483647$ on every input. In particular
the extra label resolves every exceptional direction and the rank
loss there must be exactly one.

For four labels at R2, take the four cubic minors of the four by
three matrix of rows in charge coordinates $(a,b,c)$. Clear
denominators and take primitive coefficients separately. Their
restrictions to $a=0$ are a basis of binary cubics, so set $a=1$.
Replace each degree-three monomial by a quadratic or lower term
using the four equations. On the six monomials of degree at most
two the resulting multiplication matrices for $b,c$ commute.
Thus the reductions give the full quotient. Indeed the commuting
operators applied to the constant vector recover all six basis
vectors and satisfy every relation there, hence everywhere by
commutation. Conversely the four relations reduce every monomial
to the six. The powers of $b$ through five are a basis, and $c$
is a polynomial in $b$.

The [elimination](../../bulk3-angular/z5_general.py) checks these
identities over the rationals. The characteristic polynomial of
$b$ has degree six. The trace matrix on $1,b,\ldots,b^5$ is
nonsingular and has all leading principal minors nonzero. It
follows that the algebra is reduced, and the signature counts the
real roots. In fact each real factor contributes one positive
square and each conjugate pair contributes a form of signature
zero. The signs of the successive diagonal pivots are the ratios
of consecutive leading signs, beginning with one.

### Independence across the 114 graphs

On each graph the [factorization tests](cycle_ranks.py) give
square-free reductions of full degree with patterns
$$
    (6),\qquad (1,5),\qquad (1,2,3)\ \text{or}\ (1,1,1,1,2).
$$
The first proves irreducibility. By the Frobenius cycle criterion
the Galois group is transitive and contains a five-cycle, hence is
doubly transitive. It contains a transposition, using the cube in
the $(1,2,3)$ case. Conjugation gives every transposition. Thus the
group is the full symmetric group on six letters.

For each absolute discriminant remove all primes shared with any
other discriminant by repeated greatest common divisors. The
[product-tree check](level_one.py) finds a nonsquare remainder in
every case. Consequently the discriminant square classes are
independent. The splitting fields have direct product Galois group.
Indeed any nontrivial quotient common to a new symmetric group and
the preceding product contains a quadratic quotient, by simplicity
of the alternating group and the normal subgroup list of the
symmetric group. This would express the new sign character as a
product of previous sign characters, contradicting independence.
Induction proves the assertion. In particular no two of the sextics
share a root. This proves disjointness of the six-point sets, even
after retaining only the coordinate $b$ in the chart $a=1$.
The real signatures give 2, 46, 49 and 17 sextics with 0, 2, 4 and 6
real zeros respectively. The [transposed pencil](../../../../notes/reviews/2026-12-13-w4-real.md)
provides a separate check.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B four_spokes.py | cmp - four_spokes.json
~~~
