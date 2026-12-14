# Independent verification of the nine-form test and the Ward endpoints

The [strict mixed bracket](../../explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms/planar-nine/README.md)
is nonzero on the rank-four test. The two-loop graph vanishes on
these inputs. I also recover the proposed local boundary on every
tested assignment. Thus this particular failure of equality of
integrated cochains does not by itself detect a cohomology class.

## Direct sewing

The [replay](2026-12-13-planar-nine.py) does not call either C++
orbit evaluator. It reads the basis indices and rational coefficients
of the seven-input primitive from the Ward table. I generated the
labelled determinant rows by the same integer random stream from
seed 6365 in Python, keeping their original slot order. For the
opened form I use the difference of the two assignments directly.
There is no conversion to the production signed atom indices. I sum
the full symmetric form lists with multiplicities and alternate the
two vectors by subtraction. The exact [receipt](2026-12-13-planar-nine.json)
compares all six inputs.

There is just one external vector. When varying the three-form vertex
in a vector, use the vacant vector slot first, then the external
vector. Its three choices of marked form contribute the term
$(p\wedge\alpha)(e,u)$ times the determinants for the other two
forms, where $e$ tests the vacant slot and $u$ is the external
vector. When varying the five-form vertex in the potential, choose
the pair of determinant polarizations first and then the singleton
in the last determinant. This gives thirty terms with factor $1/5$.
Use the resulting transverse vector as the first vector in the
primitive. These are the two orders of inserting the derivative
of one even action into the other. They have the same sign in the
odd bracket. The normalized primitive contributes the common minus.
The coupling exponents are $1+3=2+2=4$.

For planar parameters $(2,3)$ and the three copies of each transverse
pair there are 39 and 33 nonzero currents before the second vertex.
Combining unordered form lists leaves 7 and 5 classes. Their signed
sums including the primitive minus are
$$
 g^4\left(\frac{243648}{5}-\frac{88128}{5}\right)
 =31104\,g^4.
$$
The transverse cycle instead gives 12 and 6, and both sums vanish
there. The rank-four momentum span on the pair test forces the two
blocks of five rows in the theta determinant to have total rank at
most eight.

## Checking the boundary with all assignments

For each displayed set of actual conserving momenta, including its
transverse correction, the replay evaluates the following operations.

* Vary one of the nine potentials with polarization $\alpha$ and
  momentum $p$ by $-p(u)\alpha-\alpha(u)p_0$ at momentum $p+p_0$.
  Sum the entire symmetric nine-form word.
* Fuse each pair of the nine forms by the volume dual of their wedge.
  Insert the resulting vector at the summed momentum, alternate the
  two vector slots, and sum the entire symmetric seven-form word.

These sums retain the placements of all transverse labels, dividing
the work only by equal entries of a multiset and restoring their
factorials. The rows of the two boundary words agree separately
with the claimed hard-slot formulas on all six fixtures. In the
first rank-four example, twice the nine-form contribution plus the
seven-form contribution gives $11612160$. Multiplication by
$3/1120$ gives 31104.

For the general restriction, seven volume determinants need 21
transverse covector indices once the vector is planar. The nine
potentials and the stated two momentum factors on each of six
transverse labels exhaust all 21. This excludes any dependence on
the transverse balancing corrections. Inserting a constant
transverse form gives the unique linear relation of four generic
three-dimensional potentials, so the three retained potentials
enter by their determinant. The remaining alternating polynomial
of degree eight in the planar pairings is divisible by the
Vandermonde polynomial of degree six on the four translated
coordinates. A symmetric translation-invariant quadratic has one
coefficient. On the other factor, degree-six conjugation invariants
of traceless three-by-three matrices have precisely the two trace
monomials in the source. This argument uses the stated weights
and derivative bounds.

## Separate endpoint check

For the [Ward-only endpoint construction](../../explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms/endpoint.md)
the single-site anticommutator on a vector tested by $c$ has sign
$+g[p\wedge f\wedge h]$. This follows by contracting
$p\wedge f\wedge h$ against a vector in $\ker p$. The transposed
calculation has the same sign because the two off-diagonal maps
are skew. The ten global operators pair to zero by conservation.
The intersection of the local kernels of restriction on two-forms
is zero when the momenta span at least three dimensions. The ten
dual Clifford generators thus halve the common kernel successively,
and an invertible odd direction remains on the orthogonal complement.
At ten inputs the result in odd parity is $8^{10}/2^{11}=2^{19}$.

The all-form seed can lose at most seven forms, while the one-form
seed can gain at most six. For the latter the replay sums the
preceding-odd-slot signs for all seven possible seed positions and
all $6!$ assignments of the operators. They give the stated determinant
with sign $(-1)^{\sum I}$ for the seven form positions $I$.
A second rank computation uses 31 new rational tests on the full
180 two-position differences, without selecting a basis first.
The rank is twenty. All 252 five-momentum minors have distinct
nonzero absolute values, which suffices for the polynomial
permutation interpolation. The endpoint examples concern linear
Ward solutions at unrestricted weight. They supply no physical
counterexample with full differential closure.

~~~sh
OPENBLAS_NUM_THREADS=1 python -B 2026-12-13-planar-nine.py | cmp - 2026-12-13-planar-nine.json
~~~
