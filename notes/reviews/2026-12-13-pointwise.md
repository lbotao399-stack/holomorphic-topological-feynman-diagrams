# The pointwise three-form criterion and the Pfaffian

I checked the [pointwise calculation](../../explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms/pointwise.md)
on the two indicated trivalent tensors, with $g\ne0$, all momentum
slots nonzero and two independent incoming momenta at each vertex.
The pure spinor conclusion is for fixed labelled currents. It does
not by itself extend through summation over placements or through a
Gaussian integral.

## Direct equality of nullities

In every chart of (2) in which all vertex constants are nonzero,
the three-form solution dimension $d$ for the selected tests equals
the **nullity of the actual skew matrix in (3)**. Here is a proof
that also checks the sides of the Clifford actions.

On all original flag variables let $U$ denote their span as linear
polynomials and $U^*$ the contractions. There are $9v$ of each for $v$
vertices. The three-form matching description of $L\cap I'$ follows
from the linear isomorphism sending $f|_{\ker p}$ to $p\wedge f$.
At a vertex the sum map from the three six-dimensional spaces has
rank nine, since the images of the first two intersect in the
three-dimensional space divisible by both independent momenta and
contain the third image in their sum. The diagonal action has rank
nine as well, since the kernel before restricting to the three flags
is spanned by the wedge of the first two momenta. Thus the inclusion
of the diagonal image in the zero-sum triples is equality.
The edge and test equations are left annihilators of the evaluating row,
whereas $L$ acts on the column of vertex coefficients.

Let $R$ send the original variables to the selected variables, with
signs $+,-$ on the two edge flags, identity on vector tests and zero
on potential tests. This is a surjection. Up to the nonzero prefactors,
the row is top coefficient after this substitution. Multiplication
by $\ker R$ vanishes on this row. So does contraction by
$\operatorname{im}R^*$, because after substitution this is contraction
on the smaller exterior algebra and cannot contribute its top degree.
Together these spaces have dimension $9v$, hence give exactly $I'$.

Before substitution the normalized vertex product is an exponential
of a quadratic form $B$. Its annihilator $L$ consists of contraction
by $a\in U^*$ minus multiplication by $\iota_a B$. To lie also in
$I'$ one needs $a=R^*b$ and $R(\iota_a B)=0$. Equivalently,
$\iota_b((\bigwedge^2 R)B)=0$. Since $R^*$ is injective, this proves
the assertion. In particular
$$
 d\equiv 3(e+\#\text{vector tests})
 \equiv e+\#\text{vector tests}\pmod 2
$$
for $e$ internal edges. The chart-free proof in the main note applies
even when a chosen test forces a vertex constant to vanish. For that
proof, in the orthogonal complement of the paired complements, the
old intersection and its new isotropic dual are complementary. Acting
with the dual operators replaces the old intersection without changing
the generators in the first complement. This proves the claimed
parity without assuming nullity is preserved under a limit.

## Signs and controls

The operators for $c^0\wedge c^1$ and $c^0\wedge c^2$, multiplied in
that order, send $F(w_0)$ to $-\lambda F(w_3)$. The sign comes from
moving the momentum across three covectors and $c^2$ across two.
The product in order $1,2,3$ gives $+\lambda X(c^0)$. On an edge
the second end has both opposite $\lambda$ and opposite variables.
In the top coefficient the pairs $F(w_0),X(c^0)$ and
$F(w_i),X(c^i)$, $i>0$, in either order, give $+1/\lambda$ with
the first end's normalization. The conversion to successive left
derivatives starts from the last edge, so the reversal contributes
$(-1)^{e(e-1)/2}$.

The [independent script](2026-12-13-pointwise.py) uses exact
rational arithmetic at $g=-7/3$ on trivalent paths with one, two
and three internal edges. It uses all 512 local coefficients at each
vertex, verifies the quadratic exponential by the Pfaffian recursion,
and sums both internal orientations and the four basis labels
directly. It removes the contracted odd letters in reverse order and
then sorts the external odd letters. Separately it builds the
three-form conservation matrix by taking wedges in the original
five-space. It compares the two nullities and the signed value for
every external vector or potential mask. The second set of tests
makes both vector tests at one endpoint coincide, introducing zeros
even in the allowed parity.

| Internal edges | Reversal | Masks, both sets | Counts at nullities 0, 1, 2, 3 |
|---:|---:|---:|---|
| 1 | $+1$ | 32 | 14, 14, 2, 2 |
| 2 | $-1$ | 64 | 28, 28, 4, 4 |
| 3 | $-1$ | 128 | 56, 56, 8, 8 |

All 224 signed values and nullities matched. The 84 nonzero
values for two and three edges exercise the negative reversal sign.

## Dense theta tests

For the five theta shapes I used the same integer currents, coframe
generator and successful trial indices as the main calculation.
I checked these inputs separately using the three-form equations.
For each edge take the six columns $p\wedge c^i\wedge c^j$,
$i<j$, with signs opposite at the two ends. On each external flag
the three columns with $i=0$ correspond to a potential test, and
the other three correspond to a vector test. Eliminate the 78
independent internal columns in the 120 conservation equations once
and compute the ranks of the remaining 30 selected columns over
the field of 1,009 elements. The [receipt](2026-12-13-pointwise.json)
confirms exactly 512 of nullity zero and 512 of nullity one for
each shape. All **2,560** assignments of allowed exterior types
have zero nullity.

The modular results give simultaneous rational nonvanishing on
each shape. Keep the original integer momentum list and lift the
coframes by their integer representatives. Each coframe determinant
is a unit modulo 1,009, so taking the rational dual and then
reducing recovers the tested vectors. A nonzero maximal minor
survives over the rationals. The same rational tests work for every
allowed exterior type on that shape. This lifting argument does not
infer rational zeros from a zero residue.

~~~sh
python3 -B 2026-12-13-pointwise.py | cmp - 2026-12-13-pointwise.json
~~~
