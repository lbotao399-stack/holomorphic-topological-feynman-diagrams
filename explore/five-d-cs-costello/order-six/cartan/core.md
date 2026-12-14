# Integrating all remaining six-loop mark fractions

The 598 six-loop terms of [the triangle reduction](star.md) give
**33 scalar integrals on 14 cubic cores** in dimension 14. All three
external positions on the edges have now been integrated. The rank in
the last column is exact for the resulting functions of the common
core lengths. The 62 five-loop terms of the same formula are separate.

| Core IDs | Number of placements in the same order | Ranks in the same order |
|---|---|---:|
| 49, 50, 52, 53 | 10, 48, 30, 30 | 2, 2, 2, 3 |
| 51, 54, 56, 57 | 43, 125, 29, 67 | 3, 2, 3, 2 |
| 58, 59, 61, 62 | 120, 51, 19, 11 | 2, 3, 2, 2 |
| 64, 65 | 7, 8 | 3, 2 |

The common measure, denominator, shifts, sign and normalization are
specified below. This also covers all 13 graphs with a three-loop
region. No estimate of independence after integration is used.

## The scalar densities

Take all list rows $[j,g,m,D,W]$ from the [generated stream](star.md#reading-the-result).
Use the directed core edges of $g$ in their original order and write
$T$ for the 15 total resistances. Every $m$ has exactly three ones
and the rest zero. For each of its three marks, in edge order, put
two consecutive resistances $(1-x_i)T_e,x_iT_e$ on its edge. For
the resulting 18 lengths $t$ write
$$
 \rho_6\wedge\iota_{\dot Y(W)}\Theta_6
       =f_j(t)\,\iota_{\sum t_i\partial_{t_i}}
                         (dt_1\wedge\cdots\wedge dt_{18})
$$
in the [signed trivalent convention](soft.md#explicit-six-loop-formula),
separately for the three rows of $W$. Both sides are horizontal, so
this defines the coefficient without picking a section. Keep the
outer $1/(6\pi^3)$ factor. For each $g$ integrate the three entries
of
$$
 \boxed{\displaystyle
 \sum_{j\text{ on }g} \frac{\prod_{e:m_e=1}T_e}{D}
                \sum_{x}\lambda_x f_j(t(T,x))}
$$
against $\iota_{\sum T_e\partial_{T_e}}(dT_1\wedge\cdots\wedge dT_{15})$
on the positive projective cone. The finite list of points and weights
is below. The absolute Jacobian is the displayed product of totals,
since each split has determinant $T_e$. The radial vector maps to the
radial vector and the three fractions do not scale. Equivalently one
integrates the scalar coefficient against the positive density given
by the oriented projective form. Thus no permutation sign accompanies
the Jacobian, even if the last edge of the core carries a mark.

## Exact degree and integration

Every cycle has equal columns at the two segments of a marked edge.
Consequently the metric depends only on $T$. The two currents at
that mark differ by the fixed external vector $p_i$. The vertex
equation gives the momentum after the mark as the momentum before
minus $p_i$ in incoming-tail convention. Thus the cycle coordinates
are affine in $x$, and the coefficient of $x_i$ is a six-vector
times $p_i$. In particular each $dx_i$ column of the holomorphic
form is independent of the fractions. The insertion is also affine,
since $\sum C_e t_e w_e$ is affine and the inverse metric is fixed.

All three fraction differentials must appear in the holomorphic rows.
Besides these, twelve rows use one insertion and eight ordinary
$T$ columns, so the total degree is at most nine. The individual
degree in $x_i$ is at most six. Indeed every $x_i$ contribution
to an ordinary column lies in the six-dimensional space of
six-vectors times $p_i$, which already contains the $dx_i$ column.
At most five more columns from this space can occur, plus at most
one power from the insertion. Extracting the scalar coefficient in
the split chart divides only by factors independent of the fractions.

To integrate this polynomial, take all triples of integers
$0\le a_i\le3$, $\sum a_i\le4$. For each triple use
$x_i=1/2\pm a_i/8$, counting the distinct points once each.
Their weights $\lambda_x$ are given **per point** in
[core.json](core.json), where only the member with $x_i\ge1/2$
is printed for each orbit. Solve first for the total weight $L_a$
of each orbit by requiring, for the same index set of triples $k$,
$$
 \sum_a L_a\prod_i a_i^{2k_i}
          =\prod_i\frac{4^{2k_i}}{2k_i+1}.
$$
These are the centered moments in $8x_i-4$. The matrix is invertible
by changing the monomials to
$\prod_i\prod_{s=0}^{k_i-1}(a_i^2-s^2)$, giving a triangular matrix
with nonzero diagonal in any linear extension of coordinatewise order.
The other centered moments have an odd exponent and vanish by reflection.
The replay checks all 190 ordinary monomials in the degree bounds over
the rationals. The 32 orbits have 123 points, all strictly interior.

## Rank checks and replay

On each of the 14 cores, [core.py](core.py) and the
[driver](core_main.cpp) evaluate all terms at three common positive
integer settings. For each term use the actual split lengths and
its own positive-incidence cycle basis. The [exterior product](../color-spans/values.cpp)
uses the same variation column and omission of the last actual
coordinate as [the trivalent test](soft.md#exhaustive-support-and-rank-check).
The determinant of the metric is the same on every placement of a
fixed core by duplicate columns and unimodular changes of basis.
Hence one can omit its common square root. All other factors including
the Jacobian and $1/D$ enter the test before summation.

The three rows of the resulting matrix are in the receipt modulo
$1000000007$. All divisions are by units. The field ranks therefore
give lower bounds over the rationals. The third velocity is identically
zero on all cores other than 51, 53, 56, 59, 64. This supplies matching
upper bounds. The count concerns the three sums on each common domain,
with all placements on that domain evaluated together.

~~~sh
python3 -B star.py --rows /tmp/star.jsonl | cmp - star.json
python3 -B core.py /tmp/star.jsonl | cmp - core.json
~~~
