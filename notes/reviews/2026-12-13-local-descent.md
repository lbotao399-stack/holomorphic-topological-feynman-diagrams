# The plane response for two arbitrary polynomial entries

This checks the [local transfer with internal fields](../../explore/twisted-holography-N4/annular-handle/unmarked/local-descent.md)
and determines a larger exact kernel of infinitesimal frame responses.
We use its graph hypotheses, including the external leg list and
the calibrated one-pair disk. No independent quantum dynamics is
inferred from the character count.

## Graph bound and finite testing

Let $c$ be the number of open components after retaining only
open edges, counting isolated open vertices, $u$ the sum of
their cycle ranks, and $v$ the cycle rank after contracting them.
Subtracting the number of open vertices from open edges gives
$u-c$. The analogous difference on closed edges and pure closed
vertices is $v+c-1$. Subtracting the internal contraction weights
from the vertex requirements therefore gives
$c-2+u+2v$ before adding the nonnegative flux and weight increases.
With mixed endpoints, $c\ge1$. Equality at $-1$ requires an open
tree after excluding any attached closed tree, which would have
a pure closed leaf of valence one. The auxiliary block phases force
exactly one tag per mixed pair on the integration slice.

When the unvaried tag misses one coordinate and the derivative is
at most linear in that coordinate, at most two pairs can occur by
the lower weight bound. Polarize those at most two tag inputs
independently. A common missing direction then forces a single
pair and weight $-1$. The second test uses rotation covariance
of the full multilinear expression and does not reuse the original
missing direction. This proves that at orders zero and one in the
external variation the prescribed determinant applies to all orders
in the loop variable. With other uncontracted auxiliary or closed
fields the counting equations need not hold.

The finite tests work with the indicated bounds. Normalizing the
vectors of the triangular grid only rescales each homogeneous
evaluation. The torus weights of a polynomial of degree at most
$d$ are between $-d$ and $2d$ and the real rotation weights are
between $-d$ and $d$. Thus the stated circle samples identify
both the highest term and the derivative without aliasing.
At the testing point the three right logarithmic derivatives have
values $U,0,V$. The variation in the middle is $D-TFT^{-1}$
for the left and right generator coefficients $D,F$.
Consequently the coincidence test is
$2\operatorname{Tr}(U[D-TFT^{-1},V])$, with the commutator in
this order. For a finite frame of degree at most $D_0$ its
polynomial inverse has degree at most $(k-1)D_0$ by cofactors,
so conjugated generators have degree at most $kD_0$. Choosing
direct right multiplication by the linear matrix keeps the
varying input affine in its parameter. The upper bound $kN$ for
the polynomial dependence then allows interpolation using the
specified $kN+1$ values. Both shifts are needed only to reduce
the common centralizer to scalar matrices.

## Response and complete classification

Use the displaced convention, at least two colors and two auxiliary
slots. Write $x=z_1$, $y=z_3$ for the normal plane and let $g,p,R$
be arbitrary polynomials in $x,y$. Use the determinant-one family
$$
    P_a=(I+(p+a z_2 R)E_{21})(I+g E_{12}).
$$
Additional slots may carry the identity. The constant term in
the integrated class as a function of $a$ is one, since $P_0$
uses only two scalar directions. For the coefficient of $a$ use
the segment joining $(\lambda_j,c_j)$ to $(\lambda_i,c_i)$,
where $\lambda_i,c_i$ are the diagonal entries of the first and
third scalar matrices. A bar denotes the average on that segment
with linear parametrization and $\nabla$ takes derivatives in the
two normal plane coordinates. Write $\det(u,v)=u_1v_2-u_2v_1$
on plane vectors. In the [Wick coordinates](../../explore/twisted-holography-N4/annular-handle/perpendicular/ghost_period.md)
the complete answer for the coefficient of $a$ is
$$
 \hbar\sum_{i<j}M_{ij}\rho_{ij},\qquad
 \rho_{ij}=-2\left(
 \bar R\det(\overline{\nabla g},\overline{\nabla(gp)})
 -\overline{gR}\det(\overline{\nabla g},\overline{\nabla p})
                  \right),                                    \tag{1}
$$
where $M_{ij}=(x_i-x_j)(y_i-y_j)$ uses the two odd ghost entries
at each label. The kernel in $R$ is as follows.

* If $g$ or $p$ is constant, the kernel is the whole polynomial ring.
* If $g=G(L)$ for a nonconstant polynomial in a nonzero linear
  form $L$, take any nonzero constant directional derivative $D$
  annihilating $L$. The kernel is the line spanned by $Dp$ if
  $Dp\ne0$, and the whole ring otherwise.
* If $g$ depends on both variables in every linear frame and
  $p$ is nonconstant, the kernel is zero.

Thus a single plane tag of auxiliary size two can detect **every**
nonzero polynomial $R$ in this family at the absolute class level.
For example take $g=p=xy$.

### Direct ordered determinant proof

Make $A$ diagonal with entries $\lambda_i$ and use $B,C$ for the
remaining two matrices. Write $S$ for complete matrix
symmetrization. Eliminating the first auxiliary block gives the
determinant of $I+K+aJ$, where
$$
       K=S(gp)-S(p)S(g),\qquad
       J=S(z_2 gR)-S(z_2 R)S(g).
$$
Every term linear in $a$ contains only one $B$, so it allows at
most one off-diagonal Wick pair. Both $K$ and $J$ vanish on
diagonal data and every first off-diagonal variation has zero
trace. The single trace of $J$ gives zero as well after Wick
evaluation. Indeed the symmetrized diagonal entry has no internal
contractions by polarization, and the cross pair between
$S(z_2R),S(g)$ has symmetric multiplier $\bar R\,\overline{g_y}$
times an antisymmetric covariance. Hence only
$-\operatorname{Tr}(KJ)$ contributes.

For an off-diagonal variation $C_{ij}$ in $S(f)$ with $f$ a
plane polynomial the multiplier is $\overline{f_y}$. This follows
on powers of a linear form by summing the positions of the
varied letter, then by polarization. The multipliers of $C_{ij}$
in $K$ and $B_{ji}$ in $J$ are consequently
$$
   \overline{(gp)_y}-p_i\overline{g_y}-g_j\overline{p_y},
   \qquad \overline{gR}-g_i\bar R ,
$$
where $p_i,g_i$ denote ordinary endpoint values. Subtract the
product with $i,j$ exchanged and multiply by
$2/(\lambda_i-\lambda_j)$, using the leading minus in the trace
and the negative Wick covariance. Replacing endpoint differences
by the dot product of the segment displacement with the averaged
gradient gives exactly (1). This removes the apparent denominator.
The off-diagonal coefficient $x_i y_j$ isolates one pair, so
vanishing of the derivative class is equivalent to the polynomial
identity $\rho_{ij}=0$ on arbitrary segments.

### Consequences of short segments

At a fixed point write $u=\nabla g$, $v=\nabla p$ and put
$J_0=\det(u,v)$. In this paragraph $\delta$ differentiates in
an arbitrary fixed plane direction, and segment length is the
parameter multiplying that direction. The coefficient of squared
length in $-\rho_{ij}/2$ is
$$
 \frac1{12}\big(
 R(\delta g)\det(u,\delta v)
 +R(\delta p)\det(u,\delta u)
 -J_0(\delta g)(\delta R)\big).                               \tag{2}
$$
Indeed subtract $\bar g\,\bar v+\bar p\,\bar u$ from
$\overline{\nabla(gp)}$ and subtract $\bar g\bar R$ from
$\overline{gR}$. Each resulting scalar covariance has second
coefficient equal to the product of first directional derivatives
divided by twelve, since $1/3-1/4=1/12$.

Suppose $R\ne0$ and $g,p$ are nonconstant. Work over the field
of fractions. If $J_0\ne0$, use the tangent direction
$(-u_2,u_1)$ in (2). Then $\delta g=0$ and $\delta p=J_0$,
so $\det(u,\delta u)=0$. If $J_0=0$, then $v=f u$ for a nonzero
rational function $f$. The numerator of (2) reduces to
$2R f(\delta g)\det(u,\delta u)$, forcing the same determinant
to vanish in every direction. In particular in both cases the
direction of $\nabla g$ is constant to first order along its levels.

To see why this forces a fixed linear form, take coordinates
with $g_x$ nonzero as a polynomial. Set $w=g_y/g_x$.
The tangent equation is $w_y-w w_x=0$. At any point $b$
with $g_x(b)\ne0$, restrict $w$ to the line
$b+t(-w(b),1)$. The restricted function minus $w(b)$ has
derivative equal to itself times the restriction of $w_x$.
It vanishes initially, so all its Taylor coefficients vanish
by induction. Hence $g$ is constant on this entire line by
polynomiality. Lines at points with different values of $g$
cannot intersect in the complex affine plane. They are therefore
parallel, forcing $w$ constant on a dense open set and hence
everywhere as a rational function. It follows that $g=G(L)$.

Take coordinates with $L=x$. An invertible linear change only
rescales the determinants in (1) by a common nonzero factor.
In these coordinates (1) reduces to
$$
     -2\overline{G'}\big(
           \bar R\,\overline{G p_y}-\overline{G R}\,\overline{p_y}
                   \big).
$$
If $p_y=0$ every $R$ works. Otherwise (2) implies
$R\delta(p_y)-p_y\delta R=0$ for every direction after cancelling
the nonzero polynomial factor $(G')^2\delta x$. Thus $R/p_y$
is constant. Conversely this proportionality annihilates the
displayed expression. The cases where either initial entry is
constant follow immediately from (1).

## Exact checks

The [program](2026-12-13-local-descent.py) forms the full
four-by-four ordered matrices and computes the derivative by
row replacement. Put one off-diagonal unit in $B$ and its
reverse in $C$ and subtract the opposite orientation. A closed
permutation walk containing one such $B$ can use precisely one
reverse step of $C$. Thus this measures the required coefficient
without a series truncation. All 3,000 tests for triples of
monomials of degree at most three and three choices of endpoints
agree with the explicit segment integrals. On a further seventeen
segments the degree-at-most-three response spaces of $R$ have
ranks $0,9,10$ as predicted for the three types of kernel.
See the [receipt](2026-12-13-local-descent.json).

~~~sh
python3 -B 2026-12-13-local-descent.py | cmp - 2026-12-13-local-descent.json
~~~
