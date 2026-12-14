# The Wilson poles from the original two test vertices

This checks the [jet formulas](../../explore/line-defects/4d-cs-crossing/chambers/arbitrary-poles/jets.md)
before summing over signs, colors or chambers. It also checks that
the pole assertions concern the displayed numerator at fixed
resistances after split integration. A signed witness certifies a
nonzero polynomial and carries no positivity claim about its
integral in the remaining variables.

## Shape selection

At six or seven bulk vertices take every connected graph in the
small graph atlas with maximum degree three and respectively six
or eight edges. For the two ordered roots require different
neighborhoods and no shared edge. The remaining deficits of zero
or one give the attachments. For a subset with $v$ bulk vertices,
$e$ internal edges and $s$ attached spokes, the strongest line test
uses all $s$ spokes. Thus the two inequalities to check are
$2e\le3v-4$ if $e>0$ and $2e+s\le3v-2$ for $v>0$. Quotienting
by automorphisms gives 12 and 30 rooted graphs. Each matches a
unique representative by marked isomorphism. Collapsing the sign
pair to one node and the complementary slots to a second gives
the seven rooted multigraph types with multiplicities
$4,16,4,32,16,23,7$. This also checks reanchoring and the two
formerly omitted extreme-power examples. The sign is that of
the reanchored ordered pair. If an old order is reversed, so is
its longitudinal current.

## Exact independent checks

The [script](2026-12-13-wilson-pole-jets.py) reuses the original
incidences and exterior expansion and the prescribed witness
locations. It computes the transverse and longitudinal factors
by full grounded Laplacians on the original edges, keeping both
test vertices and both halves of each split in every term.
In either orientation let $D$ be the corresponding incidence
matrix with the grounded column removed, $\alpha_i$ the original
resistances, $B_{ij}=D_{ij}/\alpha_i$ and $L=D^{\mathsf T}B$.
The normalized determinant, current matrix and off-diagonal
covariance numerators are respectively
$$
  \det(L)\prod_i\alpha_i,\qquad
  T=B\,\operatorname{adj}(L)\prod_i\alpha_i,\qquad
  (TB^{\mathsf T})_{ij}\quad(i\ne j).
$$
At a singular longitudinal assignment the script takes cofactors
directly. The longitudinal column difference is column $j$
minus column $i$, with zero at ground. Each transverse real pair
supplies $1/2$ and the longitudinal pair supplies another $1/2$
at three slots. The two spectral jumps each contribute the full
transverse determinant $Y$. The original four spectral currents,
two real pairs and one longitudinal factor therefore give
$\alpha_0Y^2\sigma\tau Q$ before the common powers of two.
This agrees with the flag sign, $(-1)^{1+J}$, the factorials and
the split Jacobian in (1). The two jump row operations involve
only the exterior determinant, so the extra spoke factors are
always the original spoke currents.

At the signed test points translate $\alpha_0$ by an indeterminate
and interpolate the complete product at its first eight positive
integer values. This is exact. Each of the seven factors has degree
at most one by the tree expansion, or by the rank-one update of
the grounded matrices. This gives the transverse order and the
leading terms, without dividing by $Y$ numerically at the pole.
For each split variable we use $1/4,1/2,3/4$, recovering degree-two
Bernstein coefficients by interpolation. Even the third-pole
identity has separate degrees at most two. The script explicitly
checks the four zero rows on this slice, the 78 rational square
multipliers and the remaining signs. Exact global divisibility
and the four identically zero rows additionally use the polynomial
divisions in the original replay.

For the distinguished order, the two nonzero quadratic terms
have the form $A\sigma^2+B\sigma\tau$ after two divisions. At a
graph 2 witness the raw origin values satisfy $Bx_i=-2Ay_i$
on every spoke. Their signed ratio reduces the coefficient to a
nonzero common factor times
$\binom{J}{p-3}-2\binom{J}{p-2}$.
For $2\le p\le J+2$, the ratio of the two binomials is
$(p-2)/(q-1)$, and the remaining endpoint $q=1$ has only the
first term. Thus cancellation is exactly $p=2q$. Marking a
derivative factor counts the terms with $A$ and $B$ respectively
$2(q-1)$ and $p-2$ times. At equality these give the same
positive integer, proving the third division from the sixteen
spoke identities. The independent third-order checks show that
the signed quotients $(2Ay_i+Bx_i)/Y$ all have the asserted sign
after multiplying by the spoke signs. The strict sign on the
open split square survives integration, proving sharpness for
every jet order.

~~~sh
cd notes/reviews
OPENBLAS_NUM_THREADS=1 python3 -B 2026-12-13-wilson-pole-jets.py | cmp - 2026-12-13-wilson-pole-jets.json
~~~
