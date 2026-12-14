# The leading absolute tail at every even order

Let $E_h(X)$ denote the error majorant in the
[tail theorem](laplace_tail.md), using the actual sum of absolute
integrals over multiplicities with $\max q_{ij}\ge X$. Thus the
integrand is the absolute density of the wedge itself, before
any summation over disks. Fix arbitrary positive offsets, independent
of the multiplicities. For every even $h\ge2$,
$$
 \boxed{\quad 0<\lim_{X\to\infty} X^{5/2} E_h(X)<\infty .\quad}   \tag{1}
$$
In particular the exponent is sharp at **six** points. We give
a convergent formula for the limit and evaluate it at two points.
For the signed error the same formula with signs retained gives a
finite limit. At four points the [signed leading coefficient](small_tail.md)
is strictly positive. At six points nonvanishing is still open.

## Two large edges are negligible

In the [level sum](laplace_tail.md#summing-all-levels-including-ties)
replace $R(H)$ by $2R(H)$ whenever $|H|\ge2$. All these modified
rates are at most $1/\sqrt2$. The same recursion therefore bounds
the sums uniformly in the length of the chain. If the second
largest multiplicity is at least $2^m$, there are at least $m$
such factors. Undoing the replacement shows that the portion of
$X^{5/2}E_h(X)$ satisfying this restriction is at most
$$
 2^{5/2}\frac{\widetilde B_h}{1-2^{-5/2}}2^{-m},\qquad X\ge2,
                                                               \tag{2}
$$
where $\widetilde B_h$ uses the modified rates and continuations.
The extra factor uses $\lfloor\log_2 X\rfloor$ for the first bin.
This reduction is uniform over all the offsets.

## One large edge

Fix a labelled disk, support, distinguished edge $uv$, and every
multiplicity except $q=q_{uv}$. Set $b_i=\sum_{j:ij\ne uv}q_{ij}$
at its two endpoints, excluding the edge in both directions.
The remaining degrees must be odd. At the endpoints $b_u,b_v$
must have the same parity and $q$ has the opposite parity. Let
$I(q)$ be this term's integrated absolute contribution, including
$a_q$. We show that
$$
                  J=\lim_{q\to\infty} q^{7/2} I(q)              \tag{3}
$$
exists along the indicated parity.

First remove the factors at $u,v$ from the [Hermite
coefficient](hermite.md#formula). The only scalar limit needed is
$$
 \lim q^{(3-b_u-b_v)/2}
 \frac{(q+b_u-2)!!(q+b_v-2)!!}{q!}=\sqrt{2/\pi}.
$$
For $q=2j+1$ start with $b_u=b_v=0$, giving
$\binom{2j}j/(4^j q)$. For $q=2j$ start with $b_u=b_v=1$,
giving $\binom{2j}j/4^j$. Use
$\lim \sqrt j\binom{2j}j/4^j=1/\sqrt\pi$, which follows by
squeezing the integrals of $\sin^{2j}$ between the adjacent odd
powers on $[0,\pi/2]$ and integrating by parts. Each increment of
two in either $b$ contributes a factor tending to one after scaling.

### Change of variables for the absolute wedge

Choose one neighbor $j(i)$ of each vertex on the support. Write
$P_i=P_{i,j(i)}$ and $a_i=q_{i,j(i)}/2$ for this choice only.
Use any linear coordinates on the $h$-dimensional equilibrium cone.
For each choice take the signed determinant of its $h$ differentials
$dP_i$, multiplied by $\prod_i a_i/P_i$. Denote these quantities
by $W$ with the choice understood. At the same point of the cone put
$$
          R_*=\frac{|\sum W|}{\sum |W|},
$$
setting it to zero at a zero denominator. This factor is independent
of the coordinates. Since $dr_i=r_i\sum_j(q_{ij}/2)dP_{ij}/P_{ij}$,
the absolute wedge is the sum over choices of the nonnegative
densities
$$
 R_*\prod_i\left[
 a_i P_i^{a_i-1}
 \prod_{j\ne j(i)} P_{ij}^{q_{ij}/2}
 \right]\, |dP_1\wedge\cdots\wedge dP_h| .                     \tag{4}
$$
Products are over supported neighbors. This identity accounts for
cancellation **within** the wedge. It permits a signed version by
removing the absolute value in the numerator of $R_*$, using the
prescribed orientation and the disk and overall signs.

For each choice use its $P_i$ as variables. At a regular inverse
the lengths are determined by the $2h$ equilibrium equations and
the $h$ linear equations $t_{i,j(i)}=P_i(m_i+D_i)$. The regular
inverse is unique and rational in the positions and selected
shares. The domain test is nonsingularity and positivity of the
lengths. For the other choices' determinants at that inverse
use the present shares as coordinates. Ratios, shared derivatives
and hence $R_*$ are piecewise rational. To track the signed version
one may use the sign of the full linear determinant with the rows
in [the prescribed order](hermite.md#evaluating-a-term-by-linear-systems).
Null sets for the countably many integer $q$ may all be discarded.

### Fixed integration domain and an integrable majorant

Use the unit-circumradius triangle. Keep $Y_u$ and write
$Y_v=Y_u+z/q$, with area factor $q^{-2}$. Include the uniform
densities at both endpoints. At each endpoint $i$ denote the
share on the distinguished edge by $p$, and let $t=q(1-p)$.
If this edge was chosen there, use $x=t$ as variable. Otherwise
use $x=qP_i$. Keep the other $h-2$ selected shares. Extend by
zero outside the inverse domain, integrating on a fixed plane
for $z$, two positive half-lines for the endpoint variables, and
the original compact domains for the rest. We have
$$
                    |z|\le2t,\qquad 0<x\le t .
$$
Indeed the actual row completed at the corners has the given mean,
and the triangle has diameter at most two. All remaining scaled
shares at an endpoint satisfy $qP_{ij}\le t$.

Multiply each endpoint's density in (4) by $q^{b_i/2}$,
including its differential. This exactly absorbs the powers left
after the area factor and the scalar normalization in (3).
If the distinguished edge is chosen the result is bounded for
$q\ge4$ by
$$
       \tfrac12(1-x/q)^{q/2-1}x^{b_i/2}\,dx
       \le\tfrac12 e^{-x/4}x^{b_i/2}\,dx .
$$
If another edge is chosen the bound is
$$
             a_i x^{a_i-1} t^{b_i/2-a_i} e^{-t/2}\,dx .
$$
Each bound is dominated by a constant times
$x^{\alpha-1}\exp(-x/16-|z|/32)\,dx$, taking
$\alpha=1+b_i/2$ or $\alpha=a_i$ respectively. All remaining
row factors are bounded by $a_i P_i^{a_i-1}dP_i$, and $|R_*|\le1$.

For fixed new variables all feasibility tests eventually stabilize.
Indeed they involve only signs of rational functions of $1/q$.
Every bounded rational expression has a limit there, and the
nonnegative rational $t$ has a limit in $[0,\infty]$. If $t$
diverges the scaled row tends to zero by the bounds just proved.
Otherwise all the scaled small shares are bounded and converge,
and $(1-t/q)^{q/2}$ tends to $\exp(-\lim t/2)$. This also holds
with exponent $q/2-1$. Thus the integral of the pointwise limits
in (4) with the stated scalings and the limiting scalar gives (3)
by dominated convergence. The construction requires just linear
solves, leading rational coefficients at $1/q=0$, powers and
ordinary integrals.

## Summation and strict positivity

For any fixed upper bound on the other edges and sufficiently
large $X$, the largest edge is unique. The integral comparison
on the arithmetic progression of step two gives
$$
 \lim_{X\to\infty} X^{5/2}\sum_{\substack{q\ge X\\
             q\text{ of prescribed parity}}} q^{-7/2}=1/5 .
$$
Consequently the answer in (1) is $\frac15\sum J$, using every
labelled disk, support, distinguished edge and admissible choice
on the remaining edges. Equation (2) controls the error on
letting their upper bound increase, proving convergence even
for the signed formula.

It remains to prove positivity. Take a sequence of inserted
pairs in the exterior triangle with corners $A,B,C$. Insert $u$
in that triangle and $v$ in the face $A,C,u$. Continue recursively
in the untouched face $A,B,u$, always using the first vertex of
the last pair as the new third corner. Use the matching support,
with every pair after the first of multiplicity one. Every second
vertex has degree three in the disk and receives no later edge.
There is just one choice in (4), with $R_*=1$ on the regular locus.

Fix the first position $Y_u$ inside $A,B,C$. For the first pair
prescribe positive $g,a,b$ and use the limiting central length
$t_{uv}/q=g$, exterior lengths $t_{vA}=a,t_{vC}=b$. The limiting
equations at $v$ are
$$
 z=(a(A-Y_u)+b(C-Y_u))/g,\qquad x_v=(a+b+D_v)/g.
$$
They have a continuous inverse on a neighborhood. The vector
equation fixes $a/g,b/g$, then $D_v>0$ fixes $g$. The finite
equations add $(a+b)z/q$ to the left of the vector equation
after multiplication by $g$, and use
$x_v=(a+b+D_v)/(g+(a+b+D_v)/q)$. They retain this invertibility
for large $q$.

At $u$ the three exterior lengths have total $gx_u-D_u$ in
the absence of descendants. Their weighted sum of corner
differences from $Y_u$ must equal $-gz$. These three equations
are invertible. Choose $x_u$ large enough for all lengths to be
positive, since the barycentric coordinates of $Y_u$ are positive.
Small prescribed descendant loads preserve positivity.

For a later pair in its local triangle first choose any positive
six lengths with no descendants and take its equilibrium positions
and two shares. The first vertex is strictly interior, and the
second lies strictly inside its prescribed face by the mean
equations. At the second vertex the three lengths are recovered
from its barycentric coordinates in that face and its share,
since the positive offset fixes their scale. At the first vertex
the share fixes the total and the two equilibrium equations fix
the three parent lengths as above, after subtracting all child
loads. Choose each new pair with sufficiently small lengths to
retain strict positivity at its immediate parent. Changes in
earlier recovered lengths are continuous, so the finitely many
earlier inequalities also persist. The inverse solves from the
last pair back to the first. The second vertex of the first pair
has no child load, so its scaled inverse stays the one just given.
This constructs an open set of positive limiting density for
arbitrary fixed positive offsets, proving (1).

After retaining the signs, the [contracted formula](split_tail.md)
reduces the leading constant to disks with one fewer vertex.

## Value for the two-point tail

There is exactly one inverse on the [share rectangle](hermite.md#all-integrated-coefficients-at-two-positions)
off ties. For $b=q/2$, in the joint moment integral substitute
$p=\exp(-s/b),\,r=\exp(-t/b)$. Multiplication of the moment by
$b^2$ gives the limiting integral
$$
 \int_0^\infty\!\!\int_0^\infty e^{-s-t}\frac{s^2t^2}{(s+t)^2}\,ds\,dt
 = 3!\int_0^1 y^2(1-y)^2\,dy=1/5 .
$$
For domination use
$(1-p)(1-r)/(1-pr)\le\min(1-p,1-r)$ and
$b(1-p)\le s$, $b(1-r)\le t$. Therefore
$$
 \lim_{X\to\infty} X^{5/2} E_2(X)
       =\frac{8}{25\pi}\sqrt{\frac2\pi}.
$$
The signed limit is its negative.

## A rational lower certificate at six points

For unit offsets the limit in (1) at $h=6$ is strictly larger
than $10^{-56}$, already on **one** labelled disk. This deliberately
small lower bound certifies the limiting exponent. The
[calculation](leading_tail.py) uses the standard triangle
$(0,0),(1,0),(0,1)$ with density two. In the preceding construction
place each first vertex at the barycenter of its parent face.
For the large pair use $g=a=b=1$, $x_u=13,x_v=3$. For every
subsequent pair place the second vertex at the barycenter of its
own face. At pair number $j\ge2$ use shares
$$
           \frac{16^{1-j}}{13\cdot16^{1-j}+1},\qquad
           \frac{16^{1-j}}{3\cdot16^{1-j}+1}.
$$
All descendants are included simultaneously in the linear solve.

Write the limiting equations as $A\ell=B$ in the $3h$ lengths,
using $g$ in place of the first matching length. Both sides are
affine in the $3h$ integration variables (positions with $z$ in
place of $Y_v$, two scaled deficits and all remaining shares).
The [receipt](leading_tail.json) records positive box radii about
the displayed point. For a unit change in coordinate $k$ let
$G_k=A^{-1}\Delta_k A$, $r_k=A^{-1}\Delta_k B-G_k\ell$ at the
center. The radius in that coordinate is chosen so its product with
$$
 \max_i (|(r_k)_i|+\sum_j |(G_k)_{ij}|\ell_j)/\ell_i
$$
is at most $1/(6h)$. Further cap the radii by $1/2$ and keep all
unscaled positions and shares interior. For an allowed displacement
$d$ the length change $e$ solves
$e=\sum_k d_k(r_k-G_ke)$. The right side contracts the ball
$\max_i |e_i|/\ell_i\le1$ into the ball of radius $1/2$ in the
same norm. Thus the matrix stays invertible and all lengths stay
positive. The missing finite-$q$ position lies inside for large $q$
since $Y_u$ is interior and $z$ is bounded.

The uniform densities cancel all $h$ derivative factors $1/2$.
The unscaled share factors $P_i^{-1/2}$ exceed one, and the two
endpoint exponentials have product greater than $3^{-9}$.
The remaining scalar $(2/\pi)^{(h+1)/2}$ exceeds
$2^{-h/2-1}$. Multiply the box volume by
$1/(5\cdot3^9\cdot2^{h/2+1})$ to obtain the rational lower bound.
The same test covers $h=2,4,8$. The separate finite and limiting
linear solves test 144 systems through $h=16$ with three offset
patterns.

~~~sh
python3 -B leading_tail.py | cmp - leading_tail.json
~~~
