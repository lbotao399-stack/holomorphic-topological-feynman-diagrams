# Height coordinates and a signed Laplace transform

Use the [labelled fixed-position cones](hermite.md#formula) with $h$
interior points $Y_i$ in the open triangle. Impose the genericity
conditions of [the fibre argument](chambers.md#the-oriented-fibers).
Write $L(t)$ for the grounded Laplacian of a disk with lengths $t$.
Orient the cone with scale first as in that formula, and include
the same disk sign $\sigma(T)$. In particular there is no division
by $h!$. For any fixed real column $g$ with all entries nonzero we obtain
$$
 \boxed{\displaystyle
 \sum_T\sigma(T)\int_{\mathcal C_T(Y)}
     e^{-g^{\mathsf T}L(t)g}\bigwedge_{i=1}^h d(L(t)g)_i
   =\frac{(-1)^{h(h+1)/2}}{\prod_i g_i}.}                     \tag{1}
$$
In fact the linear maps on the left give a signed cover of a single
orthant. For strictly concave heights $g$ the cover is one-to-one.
The result applies in every size. At even size it computes the part
of the Gaussian response differentiated in all labels. We explain
the obstruction to integrating (1) directly against the Gaussian of
the undifferentiated [physical mean](chambers.md#order-six) below.

## A matrix inequality under flips

Extend scalar heights $v$ by zero on the exterior. Call them strictly
concave if
$$
 v_i>\sum_{j\ne i}\lambda_jv_j\quad
 \text{whenever }Y_i=\sum_{j\ne i}\lambda_jY_j,\qquad
 \lambda_j\ge0,\quad\sum_{j\ne i}\lambda_j=1
$$
at every interior point. Include exterior points in the sums.
This is an open convex polyhedral cone. Indeed for each $i$ one
need only test the vertices of the compact polytope of weights.
For example $x+y-x^2-y^2$ gives such heights in the unit triangle.
The closure is given by the weak inequalities. On it, all prescribed
values lie on the upper hull of the lifted positions.

On a compatible triangulation $T$ interpolate affinely over every
triangle. Define the weight on a directed chord $ij$ by
$$
 \nabla v_{\rm right}-\nabla v_{\rm left}
      =t_{ij}(v)J(Y_j-Y_i),
$$
where $J$ is the counterclockwise quarter turn. The weight is unchanged
by reversing the edge. Nonnegativity of every weight means concavity
of the interpolant, by restriction to line segments. This is the
[height isomorphism](rooted_chains.md#odd-pieces-without-a-designated-interior-root)
from the $h$ heights to the two-block planar force kernel. In fact
the gradient jumps telescope, the kernel of the jump map consists
of affine heights vanishing on the three corners, and the force
rows are independent by propagation of a pinned planar flex across
the triangles. For the resulting grounded matrix $L_T(v)$ we have
$$
                   L_T(v)w=L_T(w)v .
$$
To see the symmetry directly, telescope the determinant of the two
gradients around each interior vertex. The change on one edge is
the difference of the two terms in this identity on that edge,
up to a common sign.

The nonnegative weight cones in height coordinates therefore glue
to the closed height cone. Indeed for a prescribed weakly concave
vector take the upper hull and triangulate each planar face using
all its sites. Extra diagonals and any edges to sites interior to
a face have zero weight. Thus the matrix $L(v)$ so obtained is
independent of the choices, continuous, and linear on each cone.
Interior points with every $t_{ij}>0$ have strictly concave heights
since all sites are exposed. Conversely, for strictly concave heights
all sites are exposed, but some diagonals may have weight zero at
a change of triangulation.

For **every** compatible $T$, even if its positive cone is empty,
$$
                L_T(v)\succeq L(v).                            \tag{2}
$$
The order means positive semidefinite difference. To prove this,
start with strictly concave heights. Any negative weight lies on
a convex quadrilateral. Otherwise one end of that chord lies inside
the triangle of the remaining three vertices. The strict height
inequality at this end says that either adjacent plane extrapolates
above the remaining vertex, giving a positive jump. Flip the negative
edge. This raises the interpolant over the open quadrilateral, so
there is no repetition and a finite sequence ends at the upper hull.

Suppose the new diagonal is $ac$ in cyclic order $a,b,c,d$, and $r$
is an affine dependence of the four points with $r_a,r_c>0$.
The change of the two grounded matrices at this flip is
$$
           -\frac{t_{ac}^{\rm new}(v)}{r_a r_c}\,
              r_{\rm int}r_{\rm int}^{\mathsf T}.
$$
Here $r_{\rm int}$ keeps the interior coordinates and is extended by
zero at other interior sites. In fact include also the four side
jumps, using unchanged exterior planes, including fictitious planes
outside the original triangle if needed. Their differences with
the diagonal changes give a stress supported on the four vertices
by telescoping. Its symmetric Laplacian kills the three affine
columns, so the new off-diagonal $ac$ entry determines it.
The new diagonal has positive weight, proving (2) by summation and
then continuity. In particular $L$ is concave in this matrix order.
For a convex combination take an upper triangulation there, then
apply (2) at both endpoints.

Every positive-edge component containing an active interior vertex
meets the exterior by the mean equations. Thus $L(v)$ is positive
definite on the active vertices, which are exactly the exposed
interior sites. For strictly concave $g$, $L_T(g)$ is consequently
uniformly positive definite over all compatible $T$.

## Two maps onto the positive orthant

The continuous piecewise linear map $v\mapsto L(v)g$ for such $g$
has derivative $L_T(g)$ inside each cone. It is strongly monotone
by integration along segments, including segments along walls by
restriction. On strictly concave $v$ the image has all coordinates
positive by applying the height inequality for $g$ to the row
weights of $L(v)$. On the boundary an inactive coordinate is zero.
The image of the open cone is therefore open by invariance of domain
and relatively closed in the positive orthant by the lower Lipschitz
bound, hence equals the orthant. The inverse is unique.

There is also a nonlinear version. The function
$v^{\mathsf T}L(v)v/3$ has gradient $L(v)v$ with derivative $2L(v)$
by the symmetry above. Both derivatives match across the walls.
Thus $v\mapsto L(v)v$ is strictly monotone in the open cone and
again maps it bijectively onto the positive orthant. For properness,
a nonzero vector of the closed cone has some positive height and
its maximum is attained at an exposed interior site. Hence
$v^{\mathsf T}L(v)v>0$ there. Compactness on the unit sphere and
homogeneity give the required growth at infinity. These two maps
give exact positive changes of variables with Jacobians
$\det L_T(g)$ and $2^h\det L(v)$ respectively.

## Signed degree for arbitrary loads

Now the entries of $g$ may have either sign, still nonzero.
Set $y=L(t)g$. At any nonempty point of a closed length cone one
has $g^{\mathsf T}y>0$ except at $t=0$, by positive definiteness on
the active labels. Thus the map to $y$ is proper on each cone by
compactness after imposing $\sum t_e=1$. The images, oriented with
the disk signs, have boundary only in the coordinate hyperplanes.
Indeed the [fibre facets](chambers.md#the-oriented-fibers) with one
zero length but all vertices active glue by flips. At the remaining
facets a vertex is inactive and its image coordinate vanishes.
This proves that the signed degree is constant on each open orthant,
for example by triangulating the length cones and cancelling common
oriented faces. For $h=1$ the boundary is just the origin.

Only the orthant with $\operatorname{sgn}y_i=\operatorname{sgn}g_i$
for every $i$ can have nonzero degree, since every other one contains
points with $g^{\mathsf T}y<0$. To compute the degree there assume
the absolute values of $g_i$ are distinct. Take the label $r$ of
largest absolute value last. Relabelling changes the disk sign and
the order of the output rows by the same sign, leaving both together
unchanged. Cross the wall $y_r=0$ with the other coordinates generic
in their matching orthant. The only unpaired boundary faces there
come from an insertion of $r$ in the unique face containing $Y_r$
of each reduced disk. On its three spokes the weights are a common
total $a$ times the fixed positive barycentric shares $\lambda_j$.
Thus
$$
                y_r=a\left(g_r-\sum_j\lambda_jg_j\right)
$$
with coefficient of sign $\operatorname{sgn}g_r$, setting exterior
loads to zero. Each regular reduced inverse continues to a unique
nearby inverse on the matching side. Indeed the other equations are
the reduced ones translated linearly in $a$, and the old weights
stay positive. Singular reduced images have lower dimension and
are avoided. The remaining paired or interior pieces have zero
net change in degree.

For the sign, write the output rows first, followed by the two
planar force blocks. The determinant has the desired fibre sign
before $\sigma$, since changing a position block to forces at fixed
positions multiplies it by the negative grounded matrix and there
are two blocks. Order old edges first, then new edges in
counterclockwise corner order. The [face determinant](separating_tail.md)
gives the sign ratio $-1$ for the disk. Moving the last row in each
of the three blocks to the end in block order costs $(-1)^{h-1}$.
The three new rows vanish on old edges. Their determinant on the
new edges is the positive doubled area of the containing face times
$g_r-\sum_j\lambda_jg_j$. Consequently the degree is multiplied by
$(-1)^h\operatorname{sgn}g_r$. Starting with degree one in size
zero gives
$$
        (-1)^{h(h+1)/2}\prod_i\operatorname{sgn}g_i.          \tag{3}
$$
This covers ties as well by proper homotopy in the open orthant of
$g$. Properness is uniform on compact subsets there by the same
active-label argument. In particular on each nonempty disk the
height coordinates have orientation $(-1)^{h(h+1)/2}$ including
the disk sign, by the unique positive inverse for strictly concave
$g$ and its positive Jacobian.

Integrating $\exp(-g^{\mathsf T}y)$ using (3) proves (1). Each cone
integral is absolutely finite by exponential decay on the section.
One may also multiply by any monomial $\prod y_i^{m_i}$, multiplying
the right side by $\prod m_i!/g_i^{m_i}$. For example at $h=6$ the
six first powers give $-1/\prod g_i^2$.

## An exact covariance response

Let $h$ be even and let $D$ now be a symmetric positive definite
covariance. Denote by $C_h(Y;D)$ the average of
[$K_h(Y;b)$](chambers.md) with $b$ centered Gaussian of covariance
$D$. For positive diagonal $D$ this is the static mean $C_h(Y)$.
For a perfect matching $P$ of the labels, varying both symmetric
entries in each derivative, we have
$$
 \boxed{\displaystyle
     \left(\prod_{ij\in P}\partial_{D_{ij}}\right) C_h(Y;D)
       =\frac{(-1)^{h/2}(2/\pi)^{h/2}}{\sqrt{\det D}}.}      \tag{4}
$$
For example if $D$ is initially diagonal and entries $s_{ij}$ are
added on a matching with $|s_{ij}|<\sqrt{D_{ii}D_{jj}}$, the mixed
finite difference is exactly
$$
          (-1)^{h/2}\left(\frac2\pi\right)^{h/2}
          \prod_{ij\in P}\arcsin\frac{s_{ij}}{\sqrt{D_{ii}D_{jj}}}.
$$

Here is a transform derivation keeping each disk separate up to
the last integration. By the [Gaussian area formula](hermite.md#gaussian-derivation)
the response on a disk is the integral of
$2^h\mathbb E[\delta(W+b)\bigwedge_i dW_i]$, with
$W=\sum_e c_e\sqrt{t_e} f_e$, $c_e$ the grounded incidence columns
and $f_e$ independent standard normals. The uniform absolute count
there also works for correlated added noise by conditioning on its
direction. At fixed lengths Fourier inversion gives this form as
$$
 \frac{(-1)^{h/2}}{(2\pi)^h}
    \int_{\mathbb R^h}
       e^{-g^{\mathsf T}(D+L(t))g/2}
       \bigwedge_i d(L(t)g)_i\,dg .
$$
Indeed the tilted mean differentials are $\mathrm i\,d(Lg)_i/2$,
and any Wick pair uses the same edge differential twice and vanishes
in the wedge. The Fourier variable here is integrated first.

For the mixed finite difference on a small box inside the positive
definite cone the integrated covariance derivatives supply one factor
$-g_i g_j$ per pair. Absolute interchange now holds. In detail at fixed
$Y$ there is $c>0$ with
$$
   g^{\mathsf T}L(t)g\ge c\sum_i L_{ii}(t)g_i^2,
   \qquad
   \sum_i|g_i y_i|\le 2\sum_i L_{ii}(t)g_i^2 .
$$
For the first inequality use the finitely many extreme rays and
positive definiteness on the active labels, then add. The second
follows edge by edge. Thus for fixed $g$ off the coordinate planes
the absolute integral over one cone of the length-dependent part
is bounded by
$$
         \int_{\mathbb R^h} e^{-c\sum|g_iy_i|/4}\,dy
                    = (8/c)^h/\prod_i|g_i|.
$$
The linear map has at most one regular inverse on that cone. The
matching removes every denominator and the Gaussian in $D$ is
uniformly integrable on the box. Apply (1) with the length scale
doubled to obtain $2^h(-1)^{h/2}/\prod g_i$ for the signed inner
integral. The elementary Gaussian integral in $g$ and shrinking
the box prove (4). Smoothness in $D$ also follows from the finite
orthant expansion of $K_h$. As a separate check, covariance
differentiation is mixed spatial differentiation of the Gaussian
density. Only the full product of signs in
[the sign formula](chambers.md#all-sign-combinations) survives, with
coefficient $(-1)^{h/2}$ and the differentiated integral reduces to
$2^h$ times the density at zero.

Before differentiation the absolute double integral diverges.
Indeed the absolute value of the signed inner answer already gives
a nonintegrable lower bound near each coordinate hyperplane. Thus
(4) provides no value for the undifferentiated sixth mean.

## Exact checks

The [replay](height_degree.py) uses one nested list of rational
positions through size six and the complete enumeration of
compatible labelled disks at those positions. It tests the signs
by a full force determinant, the symmetry in height coordinates,
positive definiteness for the strictly concave direction, and
signed multiplicities on all orthants at four loads. It computes
(1) separately by integrating every simplicial cone. For rows of
a matrix $V$ giving its height rays, the contribution is
$$
     (-1)^{h(h+1)/2}
     \frac{|\det V|\det L_T(g)}
       {\prod_j (V L_T(g)g)_j}.
$$
To find the rays, cut the unit height simplex successively by the
nonnegative jump inequalities. Two current vertices span an edge
exactly when no third vertex shares all their common tight rows.
A new vertex is the intersection of a cut edge with the cutting
plane. Cone from the first vertex to each opposite facet and repeat
to triangulate. The [receipt](height_degree.json) at six has 217
embedded layouts, 202 with positive weights and 1,567 simplicial
cones. The second and third loads each have two cancelling inverses
in a nonmatching orthant in addition to the unique inverse at the
matching sample.

```sh
python3 -B height_degree.py | cmp - height_degree.json
```
