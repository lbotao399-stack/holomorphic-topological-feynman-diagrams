# Independent grounded check of the response coordinates

All eight [response charts](../../explore/five-d-cs-costello/order-six/cartan/fiber.md)
pass a direct network computation. This check constructs no cycle
routing. It also verifies the positivity of the eight full control
boxes by interpolation in a positive basis.

## Recovering the response

On the graph left after deleting the second star ground the last
vertex in numerical order. Write $M$ for the edge incidence matrix
with that row removed and $L$ for the diagonal length matrix.
Use the grounded Laplacian $B=ML^{-1}M^{\mathsf T}$. Take as loads
the first and second terminals against the third, then the first
and second neighbours of the star against their third. In each
case the vertex list is sorted. Put the four loads in the columns
of $P$. Form
$$
 \begin{pmatrix}G&W\\W^{\mathsf T}&N\end{pmatrix}
     =P^{\mathsf T}B^{-1}P,\qquad
 r=(\det B)\prod_e L_{ee}.
$$
These are the energy pairings of the four loads and the cotree
sum. In this unicyclic case the latter is the sum of the lengths
on the cycle by the tree expansion.

With the recorded response $H$ put $D=G-H$. Without dividing
by a possibly vanishing minor the [replay](2026-12-13-cartan-fiber.py)
forms
$$
 \alpha=r\det D,\qquad \beta=r\det W,\qquad
 T(\delta)=r\, W^{\mathsf T}\operatorname{adj}(D)W-\alpha N .
$$
The common response of the full network follows by adding the
star energy to $N$ and minimizing over its currents. These
formulas agree with the routed minors after eliminating the
cycle variable. For the mixed determinant both bases must
use the same cycle orientation, as in the response calculation.

The [receipt](2026-12-13-cartan-fiber.json) checks every recorded
coefficient in the two varying lengths by interpolation on
$\{1,2\}^2$. For each core a second interpolation on $\{1,2\}^6$
gives all 320 multiaffine coefficients at its fixed response,
including the mixed-minor support and the absence of a mixed
length term in every numerator except the arm at $m$.
The support of $\beta$ is independent of $H$.
All eight affine determinants in the two lengths are nonzero.
The discriminants in the receipt use $A=\alpha$ and the variable
$\beta$ itself, before any rescaling to the control box.

## Forward Jacobian from currents

Attach the three recovered lengths $\delta_i/\alpha$. For each
core, in addition to the original test, increase the two selected
lengths by $i/173,j/227$ for $1\le i,j\le3$. Reconstruct the
entire grounded network. Each response equals the original $H$
and the new cotree sum equals $\beta^2/\alpha$.

Let $u,v$ be the signed currents on one recovered arm for the
two original loads on the full network. The change in the
response under unit change in this resistance is
$$
 \begin{pmatrix}u^2&uv\\uv&v^2\end{pmatrix}.
$$
This follows by differentiating the inverse grounded Laplacian
and dividing the voltage drops by their common resistance. Thus
the three rows $(u^2-uv,v^2-uv,uv)$ directly yield the transpose
of the forward Jacobian in arm coordinates. The absolute
determinant is $|\alpha/\beta|^3$ at all 80 settings.

## Field and control boxes

Only the numerator at $m$ can be quadratic in $\beta$. Write
its discriminant as $\Delta(\alpha)$. With
$\alpha=v^2$ the needed root has degree at most four under
the square root. In the five cases 56, 59, 61, 62 and 64 the
chosen length $z$ joins $m$ to another neighbour $n$.
One can use $n$ as the common sink of the two neighbour loads.
When $z=0$ the load from $m$ to $n$ has zero energy and zero
cross terms, by contraction. Thus the corresponding row of
$N$ and column of $W$ vanish. The displayed numerator at $m$
is divisible by $z$ and factors into linear terms. This proves
the genus-zero case uniformly. The other three control
discriminants are square-free quadratics with nonzero constant
term. Their fields have genus one, without asserting that all
these fields are necessary for the complete period.

Pull each of $y,z,\delta_i$ back to the control box by mapping
each axis affinely to the unit interval. These are polynomials
of degree at most two in each variable. On values $a,b,c$ at
$0,1/2,1$ apply
$$
                   (a,b,c)\longmapsto (a,2b-(a+c)/2,c)
$$
separately on each axis. The result consists of coefficients
in the product basis of $(1-t)^2,2t(1-t),t^2$. These basis
functions are nonnegative and sum to one. The least coefficient
across all five polynomials is strictly positive on every box.
The replay also checks the rational multiplier of the definite
integral. Indeed the integrals of $\alpha^{-1/2}$ and
$|\beta|^{-2}$ on the respective intervals give
$2\epsilon\sqrt{\alpha_*}$ and
$\epsilon/((1+\epsilon)|\beta_*|)$, with the absolute affine
Jacobian still to divide out.

~~~sh
python3 -B notes/reviews/2026-12-13-cartan-fiber.py \
 | cmp - notes/reviews/2026-12-13-cartan-fiber.json
~~~
