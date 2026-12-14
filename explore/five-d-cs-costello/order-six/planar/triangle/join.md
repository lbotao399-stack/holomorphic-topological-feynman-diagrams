# A single integral for each planar rank coefficient

Use the [triangle conventions](README.md). All triangle positions
in the formula below are fixed, including the exterior corners.
No coefficient of lower order is needed in the integral. We will
prove the odd and even cases simultaneously.

On the rows of the grounded Laplacian take the random vector
$$
 W=\sum_e c_e\sqrt{t_e}\,f_e ,
$$
where $c_e$ is the interior endpoint difference column, the boundary
basis vectors being zero, and the $f_e$ are independent standard
real Gaussians. Write $b_h$ for the column of $h$ ones.
Choose a row $B$ and $h-1$ rows $L$ with
$Bb_h=1,\ Lb_h=0,\ \det\binom{B}{L}>0$.
The real angular form meant here is
$$
 \alpha_h^*=2^{h-1}\mathbb E\!\left[
    \delta(LW)\operatorname{sgn}(BW)^{h+1}
    \bigwedge_{j=1}^{h-1}d(LW)_j \right].                   \tag{1}
$$
The delta means evaluation at zero of the Gaussian density in
those $h-1$ coordinates times conditional expectation. In odd
rank use the sign factor one. In particular $\alpha_1^*=1$.
Changes of the complementary rows cancel by the Jacobian, and the
value of $BW$ on $LW=0$ is independent of the splitting. A positive
rescaling of $b_h$ has no effect. Under a constant change of row
coordinates transform $b_h$ with $W$. Only the orientation sign
remains.

Let $\tau_0=1$ and, for $h>0$, put
$$
 \tau_h=\sum_T\sigma(T)\int_{t>0\ \text{modulo scale}}
                   \alpha_h^*\wedge\Theta_h .                \tag{2}
$$
The sum is over the simple triangular disks with $h$ interior
vertices. In particular their numbers at $h=1,\ldots,6$ are
$1,3,13,68,399,2530$. The support restriction for the moving
triangle need not hold in (2).

**Theorem.** For the [original single-word coefficients](../README.md#1-the-coefficient-multiplying-one-cyclic-word),
$$
 \boxed{\displaystyle k_{2j}^{\rm top}=\tau_{2j},
       \qquad k_{2j+1}^{\rm top}=-2\tau_{2j+1}.}              \tag{3}
$$
In particular $k_6^{\rm top}$ itself has the integral (2) without
any insertions. This does not evaluate the remaining periods.

## Differential and scale limits

On the extended space with a moving boundary corner,
$$
 d\alpha_h^*=
 \begin{cases}
 \pi^{-h/2}\rho_h,&h\text{ even},\\
 0,&h\text{ odd}.
 \end{cases}                                                 \tag{4}
$$
Indeed the delta differentials repeat rows. In even rank the sign
derivative supplies $2\delta(BW)d(BW)$ first, hence
$2^h\mathbb E[\delta(W)\bigwedge dW]$. The
[conditional Gaussian calculation](../../logarithmic/count.md#a-signed-determinant-as-a-zero-count)
gives (4), including the factor of $\pi$. These differentiations
can be made distributionally before expectation since the map
from the Gaussian coordinates to $W$ is surjective. The resulting
form is smooth at positive times. On the sector cubes the
[static form calculation](static.md) gives smooth limits. The
relevant observation is that in a smooth frame one only needs
the normalized direction of $b_h$ in that frame, not its size.

For the scale face of a set of shrinking edges $H$, start in
a cycle basis adapted to its connected components in the trivalent
ribbon. Write $r_j$ for the number of independent cycles in component
$j$, $R=\sum_j r_j$ and $q=h-R$. These are cycles of the
**trivalent** graph, dual to the edges of the triangular disk.
The cycles within a planar component can be taken around its
bounded faces. In the original basis each such cycle encloses a
nonempty collection of interior vertices with coefficients one,
even when a bounded face contains other edges. Thus the transformed
$b_h$ has a nonzero restriction $b_j$ to each positive-rank block.
For ordinary triangular fillings these restrictions are exactly
the columns of ones on the respective interior vertices.

Scale the inner rows by the inverse square root of the common
shrinking scale. The random vector and its tangential derivatives
split into independent inner and outer blocks. After a common
positive normalization the direction in (1) tends, when $R>0$,
to $(b_1,\ldots,b_m,0_q)$ on the positive-rank blocks and the
quotient. This calculation uses a constant adapted frame on the
face, with scalings depending on the normal variable alone. It
can also be obtained by first restricting to each positive scale
and then taking the tangential limit. The quotient rows now enter
as $\delta(W_Q)\bigwedge dW_Q$. Their expectation with factor
$2^q$ is zero for odd $q$ and $\pi^{-q/2}\rho_q$ for even $q$.
The case $q=0$ has factor one.

## Joining the independent blocks

Here is the sign and normalization for more than one shrinking
component. This identity also applies to ordinary direct sums on
a nonsingular face. Suppose the positive-rank blocks are in order
$j=1,\ldots,m$, of sizes $r_j$. Normalize the first scale to one
and call the remaining relative scales $v_2,\ldots,v_m>0$, in
this order. In each block write
$$
 a_j=B_j W_j,\qquad u_j=L_j W_j
$$
before scaling, choosing the rows for $b_j$. In (1) for their sum,
take first row $a_1$, then rows
$$
 u_1,\quad \sqrt{v_2}a_2-a_1,\quad\sqrt{v_2}u_2,\quad
  \ldots,\quad \sqrt{v_m}a_m-a_1,\quad\sqrt{v_m}u_m .
$$
This is a positive row change. In the top relative-scale degree
the vector differentials $du_j$ acquire no extra terms since
$u_j=0$ on the deltas. The powers of $\sqrt{v_j}$ on them cancel
the corresponding delta Jacobians. The scalar differences must
all supply their relative-scale differentials. Bringing these to
the front gives the sign
$$
 (-1)^{\sum_j(m-j)(r_j-1)} .                               \tag{5}
$$
For each $j>1$ the signed integral of the scalar differential
against its delta is $\operatorname{sgn}(a_j)$ if $a_j$ and $a_1$
have the same sign, zero otherwise. The zero values have conditional
measure zero. The absolute one-variable integral is at most one,
so the exchange with the remaining Gaussian moments is justified.

Reflect each independent Gaussian block separately. Its differential
wedge has parity $r_j-1$. Of $2^m$ sign patterns only the two
constant patterns remain. They give equal contributions since
$$
 (R+1)+(m-1)+\sum_j(r_j-1)=2R .
$$
Thus the common-sign restriction replaces the sign factors by
$\prod_j\operatorname{sgn}(a_j)^{r_j+1}$ and multiplies the
average by $2^{1-m}$. The prefactor becomes
$2^{R-m}=\prod_j 2^{r_j-1}$. After integration with the scale
differentials first, the answer is precisely
$$
 (-1)^{\sum_j(m-j)(r_j-1)}
 \alpha_{r_1}^*\wedge\cdots\wedge\alpha_{r_m}^*              \tag{6}
$$
with the indicated directions $b_j$. In particular odd blocks
can survive even when the full rank is even.

## Applying Stokes to the moving triangle

Write $\mathcal A=0,\mathcal B=(\lambda,0),\mathcal C=(0,1)$
for the exterior corners in order, for $0\le\lambda\le1$.
Use $d\lambda$ first, then the projective orientation of the
[recursion proof](README.md#orientation-and-the-four-point-equation).
Integrate $d(\alpha_h^*\wedge\Theta_h)$ over the extended domain.
The $\lambda=1$ face gives $\tau_h$ after summation, and
$\lambda=0$ gives zero by collinearity. By (4) the left side is
$T_h(1)/h$ for even $h$ and zero for odd $h$, since the remaining
first-coordinate rows scale by $\lambda^{h-1}$. We describe all
other boundary terms.

### The faces with shrinking cycles

A connected component with $r$ cycles and $k$ slots leading out
has $e=3r+k-3$ edges. It has at least three slots. Indeed after
adding the exterior vertex, the trivalent graph is dual to a simple
triangulation of the sphere, so it has no cut of size one or two.
An omitted edge joining two vertices of the component counts for
two extra slots.

On the scale face, the shape of this component can contribute at
most $2r$ position differentials. In an adapted cycle basis the
quotient currents are determined without using the shape. Dividing
the interior voltage equations by the shrinking scale then
determines the interior currents as in the
[scale limit of the recursion](README.md#external-variation-and-the-three-contact-term).
The positions are obtained from cycle coordinates by an invertible
linear change with possible exterior offsets. Inner shapes only
affect their own cycle coordinates. No relative component scale
occurs in these positions.

A tree component has no shape dependence in either form and no
scale dependence in (1). Thus if present, only a single shrinking
edge by itself can contribute. Otherwise all components have
positive rank. After the relative scales are used in (6), a
component has $r-1$ further degrees from the angular form. Its
$e-1$ shape dimensions require $e-1\le 3r-1$, so $k=3$.
Each such component is the full inside of a separating triangle.
In fact its cut has three edges, its complement is connected
since each component would require three cut edges, and its
dual cut is a triangle. The exterior vertex is on the other side.
Contract all the fillings. This gives a simple quotient disk with
$q$ interior vertices and distinct selected triangles. Necessarily
$q>0$, since a quotient triangle with no interior vertices has no
remaining internal edges. Conversely one recovers the face by
choosing the indicated fillings, with the components treated as
an unordered set.

All the inner positions must be differentiated in their own
shapes. Affine changes of their three corner positions then give
a factor $\Delta_j^{r_j}$ in each filling, with the oriented
quotient area $\Delta_j$. Each power here has its actual sign.
The residual quotient form is $\pi^{-q/2}\rho_q\wedge\Theta_q$.
Its $\lambda$ integral including the areas is $1/h$ times the
contraction at one, by degree $q-1+\sum_j r_j=h-1$.

For clarity we give the orientation of the result.

* Order the inner edge lists first, the quotient last. Order
  interior vertices by the same blocks. The sign $\sigma$ is the
  product of the separate signs. Replacing a cyclic triple by its
  filling moves only entire edge pairs past other slots. In the
  incidence determinant replace the last row of each filling by
  the sum of the rows in that filling. If the omitted row belongs
  to the filling, omit its last row instead and use that slot
  as quotient root. The other $2r_j$ rows in each block move to
  the front with even sign. Moving the inner cycle rows past
  quotient incidences or another block's incidences also costs
  even sign.
* For a total of $e_H$ shrinking edges and $d\lambda$ first, the
  scale face at zero has sign $(-1)^{e_H}$ before
  $d\lambda$, the small projective volume and the quotient volume.
  This follows by contracting the full volume with its Euler
  vector, then using the negative normal in the shrinking scale.
  Decompose the small projective volume with the relative scales
  first. Its sign is $(-1)^{\sum_j(m-j)(e_j-1)}$, cancelling
  (5) since $e_j=3r_j$.
* Moving $d\lambda$ to the front across the relative scales
  and the inner forms costs $(-1)^{3R-1}$. Together with the
  scale face this gives minus one. Splitting the two coordinate
  blocks of $\Theta_h$ costs the remaining sign
  $(-1)^{\sum_{j<l}r_jr_l}$, as $q$ is even. The complete
  two-coordinate blocks have even degree.

Thus for $o$ odd-sized fillings the signed contribution is
$-(-1)^{\binom o2}/h$ times the quotient integral with the
insertions $\tau_{r_j}\Delta_j^{r_j}$. There is no ordering
factor. A rooted disk has trivial stabilizer, and permuting
the auxiliary block order does not change this result.

### Single-edge faces

Here the scale face simply sets one edge to zero. Let the two
triangles along that edge $ij$ have opposite corners $k,l$.
If $kl$ is absent, the usual diagonal flip cancels the face.
The reduced mean equations and (1) agree. To see the orientation,
order the deleted edges first and order the other edges identically.
Contract the first incidence row at the deleted edge, choosing
the two triangles first and tail then head. This gives the same
incidence and cycle determinant after merging. On the slots the
two ways of splitting a cyclic quadrilateral have opposite signs
by the one-step shift of four slots. This proves cancellation,
including the exterior parameter.

If $kl$ already occurs, the formal flip creates a pair of parallel
edges. In the disk between them every strict interior position is
on the line $kl$ at the collapse since the remaining attachments
are only $k,l$. If there are $d$ such positions they add at most
$d+1$ differentials after the interior endpoints are included,
the extra one allowing $d\lambda$. Hence $d=1$ is necessary.
The enclosed vertex then has degree two after deleting $ij$.
For an existing **interior** $kl$ flip the other copy out again.
Its opposite vertices are this degree-two vertex and a vertex on
the other side. The added edge is absent, so this produces another
simple disk. The two collapse faces cancel. Indeed each flip has
the local sign just calculated. On the intermediate disk the two
faces setting either copy to zero have opposite orientations,
since exchanging the two labels preserves the residual forms but
reverses the edge volume. This argument uses the intermediate
disk only on the two faces.

It remains to consider an existing **exterior** $kl$. Only the
side $\mathcal B\mathcal C$ contributes. The other two supporting
lines do not vary. A surviving face is uniquely obtained from a
disk with $h-1$ interior vertices by inserting one vertex $j$ into
the triangle incident to $\mathcal B\mathcal C$, then collapsing
the weight from $j$ to the opposite corner $i$. The two remaining
weights at $j$ have sum normalized to one. With $v=t_{j\mathcal C}$
its position is $(\lambda(1-v),v)$ and its two-row wedge is
$(1-v)d\lambda\wedge dv$. When $h>1$ integrate the relative
scale of the remaining disk by (6), in block order $1,h-1$,
with sign positive there.

Here are the remaining signs. Put $ij$, $j\mathcal B$,
$j\mathcal C$ first in that order, and $j$ first among the
interior vertices. The inserted disk has $\sigma=-1$, as for
the unique one-interior disk. The single-edge face contributes
$-d\lambda$ followed by the residual projective orientation.
Writing the quotient scale as $s$, this orientation is
$dv\wedge d\log s$ followed by the quotient projective volume.
In the form, placing the first two position rows together costs
$(-1)^{h-1}$. Moving $d\lambda\wedge dv$ past the angular rows
costs no sign. Thus the sign including $\sigma$ is $(-1)^{h-1}$.
For $h=1$ the same computation simply omits $s$. The full term is
$$
 (-1)^{h-1}\tau_{h-1}
 \int_0^1\!\int_0^1 (1-v)\lambda^{h-1}\,dv\,d\lambda
 =\frac{(-1)^{h-1}}{2h}\tau_{h-1}.                         \tag{7}
$$

## Recombination

Set $U_h=i^{h\bmod 2}\tau_h$, where $i^2=-1$, and
$U(z)=\sum_{h\ge0} U_h z^h$. Since the quotient has even size,
$i^{h\bmod2}(-1)^{\binom o2}=i^o$ on every surviving face.
Move the scale terms to the left-side derivative integral and
solve for the fixed endpoint $\tau_h$. Including (7), this gives
$$
 h U_h=-\frac i2 U_{h-1}
      +\sum_{0<q\le h,\ q\ {\rm even}}
        T_q\left([z^{h-q}]\prod_v U(z\Delta_v)\right).
$$
The $q=h$ term when present is (4). In particular $U_1=-i/2$
as also follows from the signed area of the one-interior disk.
For every filling the oriented areas sum to one. Substituting
$U=e^{-iz/2}A$ therefore reduces the equation exactly to the
[even recursion](README.md#disk-formula). Both series have
constant term one and the coefficient recursion is triangular.
This proves (3) with the phase $b=-i/2$. Switching the branch
complex-conjugates the series and preserves the displayed real
coefficients.

The [finite orientation check](join.py) traverses every disk through
six interiors, checks the simple and double flips and the insertion
sign at the pendant, and reconstructs all positive-rank fillings
with even quotient. The [counts](join.json) at six include 27,324
ordinary flip incidences, 11,970 duplicate incidences, 5,049
collinear zeros, 798 tangential zeros and 399 contributing pendants.
The general proof above does not depend on the enumeration.

~~~sh
python3 -B join.py | cmp - join.json
~~~
