# A third exact integration on marked triangle disks

Use the [fixed triangle with one mark](marked.md) in even size
$h\ge2$. Write $r$ for the marked interior vertex. We need
only disks for which all [separating triangles](marked_blocks.md#sharp-support)
strictly enclose $r$. Use positive edge weights $t_{ij}$, and the
ordinary signed density $f$ against projective log volume, including
the disk sign. Take the [three exterior rescalings](disk_law.md)
together with an **independent rescaling at the mark**. After common
dilation these give three integration variables.

The full marked density decomposes into finitely many components
for these rescalings. At fixed component there is an exact law
on the tetrahedron, and all three variables integrate in algebraic
functions, logarithms and dilogarithms with an overall factor
$\pi$. This works for arbitrary integer face powers. In particular
for $D_6(1)$ the remaining dimension is fourteen per marked disk.
These are partial integrations. The reduced integrals and the
total leading coefficient at order six remain separate questions.

## The component theorem

Let $Y_i$ be the three barycentric shares at vertex $i$. Let $H_i$
be harmonic away from the corners and $r$, with values zero at
the corners and one at $r$. For three positive corner scales
$d=(d_0,d_1,d_2)$ and an independent positive scale $v$ define
$$
 d_r=d\cdot Y_r,\qquad \mu=v/d_r,\quad
 Z_i=Y_i-H_iY_r,\quad
 \phi_i=d\cdot Z_i+vH_i,\qquad t'_{ij}=\phi_i\phi_j t_{ij}.
$$
In particular $\phi_r=v$. The transformation preserves log volume.
There are unique coefficients $f_k$ such that
$$
 \boxed{\displaystyle
   f(t')=\frac{(d_0d_1d_2)^h}{d_r^3\prod_{i\ne r}\phi_i^3}
                     \sum_{k=0}^{h-2} f_k(t)\mu^{k+1/2}.}       \tag{1}
$$
Unless specified, products over $i$ range over interior vertices.
At identity $f=\sum_k f_k$. Each $f_k$ separately transforms by its
own summand in (1). Each is absolutely integrable, and the nonzero
ones are independent over the constants by the distinct powers.

For a triangulation $T$ cut at all separating triangles. Let $R(T)$
be the sum of $\lfloor(b-1)/2\rfloor$ over the pieces, with $b$
the number of new interior vertices of a piece. Delete the mark
and triangulate the hole in all ways without adding vertices.
Let $R_0$ be the minimum $R$ of the resulting disks. With
$p=h/2-1$ and $d_*=\deg r$, support requires
$$
 \boxed{\displaystyle
  \max\{p-R(T),\ p-R_0,\ \lceil(d_*-3)/2\rceil\}
         \le k\le p+R(T).}                                    \tag{2}
$$
Every index in this interval occurs at every supported disk
through size six, in the sense of a nonzero function of lengths.
The [modular replay](root_scale.json) gives the complete counts.

| Size | Supported marks | Nonzero components | Intervals and multiplicities |
|---:|---:|---:|---|
| 2 | 3 | 3 | $[0,0]$ on 3 |
| 4 | 55 | 90 | $[0,2]$ on 7, $[1,1]$ on 27, $[1,2]$ on 21 |
| 6 | 1,428 | 4,170 | $[0,4]$ on 132, $[1,3]$ on 351, $[1,4]$ on 297, $[2,2]$ on 243, $[2,3]$ on 189, $[2,4]$ on 216 |

For every [successive singleton chain](chain_state.md) at any
even size only $k=p$ occurs, since $R(T)=0$ and the full density
is nonzero. In particular the response to changing only $v$ has
no sign reversal there.

## Removing the marked vertex

The link of $r$ is an induced cycle. Any extra chord would form
a separating triangle meeting $r$. After deleting $r$ the graph
including the outer triangle remains 3-connected. Indeed it has
at least four vertices, and any new cut of size two or less would
give a cut through $r$ of size at most three in the original
sphere triangulation. Such a cut must be a separating triangle
by the [triangulation criterion](rooted_rigidity.md#nonzero-determinant-by-adding-one-bar).
The link can therefore be filled in every polygon triangulation
without parallel edges.

Use the nonroot grounded Laplacian $N_0$ on this deleted graph
with the positive weights $\bar t$ below. Write $Y_i^0$ for its
harmonic positions. There is a positive chart
$$
 \bar t_{ij}=(1-H_i)(1-H_j)t_{ij}\quad(i,j\ne r),\qquad
 b_j=(1-H_j)t_{rj},\qquad g=\sum_j b_j .                      \tag{3}
$$
Here $b_j$ is zero off the link and the sum includes exterior
neighbors. In the inverse define the nonroot column
$w=N_0^{-1} b_{\rm int}$, extended by zero on the corners,
and $\psi_i=1+w_i$. Then
$$
 \begin{gathered}
 t_{ij}=\psi_i\psi_j\bar t_{ij},\quad
 t_{rj}=\psi_j b_j,\quad H_i=w_i/\psi_i,\\
 Y_r=\sum_j b_j Y_j^0/g,\qquad
 Y_i=(Y_i^0+w_iY_r)/\psi_i\quad(i\ne r).
 \end{gathered}                                                \tag{4}
$$
To check this, substitute into the force equations. The nonroot
minor of the grounded matrix $L$ is $N=\Psi N_0\Psi$ with
$\Psi=\operatorname{diag}(\psi_i)$. Its diagonal follows from
$N_0 w=b_{\rm int}$. The Schur complement at $r$ equals $g$.
The formulas prove both inverses, including for edges to exterior
vertices. The original interior graph is connected since the
interior neighbors of any corner are joined along its link and
the nonexterior triangles are joined across internal edges.
Hence $0<H_i<1$ away from the root and corners by the maximum
principle. Also $Y_i^0$ is strictly inside the triangle for each
nonroot interior point. Indeed, on deleting the two other corners
there is still a path to each prescribed corner by 3-connectivity.
Thus all three entries of $Z_i=Y_i^0/\psi_i$ are positive.

In these coordinates $\bar t$ undergoes the ordinary harmonic
rescaling by $a_i=d\cdot Y_i^0$, while $b_j$ is multiplied by
$v a_j$. In particular $w_i$ changes to $v w_i/a_i$ and $g$
to $v d_r g$. This proves the transformation law for the weights,
the multiplicative group action and $Y'_{rj}=d_jY_{rj}/d_r$.
With all corner scales one, this action simply multiplies $b$
by $v$.

Here are details about log volume. For any positive harmonic
multiplier $\phi$ with fixed boundary values, allow the marked
vertex as an extra boundary if needed. Use the signed and unsigned
incidence matrices $C,S$ restricted to free vertices, and
$N=C\operatorname{diag}(t)C^{\mathsf T}$ for their grounded
metric. Differentiating the force rows gives the log Jacobian
matrix
$$
 I-S^{\mathsf T}\operatorname{diag}(\phi)^{-1}N^{-1}
        C\operatorname{diag}(t_e\Delta_e\phi)
$$
with oriented differences matching $C$. Exchanging the rectangular
factors gives determinant
$$
 \frac{\det(N-C\operatorname{diag}(t_e\Delta_e\phi)
              S^{\mathsf T}\operatorname{diag}(\phi)^{-1})}{\det N}
 =1.
$$
The corrected matrix is $\operatorname{diag}(\phi)N
\operatorname{diag}(\phi)^{-1}$ by harmonicity on the diagonal
and direct evaluation off it. These changes commute with dilation,
so the same holds for projective volume. Chart (3) also has log
Jacobian one, by taking $v\downarrow0$ with exterior values one
after dividing all marked spokes by $v$. The resulting formulas
extend smoothly and positively at zero.

## Proof of the exponent bounds

Work on the full positive cone with one projective direction
understood. Take the root row last. In the [marked determinant
formula](marked_blocks.md#the-marked-determinant), expansion on the
root column leaves $m=h-1$ rows. Its singles and pairs on these rows
are respectively
$$
 -N\,dH/g,\qquad
 \mathcal B-g^{-1}(N\,dH)\wedge(N\,dH)^{\mathsf T},
 \qquad \mathcal B=-dN\,N^{-1}\wedge dN .                     \tag{5}
$$
Here $d$ acting on a function denotes the differential, and $H$
as a column uses only the $m$ nonroot entries. Indeed $L^{-1}e_r$
has entries $(H,1)/g$, and the nonroot block of $dL$ is $dN$
with last column $-d(NH)$. Completing the square in the middle
inverse of $-dL L^{-1}\wedge dL$ gives (5).
With $j$ pairs the outside factor, up to constants, is
$g^{h/2-j}/\sqrt{g\det N}$.

At fixed positions the full matrix is block diagonal in a
constant frame, by [cutting the separators](marked_blocks.md#separating-all-scales).
In each block of size $a$ the curvature
$-dL L^{-1}\wedge dL$ uses at most $a-1$ directions, as it
annihilates that block's scale. Thus contributions with
$j>R(T)$ vanish after wedging the position differentials.
The same argument works for branching cuts, eliminating deepest
pieces first. It uses only the block metric, without specifying a
marked column.

In a remaining term choose $\ell\le j$ pairs from $\mathcal B$.
There are $l=m-2\ell$ factors of $N\,dH$ including the pair
corrections. The total scalar power of $g$ becomes $-l/2$.
Apply (4) at $b\mapsto v b$, where $v$ is a constant parameter
and $\psi_i=1+v w_i$. Strip a left $\Psi$ from every nonroot
row, cancelling the corresponding factor in $\sqrt{\det N}$.
Then the single column before $g$ powers and the differential
used twice in $\mathcal B$ reduce to
$$
 v N_0\Psi^{-1}dw,\qquad
 dN_0+E N_0+N_0 E,\qquad
 E=\operatorname{diag}(v\,dw_i/\psi_i).
$$
The middle inverse is now $N_0^{-1}$. Modulo the two root
position differentials the nonroot position rows are
$$
    \psi_i^{-1}\big(dY_i^0+(Y_r-Y_i^0)v\,dw_i/\psi_i\big).
$$
After pulling out $\prod_i\psi_i^{-2}$ from those rows and
$v^{l/2}$ from the singles and $g$ powers, each remaining
$dw_i/\psi_i$ can occur at most once by alternation. At least
$l$ such factors come from the singles and only the additional
ones carry $v$. Clearing the denominator by one more
$\prod_i\psi_i$ therefore gives degree at most $m-l=2\ell$.
This proves the range $p-\ell\le k\le p+\ell$.

The ordinary [corner covariance](disk_law.md#covariance-with-insertions)
then gives (1) by first applying the root scaling $\mu$, then the
corner scaling. Although $\mu=v/d_r$ depends on the original point,
this composition is being used for scalar log densities only.
The full transformation already has log Jacobian one. Uniqueness
gives the law of the individual coefficients, by composing with
a second root scaling. Interpolating at distinct positive $v$
with corner scales one expresses each coefficient as a bounded
linear combination of transformed densities, since
$1+(v-1)H_i$ is between $1$ and $v$. The [absolute integral
bound](static.md#fixed-position-estimate) and the log Jacobian
thus give absolute convergence component by component.

### Losses at zero root scale

At $v=0$ the position map in (4), including $Y_r$, still has full
rank $2h$ generically. To see this, each triple on the deleted
graph is generically noncollinear by disjoint paths to the
three exterior corners and the [large weight test](support.md#an-internal-scale-direction).
For the planar force derivative on the nonroot weights, a vector
in its left kernel is a pinned infinitesimal planar flex.
Every triangle outside the removed star is rigid, with the same
motion on triangles joined across edges. They propagate from
the pinned outer boundary. Indeed the link polygon meets the
boundary in at most one vertex or one edge, since two exterior
neighbors of $r$ force their triangle with $r$ to be a face.
All three corners on the link would force size one. The
complementary triangles are thus edge-connected to outer edges,
and every remaining interior vertex lies on such a triangle.
This proves full force rank and hence full position rank for
$Y_i^0$. Varying the positive $b$ with fixed sum moves $Y_r$
in both directions by noncollinearity of the link. In particular
we may take analytic frames of the fixed-position kernels in
a neighborhood of zero.

On this kernel at zero the stripped pair form is just
$-dN_0 N_0^{-1}\wedge dN_0$. Fill the hole with zero-weight
diagonals in any triangulation. The fixed-position kernel of
the deleted graph embeds in that of the filling by zero extension
of weight variations. The block rank bound on the filling holds
at these weights by continuity from positive lengths. The force
rank stays full, the grounded and eliminated principal matrices
are nonsingular, and all face triples are generically noncollinear.
Consequently any wedge of $R_0+1$ entries of the stripped pair
form vanishes at zero. Expanding each analytic pair as its
constant term plus a multiple of $v$, a product of $\ell$ such
pairs has at least $\ell-R_0$ additional powers of $v$ if positive.
This proves $k\ge p-R_0$.

There are $3h-d_*$ nonroot weights at deletion. The two blocks of
force equations leave $h+2-d_*$ independent variations there.
The constant pair forms annihilate the common dilation, so they
use at most $h+1-d_*$ one-form directions in total. More precisely,
write each stripped pair entry as a sum of products of two entries
of $dN_0+E N_0+N_0 E$ against $N_0^{-1}$. Subtract any one-form
times $N_0$ from this differential on both sides. This does not
change a pair, by symmetry and antisymmetry of the wedge. Choose
the one-form at zero to remove the nonroot scale, for example
$d\log\sum_e\bar t_e$. Each of the $2\ell$ resulting factors
has a constant term in a common space of dimension at most
$h+1-d_*$. Thus the extra order is also at least
$2\ell-h-1+d_*$ if positive. This gives
$$
 k\ge p-\ell+\max(0,2\ell-h-1+d_*)\ge\lceil(d_*-3)/2\rceil .
$$
All these vanishings on generic charts hold identically by
continuity. This completes (2).

## Area insertions and the tetrahedral law

For nonnegative integer face powers $a_F$ set
$$
 W=\prod_F\Delta_F^{a_F},\qquad
 m_i=3+\sum_{F\ni i}a_F,\qquad
 \beta_j=h+\sum_{F\not\ni j}a_F
$$
for interior $i$ and exterior $j$. Thus $\sum m_i=\sum\beta_j$.
Use rows $Z_i+\mu H_iY_r$ for all vertices other than $r$,
and $Y_r$ at the mark. The determinant on each oriented face
is affine in $\mu$ by alternation. Its two coefficients are
nonnegative since the transformed area is positive for all
$\mu>0$ on generic data. Indeed the transformed positions are
these rows multiplied coordinatewise by $d$ and divided by
$\phi_i$, using $d_r$ instead at $r$. Alternatively use positive
orientation on the dense generic set for every rational $\mu>0$
and continuity. On a face containing $r$ the determinant is
constant. Multiplying these affine polynomials to the powers
$a_F$ and using (1) therefore gives
$$
 (W f)(t')=\sum_{\kappa}
     \frac{\prod_j d_j^{\beta_j}\,v^\kappa}
     {d_r^{m_r+\kappa}\prod_{i\ne r}(d\cdot Z_i+vH_i)^{m_i}}
                           f^W_\kappa(t).                      \tag{6}
$$
Here $\kappa=k+1/2$ plus a nonnegative integer at most
$\sum_{F\not\ni r}a_F$. In particular
$0<\kappa<\sum_{i\ne r}m_i$. Each new coefficient is absolutely
integrable by the same finite interpolation, and transforms by
its own multiplier by composition. This holds also for the
positive and negative parts separately since the multipliers
are positive.

Here is a consequence after all integrations. Use any nonzero
positive or negative part of one $f^W_\kappa$, made positive
and normalized to total mass one. Draw independent rate-one
gamma variables, independently of the sampled lengths. Use shape
$m_i$ for each nonroot entry and $m_r+\kappa$ for the root,
then divide by their sum to obtain shares $\lambda_i$. The
**four-coordinate vector**
$$
 \lambda_r (Y_r,0)+
                \sum_{i\ne r}\lambda_i(Z_i,H_i)
$$
has Dirichlet parameters $(\beta_0,\beta_1,\beta_2,\kappa)$,
that is, the law of normalized independent gammas of those
shapes. In fact before dividing by the sum, its Laplace transform
at $(d_0-1,d_1-1,d_2-1,v-1)$ equals the expectation of the
reciprocal denominator in (6). By change of variables this is
$1/(v^\kappa\prod_j d_j^{\beta_j})$, proving the law. The zero in $(Y_r,0)$ is essential because the root contributes
the power of $d_r$ in (6). On every singleton chain with no insertions the parameters
are $(h,h,h,(h-1)/2)$ on the **full** normalized mass by (2).

The component periods are recoverable from the original density
by short position tests involving $H$. For a formal variable $z$
put
$$
 P_j(H)=j!\,[z^j]\prod_{i\ne r}(1-zH_i)^{-m_i}.
$$
Set the corner scales to one and take $v=1-z$ in (6).
Integrating the component transform gives
$$
          \int W f P_j(H)=\sum_\kappa(\kappa)_j\int f^W_\kappa,
$$
where $(\kappa)_j$ is a rising product. Coefficient extraction
commutes with integration near zero since the shares are bounded.
The first $q$ tests recover $q$ distinct possible components by
Vandermonde inversion, since the rising products are monic of
successive degrees. For example on a bare singleton chain,
the normalized mean of $\sum_{i\ne r}H_i$ is $(h-1)/6$.

## Three simultaneous integrations

In the deleted graph use
$$
 \tau_i=\sqrt{(N_0)_{ii}},\quad
 c_{il}=\bar t_{il}/(\tau_i\tau_l),\qquad
 A_j=\sum_{i\ne r}\bar t_{ij}/\tau_i,\qquad
 x_{ij}=\bar t_{ij}/(\tau_i A_j)
$$
with $i,l$ nonroot interior, $j$ exterior and zero diagonal in
$c$. Each exterior vertex still has an interior neighbor by
3-connectivity. Set
$$
 B=\sum_{i\ne r} b_i/\tau_i + \sum_j b_j/A_j,\qquad
 y_i=b_i/(\tau_i B),\quad y_j=b_j/(A_j B).
$$
Only link vertices have nonzero $y$. The invariant data are
$c,x,y$. Use positive entries on their supports, require
$I-c$ positive definite and take the three columns of $x$
and all link shares $y$ in their respective open simplices.
The inverse uses $\tau=(I-c)^{-1}x A$ as in
[the two integrations](disk_law.md#removing-two-variables),
then recovers $b$ and (4). The four scales $A_j,B$ transform
by $d_j,v$ respectively, and all four have log speed $1/2$
under common edge dilation. Take representatives $A_j=B=1$.

For a simplex share list $x$ use $d\nu(x)$ for ordinary simplex
volume divided by the product of the nonzero shares. The
[log Jacobian](disk_law.md#removing-two-variables) of the
nonroot chart contributes $2^{h-1}/\det(I-c)$ to the measure.
The additional change from $b$ has triangular log Jacobian
one before converting to link shares. Put $s_j=Y_{rj}$ at
the representative. Choose the common section $d_r=1$,
and set $u_j=s_j d_j$ there. Contracting the log scales with
the radial field gives half the simplex log volume in $u$
times $d\log v$. It follows that the reduced measure is
$$
 \frac{2^{h-2}}{\det(I-c)}\,
 \sum_\kappa f^W_\kappa(t)\,\mathcal J_\kappa
 \prod_{i<l}d\log c_{il}\prod_j d\nu(x_{\cdot j})\,d\nu(y),
$$
where the product over pairs uses present interior edges, and
$$
 \begin{aligned}
 \ell_i(u)&=\sum_{j=0}^2 Z_{ij}u_j/s_j,\\
 \mathcal J_\kappa
 &=\left(\prod_j s_j^{-\beta_j}\right)
 \int_{u_j>0,\ \sum u_j=1}\prod_j u_j^{\beta_j-1}
  \int_0^\infty
  \frac{v^{\kappa-1}\,dv}
       {\prod_{i\ne r}(\ell_i(u)+vH_i)^{m_i}}\,du_0\,du_1 .
 \end{aligned}                                                \tag{7}
$$
All $H_i$ are strictly positive and each $\ell_i$ is uniformly
positive on the closed simplex for fixed invariant data. The
strict inequalities on $\kappa$ give convergence at both ends.
Thus all multipliers in (7) are positive.

### Finite evaluation of (7)

First take partial fractions in $v$ at the negative numbers
$-\ell_i/H_i$. A term with $(v+L)^{-b}$ uses
$$
       L^{\kappa-b}
       \frac{\Gamma(\kappa)\Gamma(b-\kappa)}{\Gamma(b)}.
$$
Use this identity first for $0<\Re\kappa<1$, then continue the
finite sum throughout the convergence strip. At the required
strict half-integers there are no gamma poles. Remove the factor
$\pi$. Every term is now a rational function times a square root
of **one** positive affine function. Its remaining denominators
factor into affine forms, because the partial fraction coefficients
use only pairwise differences and powers of the roots.

To avoid apparent singularities in these differences, multiply
each $\ell_i$ in (7) temporarily by $1+\mathrm i\epsilon i$,
where $\mathrm i$ is the imaginary unit, $i$ a distinct positive
integer index, and $\epsilon>0$. The deformed roots are distinct
throughout the real simplex. Use the branch continuous from the
positive real values. The deformed integral tends to (7) by
domination by the undeformed integrand in absolute value.

In each term take the real affine function under its square root
as one coordinate $z$, omitting its constant complex multiplier.
If constant, use any nonconstant affine coordinate instead.
Use another independent affine coordinate along the slice.
Between successive vertex values of $z$ the two slice limits are
affine in $z$. Partial fractions along this slice give a rational
function and rational multiples of logarithms of affine functions
of $z$. Their denominators still factor into affine forms by
the same difference rule. Combine identical roots before partial
fractions. At collisions restricted to isolated values of $z$
take common limits from either side, since the whole slice is
regular there.

Finally set $z=x^2$ in the nonconstant square-root case.
Only rational functions and logarithms of at most quadratic
polynomials remain. Factor over an algebraic extension. Reduce
polynomial parts and multiple poles by integration by parts.
A simple pole times a logarithm uses
$$
 \int\frac{\log(x-a)}{x-b}\,dx
  =\log(b-a)\log(x-b)
       -\operatorname{Li}_2\!\left(-\frac{x-b}{b-a}\right)
$$
for $a\ne b$ with consistent branches, and a squared logarithm
for $a=b$. Branches may be continued from a nonsingular interior
point, splitting intervals as needed. This proves the claimed
weight bound.

When limits in $z$ or $\epsilon$ are necessary, take the constant
term of the combined expression. This is a finite operation.
Algebraic quantities have convergent local series in fractional
powers. For the dilogarithms use
$-\log(1-x)\,dx/x$ to expand at finite regular arguments,
at zero, one or infinity, with the usual inversion formula at
infinity. Thus only finitely many expansion terms can contribute
to the constant, using the pole orders of the algebraic prefactors.
Continuation around a cut adds logarithms or constants of the
same weight. Negative powers and divergent logarithms cancel by
the proven existence of the limits. This procedure avoids any
claim of absolute integrability for separated partial fractions
at coinciding real roots.


### A positive control and the full modular test

As a control for the orbit integral use two interior points,
$Y_r=(1,1,1)/3$, $Y_i^0=(9,4,1)/14$ and $H_i=1/2$.
These occur at positive lengths. Take the deleted weights
with sum one given by $Y_i^0$, and marked spokes to $i,1,2$
of weights $1,5/14,8/14$ in chart (3). Use this representative
as the origin of the group action in (7). At $W=1$ we get
$$
 \begin{aligned}
 \mathcal J_{1/2}
 &=3^6\frac{3\pi\sqrt2}{8}\left(\frac{28}3\right)^{5/2}
 \int_{x,y>0,\ x+y<1}
     \frac{xy(1-x-y)}{(1+8x+3y)^{5/2}}\,dx\,dy
 =\frac{7693\sqrt{42}}{1875}\pi .
 \end{aligned}
$$
Indeed the $y$ integral is
$$
 \frac{x}{81}\left(
 \frac{928x^2+340x+28}{(8x+1)^{3/2}}-
 \frac{460x^2+628x+208}{(5x+4)^{3/2}}\right).
$$
Substituting the respective square roots gives $157/607500$
for the double integral.

The [program](root_scale.py) computes every polygon filling
and uses the complete [marked pairing](static.py) at the
same seed-23 weights, changing all edge weights afresh at each
scaled point. Let $Q$ be the pairing value on a kernel basis
$K$ of the two force blocks $B$, deleting the final edge column
on the section where that length is fixed. Multiply $Q$ by
$\det\binom K B/\det(KK^{\mathsf T})$ to account for the force
wedge. This follows by evaluating the full form on those rows
and using $KB^{\mathsf T}=0$. The remaining log density factor,
apart from constants independent of the scaling, is
$$
                  \frac{\prod_{e\ne e_{\rm last}} t_e}
                       {(\det L)^{5/2}} .
$$
Indeed the position blocks contribute two inverse determinants
and the marked calculation supplies the last square root.
Under the prescribed change $\det L$ gains
$d_r v\prod_{i\ne r}\phi_i^2$, by (4). Thus after division by the
common multiplier and $\sqrt\mu$ in (1), the test uses only
rational operations. The corrected pairing at $t'$ is multiplied by
$$
 \frac{d_r\prod_{ij\ne e_{\rm last}}(\phi_i\phi_j)}
      {(d_0d_1d_2)^h v^3\prod_{i\ne r}\phi_i^2}.
$$
Interpolate at $v=1,\ldots,h-1$ with unit corner scales.
Check another value at $v=h$ and the simultaneous change
$(d_0,d_1,d_2,v)=(2,3,5,7)$. Over the field of order 1,000,003
all required denominators are units. Every coefficient within
(2) is nonzero at these controls and each outside is zero.
The lower witnesses prove sharpness over the rationals because
only a common nonzero factor was suppressed. All modular matrix
sums use at most eighteen products of residues before reduction,
within signed 64-bit range.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B root_scale.py | cmp - root_scale.json
~~~
