# Eliminating all exterior columns by factorial moments

Consider a directed [triangle disk](../planar/triangle/README.md#disk-formula)
with $h>0$ even interior vertices, $e$ interior edges and
$3h-e$ spokes from interior to exterior vertices. Write $q=h+3/2$.
Remove the constant normalization, so the original integral is
$$
                   \int \frac{P(t)}{U(t)^q}\,d\Omega(t).
$$
Here $U$ is the grounded determinant. In particular at $h=6$ we
use [the signed integer numerator](lift64.md#bounding-the-interpolation-space),
so the integral displayed is $8\pi^3 T$. Throughout, $d\Omega$
means ordinary positive volume after any one coordinate is fixed
at one, applied to a density of degree minus the number of
coordinates. Equivalently this is contraction of volume by the
common radial vector with positive sign.

There is a formula with **one ground edge per interior vertex**,
including the vertices with no original spokes. The variables
are positive $r_i$ on these edges and $H_{ik}$ on the original
interior edges. Use the grounded matrix
$$
     D_{ii}=r_i+\sum_k H_{ik},\qquad D_{ik}=-H_{ik}\quad(i\ne k)
$$
with zero on absent edges. The resulting formula is
$$
 \boxed{\displaystyle
 \int \frac{P(t)}{U(t)^q}\,d\Omega(t)=
 \frac1{2^h}\int
 \frac{\prod_i r_i^2}{(\det D)^q}\,\mathcal F(D)\,d\Omega(r,H).}       \tag{1}
$$
The only operation on the spoke variables in $\mathcal F$ is
to replace each monomial by the product of its exponent factorials.
There are $h+e-1$ free positive variables on the right, and no
residual restrictions on them.

## An integer lift with no determinant denominator

Use $s_i$ for the number of spokes at interior vertex $i$,
$n_i$ for its number of interior neighbours and $b_j$ for the
number of spokes at exterior vertex $j$. Put
$$
 p_i=2h-s_i-n_i,\qquad N=h(h-3/2),\qquad
 \beta_j=h-b_j+\mathbf1_{j=A}-\mathbf1_{j=B}
$$
for the directed motion $A$ away from $B$. Below, $B$ in
matrix products denotes instead the rectangular array of spoke
variables with one row per interior vertex and one column per
corner. Only entries at existing spokes are variables.

Let $M$ be symmetric with independent diagonal entries,
off-diagonals $-c_{ik}$ on the interior edges and zero elsewhere.
Set $v=M^{-1}B\mathbf1$ and $V=\operatorname{diag}(v)$. Define
$$
 \widehat P(M,B)=
 \frac{P(VB,(v_i v_k c_{ik})_{ik})}{\prod_i v_i^{p_i}},\qquad
 \mathcal F(M)=\sum_\lambda [B^\lambda]\widehat P(M,B)
                                     \prod_{ij}\lambda_{ij}!.       \tag{2}
$$
The independent diagonal variables and the $c$'s have degree
$N-e$ together in $\widehat P$, and the columns of $B$ have
degrees $\beta_j$. In particular a negative column degree forces
vanishing. Both polynomials in (2) have integer coefficients.

Here are details of polynomiality. The original numerator is
an integer polynomial of degree $N$ by
[the pole bound for even size](poles.md#a-local-bound-valid-at-every-even-loop-number).
Indeed the two position blocks supply a determinant divisor
$U^2$, and $U^{h-1}$ clears the remaining inverse entries.
In the convention here constant denominators of the curvature
pairings are taken outside. The determinant and section factors
are primitive over the integers. The degrees follow from
projective homogeneity. At independent positive diagonal $R$,
$$
        \widehat P(RMR,RB)=\prod_i R_{ii}^{p_i}\widehat P(M,B).
                                                                    \tag{3}
$$
Scaling the spoke columns by independent positive multipliers
rescales the normalized physical network by their harmonic
extensions. Indeed those extensions are the new $v_i$ divided
by the old $v_i$. The
[projective covariance](../planar/triangle/disk_marginal.md#projective-covariance)
therefore gives the weights $\beta_j$ as a rational identity.
Here the factor $U^q$ gives interior weight $2h+3$, the density
contributes $-3$ there and the ordinary length Jacobian removes
$s_i+n_i$. The sum of the $\beta_j$ is $e$. Combining this
with (3) gives the two degrees in (2).

**Interior degree.** In $P$ the total degree in interior lengths
is at most $N-e$. Scale these lengths by $L$ going to infinity,
fixing all positive spokes. The interior graph is connected.
For example a path of adjacent faces can be traversed via their
shared chords, each with an interior endpoint, and interior
vertices of a common face are adjacent. Hence $U$ has degree
$h-1$ in $L$. In the block decomposition into the constant
direction and its complement, the inverse grounded matrix
is bounded and every pairing with an interior incidence costs
a factor $O(1/L)$. An ordinary force column on such an edge
costs the same, since the fixed spoke data give the forcing.
The inserted force column is fixed.

Omit one interior edge differential for the section. The
factor $U^{h-1}/t_{\rm section}$ grows at most as
$L^{(h-1)^2-1}$. In every nonzero curvature term **at most
$h-1$** of its $h$ incidence columns are interior, since
they have zero sum and the incidence determinant is required
to be nonzero. Thus among the $e-1$ remaining interior
differentials, at most $h/2-1$ pairs can save one factor
of $1/L$ by occurring together. At least $e-h/2$ powers
are lost, giving $(h-1)^2-1-e+h/2=N-e$. This proves the
degree assertion on an open set, hence identically.

**Remaining denominators.** Write $w=(\operatorname{adj}M)B\mathbf1$.
A monomial of $P$ with $k$ interior lengths introduces a
possible determinant denominator of exponent
$$
           N+k-\sum_i p_i=k+e-N\le0.
$$
Thus only powers of the $w_i$ can still occur below the line.
Each $w_i$ is primitive as a linear form in the spoke variables.
To see this, let $S$ be the set of interior vertices carrying
spokes. A common nonconstant factor of the cofactors in row
$i$ at columns $S$ cannot be $\det M$. This determinant is
irreducible by the independent diagonal and connectedness
argument of [the marked calculation](../planar/triangle/marked_four.md#a-polynomial-for-each-mark),
and the cofactors have lower degree.

Away from its zero set consider $x=M^{-1}e_i$ with
$x|_S=0$. For each possible nonempty support $J$ of $x$,
the equations on $J$ determine the $|J|$ diagonal entries
there, with the $|J|$ nonzero components of $x$ free. Every
neighbour of $J$ outside $J$ then gives one more independent
constraint on the edge entries to $J$, since distinct such
neighbours use disjoint sets of these entries. These constraints
remain independent before solving for the diagonals. There
are at least three neighbours. Indeed $J$ has no spoke and
the triangulation including the three outside edges is
three-connected. One can delete any two vertices in succession
without disconnecting it by rerouting paths around the first
on its link cycle and around the second on its link cycle
with at most one vertex missing. This applies over the complex
parameter space as well, since the support count only uses
the graph. The exceptional matrices therefore have codimension
at least three and cannot contain a hypersurface. This excludes
every common nonconstant factor. There is no common integer
factor either, by the cofactor monomial of a shortest path
to a vertex in $S$ with diagonal entries on the complement,
of coefficient one up to sign.

It follows that each $w_i$ is irreducible, linear in the
spokes and inhomogeneous in the separate spoke columns,
since every corner has a spoke and the connected inverse
has positive entries at physical parameters. But the reduced
denominator must be homogeneous in each column by its
scaling law, and so must every factor, by comparing largest
and smallest degrees. Thus no such factor remains. This
also proves integer polynomiality by Gauss's lemma.

## Integrating the spoke columns

Use [unit diagonal coordinates](../planar/triangle/disk_law.md#removing-two-variables).
In these coordinates $M$ has diagonal one, $c$ and $B$ are
positive on their supports, and the sole additional condition
is positive definiteness of $M$. The original lengths are
$VB$ and $v_i v_k c_{ik}$. The absolute logarithmic Jacobian
from original to normalized lengths is $2^{-h}\det M$.
A common dilation of the original lengths by $a$ dilates
$B$ by $\sqrt a$ and fixes $c$. Thus for ordinary volume
modulo this dilation the inverse Jacobian is
$$
             2^{h-1}(\det M)^{-1}\prod_i v_i^{s_i+n_i}.
$$
Indeed the product of all lengths contributes the monomial,
and contraction in the original log dilation direction gives
half the normalized log dilation. Since $U=(\det M)\prod v_i^2$,
the original integral becomes
$$
 2^{h-1}\int
     \frac{\widehat P(M,B)}{(\det M)^{q+1}}
                  \prod_i v_i^{-3}\ d\Omega(B)\,dc .             \tag{4}
$$
Here $dc$ integrates all interior variables without a scale
restriction. The integrand has the required degree in $B$
since $\sum\beta_j=e$ and there are $3h-e$ spoke entries.

Introduce independent positive $y_i$ by
$$
             v_i^{-3}=\frac12\int_0^\infty y_i^2 e^{-v_i y_i}\,dy_i.
$$
In the resulting integral move the radial section from $B$
to $y$, using $(B,y)\mapsto (a B,a^{-1}y)$. To check the
change, the product with the full volume is invariant and
the log dilation has component $1$ or $-1$ in either fixed
log coordinate. Thus no scale factor occurs. All exchanges
are justified by the [absolute integral](../planar/triangle/disk_marginal.md#full-length-convention-and-convergence)
applied first with $|\widehat P|$ and the same positive
Laplace integrals.

Now put $g=M^{-1}y$ and $G=\operatorname{diag}(g)$. The
exponent $-v^t y$ is $-g^t B\mathbf1$. Integrate over all
spoke entries at fixed $M,y$, substituting $B=G^{-1}Z$.
These integrals are over independent positive half-lines since
$g>0$. By (3) and ordinary exponential moments,
$$
 \int \widehat P(M,B)e^{-g^t B\mathbf1}\,dB
    =\prod_i g_i^{-s_i-p_i}\ \mathcal F(GMG).
$$
Termwise evaluation is at fixed $M,y$ and uses only finitely
many gamma integrals there.

Finally $d\Omega(y)=(\det M)d\Omega(g)$ and the matrix
$D=GMG$ has $r_i=g_i y_i$, $H_{ik}=g_i g_k c_{ik}$.
The inverse map from independent positive $r,H$ is
$g_i=\sqrt{D_{ii}}$, $M=G^{-1}DG^{-1}$. This gives a
positive definite $M$ and $y=G^{-1}r>0$ as required.
The full Jacobian to the diagonal and off-diagonal variables
of $D$ is $2^h\prod_i g_i^{1+n_i}$, unchanged on replacing
its diagonal by the row sums. Contraction by the common log
dilation of $g$ gives twice the log dilation of $r,H$, so
$$
          d\Omega(g)\,dc=2^{1-h}\prod_i g_i^{-1-n_i}
                                     \,d\Omega(r,H).
$$
Combining these equations with (4) gives the factor
$2^{h-1}2^{-h}2^{1-h}=2^{-h}$. The net power of each $g_i$ is
$2q-2-s_i-p_i-1-n_i=0$. This proves (1).

In particular every monomial in the **collected** polynomial
$\prod_i r_i^2\mathcal F(D)$ in $r,H$ is individually integrable
against $(\det D)^{-q}d\Omega$. Indeed the full integral is
absolutely convergent even after replacing $\mathcal F$ by
its absolute value, by the argument above. Independently dilate
all the unfixed variables by factors in $(1,2)$. The determinant
is a sum of positive tree monomials, so its ratio stays bounded
above and below. Interpolation in the dilation parameters
isolates each monomial, with homogeneity recovering the fixed
exponent.

The [electrical elimination theorem](riesz_mesh.md) gives a
terminating choice of upper bounds and a simultaneous determinant
lower bound for each of these integrals.

The [32 complete factorial polynomials](atlas.md) apply (1)
to all remaining candidate positive contributions without cuts.

## Two checks

At $h=2$ take the [disk with the last vertex inside the opposite face](../planar/triangle/low.md#two-interior-vertices)
for corner 1 moving away from 0. Write $u,v$ for the first
and second inserted vertices. In the convention $2\pi T$
the numerator is $-t_{1v}$. Indeed in the cited coordinates
the single motion gives a further factor $t$ on the dilation
density, while the section Jacobian is $\tau^2(1-\kappa)$,
so the numerator is $-t(1-\kappa)$. Its lift is $-B_{v1}$,
hence $\mathcal F=-1$. Taking $r_u=1$, $r_v=r$, $H_{uv}=w$
in (1) gives
$$
 T=-\frac{1}{8\pi}\int_0^\infty\!\int_0^\infty
          \frac{r^2\,dw\,dr}{(r+(1+r)w)^{7/2}}
   =-\frac{1}{20\pi}\int_0^\infty\frac{dr}{\sqrt r(1+r)}
   =-\frac1{20}.
$$

At $h=6$ the [script](factorial.py) evaluates $\mathcal F$
at $r_i=H_{ik}=1$ on all 97 supported disks. For a spoke
column of size $s$ and degree $D$ put $l=\lfloor D/2\rfloor$.
It uses all nodes $(1+2a_i)_i$ with nonnegative integer
$a_i$ of sum $k\le l$, with weights
$$
        \frac{(-1)^{l-k}(s+2k)^{2l+1-D}(s+D-1)!}
                          {4^l(l-k)!(s+l+k)!}.
$$
For each occurring $s,D$ the code checks every monomial
of total degree $D$ against its factorial product. Hence no
general cubature identity is needed. Taking the product
of the column rules gives 10291 exact calls to the
[original determinant](../planar/triangle/moving_sign.py).
To use integer lengths put $w=(\operatorname{adj} D)B\mathbf1$,
$u=\det D$ and evaluate $P$ at spokes $u w_i B_{ij}$ and
interior lengths $w_i w_k H_{ik}$. The divisor in (2)
is then $u^e\prod_i w_i^{p_i}$ since $2N-\sum p_i=e$.

All 74 [fixed signs](signs.md) are reproduced. Among the other
23 disks at this unit setting only disk 1095 is positive,
with $\mathcal F=23762060680$. The [receipt](factorial.json)
gives all 97 integers. These are values after the exterior
integration. They do not determine the full period signs on
their own.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B factorial.py | cmp - factorial.json
~~~
