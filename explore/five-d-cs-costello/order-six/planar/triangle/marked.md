# Marking a single bounded face

Here the [Gaussian primitive](static.md) uses a unit vector at a
chosen interior vertex, in place of the [simultaneous choice](join.md).
This gives the following exact fixed-corner version of the
[even recursion](README.md). It only involves disks for which all
separating triangles strictly enclose the mark.
An [independent dilation at the mark](root_scale.md) integrates a
third coordinate on each supported disk. At size six the 1,428
marks give 4,170 nonzero components. The [link integrations](link_star.md)
remove up to seven variables and include exact inner integrals
at 96 orbit representatives.

The [scale decomposition](marked_blocks.md) proves sharp support
and a strict sign for the 243 successive one-vertex chains.
[Fixed-side integrals](fixed_marked.md) give all area moments on
three of these disks. The [two-direction law](disk_law.md) applies
to every marked disk. The [four-vertex sign table](marked_four.md)
gives 39 strict signs and 16 changes of sign across the 55 marked
densities entering the recursion. Three of the changing densities yield
[positive integrated periods](terminal31.md) both with unit insertion
and with the sum of squared areas. A [second integration](../../../../../notes/reviews/2026-12-13-terminal31.md)
checks the last variable by a common Mellin parameter.
The [polynomial moment theorem](terminal_moments.md) gives every
insertion in the positions and harmonic coordinates on these
three placements. Both integrated signs are also positive for
[three further terminal stars](terminal_edge.md), the [central
terminal star](terminal_central.md), [all nine marks
inside an octahedron](inside_three.md) and [the sum over marks
of each elementary disk](elementary_four.md).
Thus all sixteen marks with sign-changing densities have strictly
positive integrated periods for both insertions. The outer-first counts for the two mixed block sizes in the
density table follow from the separator enumeration in the
terminal-star calculation.

For positive even $h$ put
$$
 D_h(V)=\sum_T\sum_{l=1}^h \sigma(T)
        \int \alpha^*_{h,e_l}\wedge\Theta_h\,V .
$$
The $e_l$ are the standard basis in the chosen order of the
interior vertices. Both exterior and interior data in the integral
are as in the recursion at the unit triangle, with exterior corners
fixed throughout integration. For positive even $n$ write
$$
 V_{n,h}=[z^{n-h}]\prod_{v} A(z\Delta_v),
 \qquad U_n=\sum_{0<h\le n,\ h\ {\rm even}}D_h(V_{n,h}).
$$
Here coefficients are taken separately for each disk.

**Theorem.** $U_n=n A_n$. In particular, using the same area sums
as in the recursion,
$$
\begin{aligned}
 2A_2&=D_2(1),\\
 4A_4&=D_4(1)+A_2D_2(S_2),\\
 6A_6&=D_6(1)+A_2 D_4(S_2)+A_4 D_2(S_4)+A_2^2D_2(S_{22}).
\end{aligned}
$$
The three-slot support at six interiors for $D_6(1)$ is the
[1,428 marked disks](static.json). The open coefficient in the
original convention is $k_6^{\rm top}=A_6-A_4/8+A_2/384-1/46080$.

## Moving a corner

Allow the same variation of the second exterior corner as for $T_h$.
For a disk and mark let $\omega=V_{n,h}\alpha^*_{h,e_l}\wedge\Theta_h$
on the extended space with parameter $\lambda$, differentiated at
$\lambda=1$. The integrated derivative of the fixed-endpoint value
is $n$ times that value by scaling. Write
$\omega=\omega_0+d\lambda\wedge\eta$. The $d\lambda$ coefficient
of $d\omega$ is $\partial_\lambda\omega_0-d_t\eta$. By the
[primitive identity](static.md#smoothness-and-signs) the integrated
derivative summed over all marked disks is therefore
$$
 nU_n=\sum_h hT_h(V_{n,h})+\sum_h D_h(\partial_\lambda^{\rm ext} V_{n,h})
          +\sum_{T,l}\sigma(T)\int_{\partial}\eta .            \tag{1}
$$
All terms restrict to the same total order $n$. The explicit
derivative in the middle sum varies the exterior positions only.
Every differential of an interior position is already in $\Theta_h$.
The first term has multiplicity $h$ from the possible marks.

## Boundary terms

For applying the four-slot equation, include **all** triangular
ribbon disks as in the [transgression proof](README.md#external-variation-and-the-three-contact-term).
A nonsimple disk adds zero to the fixed integrals on either side.
A dual loop, an interior edge between two exterior points or a
repeated edge gives a direction independent of radial scaling
annihilating $dY,dM$. For the primitive use the Gaussian regression
in [the support argument](static.md#exact-support-through-six-interiors),
so only $M,dM$ matter. This direction kills the full degree in the
resistances, including after the first exterior variation wherever
that degree is required. On the **extended** space an individual
boundary term of a nonsimple disk can still matter. We keep those
terms until summation. The sector smoothness argument applies to
the full class.

On a connected shrinking ribbon component with $r$ cycles and $k$
slots leading outside, its inner shape has dimension $3r+k-4$.
The adapted rows of the cycle matrix belonging to the component
enclose sums of bounded faces of the whole disk. If the mark
belongs to one of these inner regions, the limiting line is there,
and otherwise it belongs to the quotient. In the latter case it
is exactly the same mark in the quotient. Thus the two possible
metric factors, in order, are
$$
 \alpha^*_{r,e_l}\wedge\pi^{-(h-r)/2}\rho_{h-r},
 \qquad
 \pi^{-r/2}\rho_r\wedge\alpha^*_{h-r,e_l} .
$$
Here the mark index is transported to the corresponding disk.
All surviving ranks are even, since the block without the primitive
has a full Gaussian wedge. A tree has rank zero and carries no mark.
If other propagators subdivide a bounded inner face, use the
coincident-position argument of the recursion first. In fact the
quotient equations then force all points in a bounded subdivision
to agree, or a bridge has absent length. Two coincident interior
rows kill the wedge, including its exterior variation. Thus only
fillings with the slots on one boundary contribute. For disconnected
shrinking sets this conclusion holds also for nested edge components.
In a bounded face of one shrinking component replace all region
positions there by the same bounded position as a competitor for the
Dirichlet energy. Edges meeting the outside of that face belong to
the shrinking component and the new cost there is $O(\varepsilon)$.
Thus every edge of fixed positive size in that face has vanishing
position difference in the limit. If it separates distinct regions,
their rows coincide on the face. Otherwise it is a dual loop and
its original resistance direction never enters the metric or
positions. If these omitted edges are all bridges, take a
bridge on a connecting path to the nested component. Cutting it
off isolates a connected trivalent piece with one slot and no original
exterior wave. Its incoming flow and hence all its currents vanish
at every scale by the voltage equations. It contains at least one
cycle by trivalence, again forcing coincident positions. This disposes of nested components before
choosing the limiting line. In the remaining case at most one
inner component carries the mark. The other
components have full Euler factors and the relative scales are
unused. This excludes disconnected faces in (1).

A shape has at most $2r$ inner position differentials. The metric
supplies at most $r-1$ degrees when the mark is inside and $r$
when outside. Thus $k\le3$ or $k\le4$, respectively. As in the
four-slot proof, $k=1$ forces zero inner currents and $k=2$ allows
at most $r$ inner position differentials. The latter leaves only
$r=2$ with outside mark. Two crossing propagators then have an
unused resistance difference. If one crossing is an exterior side
the other is a bridge. Its length is unused modulo scale since the
quotient contains a marked face and so has additional edges. Tree
components with edges require $k\ge4$.

Use inner edges first. The scale sign on $\int_\partial\eta$ is
$(-1)^{3r+k-2}$, from the outward normal at small scale zero.
The incidence and slot signs factor as in the even recursion, with
no permutation signs from moving complete pairs of position
blocks. The following three cases remain.

1. For $k=4$ the mark is outside and the inner form is saturated
   in its shape variables. Holding the marked quotient and its
   exterior flows fixed, the sum over fillings is the original
   four-point equation. In taking each coefficient, the quotient
   has positive loop order, and all orders of the inside vertex
   factors needed in that equation are included. This also covers
   $r=0$, the two four-slot trees. The sum vanishes.
2. For $k=3$ with the mark outside, the inner Euler and position
   form needs one extra differential. The full quotient position
   wedge eliminates each extra differential of a quotient
   interior point, prior to contraction in $\lambda$. The inner
   factor therefore acts on the **original exterior** variations
   of the quotient triangle, exactly as in the triangle one-form
   calculation. The face sign is minus. At inner total order $a$
   this supplies $-\partial_\lambda^{\rm ext}(A_a\Delta^a)$
   because the even recursion identifies the contracted inner
   one-form with $d(A_a\Delta^a)$. Summing cancels the second
   term of (1).
3. For $k=3$ with the mark inside, $\alpha^*_{r,e_l}\wedge\Theta_r$
   saturates the $3r-1$ shape dimensions. Consequently the
   exterior contraction acts on the quotient. Moving it through
   the odd inner degree gives another minus, so the total sign
   is **plus**. The uncontracted inner factor with all its
   weights at total order $a$ is $U_a\Delta^a$ by affine
   covariance. The quotient is the ordinary moving triangle.
   Its loop order is positive, since a proper scale face leaves
   propagators in the quotient and a three-slot tree has none.

A fixed oriented start at each selected quotient vertex identifies
the insertion uniquely. There is no cyclic factor. These arguments
are applied on open scale faces, sufficient by smoothness on each
closed sector cube. They are polynomial in the exterior corners, so
they extend also through degenerate quotient triangles.

## Differentiating the recursion

The surviving last term of (1) is now
$$
 \sum_h T_h\left([z^{n-h}]
 \sum_v\left(\sum_{a>0\ {\rm even}}U_a(z\Delta_v)^a\right)
                \prod_{w\ne v} A(z\Delta_w)\right).
$$
Only $a<n$ occurs. By induction $U_a=a A_a$ at all those orders.
Thus the expression inside $T_h$ is $(n-h)V_{n,h}$. Adding the
first term of (1) gives $nU_n=n\sum_h T_h(V_{n,h})=n^2 A_n$,
including the initial case $n=2$. This proves the formula.

## Two-interior sign check

Number the outer interior vertex first, the inserted one second.
The mark must be the second vertex. By cyclic symmetry use the
insertion into $BCu$ of the [two-interior chart](low.md#two-interior-vertices).
Write $a=\tau+\kappa^2$. Then $M_{11}=a$, $M_{12}=-\kappa$,
$M_{22}=1$. Conditioning on $W_1=0$ leaves $W_2$ of variance
$\tau/a$ and derivative covariance
$\mathbb E[dW_1\,W_2\mid W_1=0]=(-d\kappa+\kappa\,da/a)/2$.
Moving the second Gaussian row to the front costs a minus.
Using the first absolute Gaussian moment in (1) of the
[static proof](static.md) gives
$$
 \alpha^*_{2,e_2}=\frac{d\kappa-\kappa\,da/a}{\pi\sqrt\tau}.
$$
The position wedge is
$(1-\kappa)(1-x-y)d\kappa\wedge dx\wedge dt\wedge dy$.
The projective orientation and the ribbon sign are both negative.
Hence each surviving density is strictly negative on the positive
chart and
$$
 |D_2(V)|\le -D_2(1)\sup|V|=\frac1{20}\sup|V|
$$
for symmetric weights.


## Every symmetric polynomial moment at two interiors

The preceding density also integrates directly. In the chart
of the sign check the five areas in some order are
$x,y,\kappa z,(1-\kappa)tz,(1-\kappa)(1-t)z$, with $z=1-x-y$.
All three marked disks give the same integral by cyclic symmetry.
The integral over $\tau$ of $\kappa/((\tau+\kappa^2)\sqrt\tau)$
from $\kappa(1-\kappa)/\min(x/t,y/(1-t))$ to infinity is
$$
 2\arctan\sqrt{\frac{\kappa}{1-\kappa}\min(x/t,y/(1-t))}.
$$
Express the arctangent as the integral of
$\sqrt{\kappa(1-\kappa)}/(1-\kappa+\kappa s^2)$ from $s=0$
to the square root of the minimum. Put $r=1-s^2$ and
$x=s^2 t+rX,\ y=s^2(1-t)+rY,\ Z=1-X-Y$. This gives
$$
 D_2(V)=-\frac6\pi
 \int_{[0,1]^3}\int_{X,Y>0,\ X+Y<1}
 \frac{\kappa^{1/2}(1-\kappa)^{3/2}r^3 Z V}
      {1-\kappa r}\,dX\,dY\,ds\,dt\,d\kappa .
$$

For integers $a,b\ge0$ put
$$
 P_{a,b}= \frac{r^{a+b}}{\pi}
 \int_0^1\frac{u^{a-1/2}(1-u)^{b-1/2}}{1-ru}\,du,
 \qquad B_{a,b}=\frac{\Gamma(a+1/2)\Gamma(b+1/2)}
                         {\pi\Gamma(a+b+1)} .
$$
The substitution $u=v^2/(1+v^2)$ gives $P_{0,0}=1/s$.
Removing one power at a time gives
$$
 P_{a,b}=P_{a-1,b}-B_{a-1,b}r^{a+b-1}\quad(a>0),\qquad
 P_{0,b}=-s^2P_{0,b-1}+B_{0,b-1}r^{b-1}\quad(b>0).
$$
Thus $P_{0,1}=1-s$, and $P_{a,b}$ is polynomial for $b\ge1$.
A monomial using the last three areas to powers $c,d,e$ contributes
$r^{c+d+e}$ and uses $P_{c+1,d+e+2}$. The remaining integral
is polynomial in the unit variables and simplex coordinates.
The [arithmetic](marked.py) therefore gives all symmetric polynomial
moments over $\mathbb Q$. In particular [the values](marked.json) are
$$
 (D_2(1),D_2(S_2),D_2(S_4),D_2(S_{22}))
 =\left(-\frac1{20},-\frac{29}{1680},-\frac{733}{180180},-\frac7{5850}\right).
$$

~~~sh
python3 -B marked.py | cmp - marked.json
~~~
