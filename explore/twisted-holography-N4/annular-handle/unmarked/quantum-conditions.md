# Which comparison fails, and what extra data restore the product?

A quantum correspondence has a necessary choice of domain and
direction. We state the precise consequence of the
[quantum class test](quantum-class.md) for a comparison via
single-point fields. We then give an explicit two-position
formula at every rank for the missing family. Its measure is
forced by the first Ward contact in a specified channel.

## A test using only two calibrated classes

Suppose that a map **from bulk observables to boundary classes**
has the following properties.

1. Each class in its image has some boundary representative
   computable from the values of a common assignment of D3
   configurations to single-point fields. The assignment has
   the covariance, domain and bounded tangent weight properties
   in [the test](quantum-class.md). Different classes may use
   different such assignments with a common weight bound.
2. The image contains
   $[\operatorname{Tr}((\gamma^1)^2)/2]$ and
   $[\operatorname{Tr}(\beta_1\gamma^2)]$. It is stable under
   the first holomorphic tangent derivative.
3. The image is closed under multiplication in the quantum
   boundary ring.

These requirements are inconsistent at every $N\ge2$ for
$g\ne0$. Indeed take any even $D>w$. Apply the derivative $D$
times to the second class and multiply by the first. Division
by $D!$ gives (1) of the linked test for $r=1,s=0$.
Equation (7) there excludes every representative of this
class computed from the assigned fields. In particular a
multiplicative comparison only **up to chain homotopy** still
fails if it satisfies the other two conditions. The contradiction
already uses closure of the image. No claim of full surjectivity
is needed.

Here is how these conditions relate to physical prescriptions.

* The [angular measurement](bulk-gravitons.md#reading-the-d3-coefficients)
  supplies both calibrations and their tangent jets on the
  prescribed character. The scalar and partner coefficients
  require independent choices of polarizations. A theorem
  about multiplying evaluations at **common** parameters
  therefore does not supply condition 3. In particular one
  cannot deduce it from the common-parameter determinant law.
* If D3 dependence enters a calculation only through the assigned
  fields, equality of these fields implies equality after arbitrary
  prescribed processing of their values. This includes integration,
  nonlinearities, products of fields at distinct positions, and
  formal loop coefficients. It also includes a fixed regularization
  or extension of kernels acting on those values. If a counterterm
  requires the D3 variables independently, this reasoning no
  longer applies. Jointly assigned several-point functions cannot
  be replaced by products of single-point fields without proof.
* On the punctured fivefold with simultaneous pullback by
  $(x,y)\mapsto(sx,s^{-1}y)$, the two tangent vector generators
  have opposite unit weights. The same holds for the tangent
  barred differentials. An exterior monomial uses any generator
  at most once. The normal variables, the descendant parameter,
  the volume and the prescribed tangent bivector flux are
  invariant. Thus $w=2$ covers the full polyvector and form
  space, including arbitrary descendant levels. Derivatives of
  an already assigned field preserve equality of the two fields
  in the test. A family of **independently assigned** derivatives
  with unbounded tangent tensor labels is outside this bound.
* The argument needs genuine evaluation on polynomial tangent
  profiles over finite exterior algebras, including the shift by
  $\epsilon C^2$. Linear substitutions of the odd constants
  must commute with the assignment. These properties hold for
  the formal character and for coefficientwise constructions
  from it. They must be checked on any other dictionary.
  A construction defined only on solutions of the classical
  equations, or only on a restricted space with no such
  polynomial tests, need not have these properties. No decay
  or smoothness condition on the assignment was used to infer
  them.
* The same conclusion holds for the [physical relative complex](../../NOTE.md#4-loop-orders-drv).
  This consists of color-invariant jet polynomials independent
  of the undifferentiated ghost. Its inclusion in the absolute
  complex is a chain map. At order zero the undifferentiated
  ghost acts by simultaneous conjugation, and every positive
  fan has differentiated endpoints. Formula (2) below shows
  directly that the tested marked products belong to this
  relative complex. Independence modulo all absolute boundaries
  implies independence modulo relative boundaries. If a field
  assignment is defined on profiles modulo constant ghost shifts,
  compose it with the map sending each full profile to its
  equivalence class. This map respects simultaneous translations,
  rotations, color and linear substitutions. One evaluates the
  shifted profiles of the test by first taking the classical
  shift on full profiles, then passing to their classes. This
  does not require the shift itself to descend on profile space.
* The conclusion does not test an abstract isomorphism of
  cohomology groups. In particular, a map going **from boundary
  cochains to bulk cochains** and commuting with the differentials
  does not by itself give a reverse evaluation satisfying 1.
  The [charged annulus](../ward.md) keeps free color labels and
  differentiated D3 insertions before tracing, which need not
  factor through the assigned fields.

Thus the conclusion is conditional on exactly how the interacting
map is built. Neither the existence of a source-free assignment
for the normalized handle nor the value of an unconstrained
punctured-bulk graph follows from these conditions.

## A scalar depending on two independent tangent positions

We now permit a color-invariant scalar attached to **two**
independent tangent positions, with dependence on the D3
configuration along their connecting segment. In this enlarged
class the complete family used in the obstruction has an explicit
realization. It works as well for the invariant and covariant
polynomials in the [independent calculation](../../../../notes/reviews/2026-12-13-quantum-class.md).

Let $f$ be a conjugation-invariant polynomial in one matrix, and
$G$ an equivariant polynomial with matrix values. Define the
gradient by $\delta f=\operatorname{Tr}(\delta\gamma^1 X)$
at $\gamma^1$, and put $Y=G(\gamma^2)$. Any central ambiguity of
$X$ drops out. The product of interest has classical term
$$
             f(\gamma^1(a))\operatorname{Tr}(\beta_1(b)Y(b)).
$$
Here $a,b$ are formal displacements in the two tangent directions.
Both factors are quantum cycles. Invariance and equivariance
cancel the gauge rotations. The additional partner variation
vanishes by $[Y,\gamma^2]=0$, first on matrices with simple
spectrum and then identically. Two hits on the first factor
repeat odd coordinates, and both possible hit types on the
second require $\theta_1$. Thus every positive fan vanishes on
each separate factor.

Write $\partial_{\dot a}=\partial_{+\dot a}$ in physical
derivative units, and $\partial^{\dot a}=\partial_+{}^{\dot a}$.
Use $\tau=1/2$. For two positions $z,b$ take the invariant scalar
$$
 K(z,b)=\int_0^1
  \operatorname{Tr}\!\left(
   (\partial_{\dot a}c)(b+u(z-b))\,
   [(\partial^{\dot a}X)(z),Y(b)]
                     \right)\,du.                              \tag{1}
$$
All derivatives act before substitution. The exact marked
representative is
$$
 \boxed{\displaystyle
 f(\gamma^1(a))\operatorname{Tr}(\beta_1(b)Y(b))
     -\hbar\,\frac{\mathrm i g\tau}{32\pi^2}
              \int_0^1 w\,K(b+w(a-b),b)\,dw .}                 \tag{2}
$$
Both integrals mean polynomial moments at each Taylor order.
The assigned scalar (1) has intrinsic tangent weight zero,
is natural under substitutions and respects simultaneous
translations and rotations. Its relative position retains data
of unbounded tangent order. It cannot be obtained for this
purpose by multiplying the old fields at two positions.
In terms of the number of independent tangent arguments in
unrestricted assignments with bounded fiber weights, one
fails and two suffice on this family. This is **not** a claim
of locality at just the endpoints. Formula (1) uses the
interior of the segment.

For the normalization compare the [marked triangle](../../../../sources/LLC_main.tex#L3075).
Put $x_v=b+v(a-b)$ and indicate evaluation there by subscripts
$v$. The integration variables are $v=r_1,w=1-r_2$, giving
$0<v<w<1$, with differentiated ghost at $x_v$, surviving first
trace at $x_w$ and second trace at $b$. The two hits supply
$-\theta_2\theta_3$ and $-\theta_1$. Moving the ghost through
the top odd monomial gives another minus. Together with
$\mathrm i(\mathrm i g)$ this gives $+g$. The commutator
convention $[t_A,t_B]=\mathrm i C_{ABD}t_D$ gives
$$
 \sum_{A,B,D} c^D C_{DAB}
    \operatorname{Tr}(t_A X)\operatorname{Tr}(t_B Y)
                =-\mathrm i\tau\operatorname{Tr}(c[X,Y]).
$$
Substituting $v=uw$ proves (2). Higher product graphs would
give $1-j$ occurrences of the third normal label at order $j$,
so there are no further terms.

## Direct Ward derivation

One can recover the same correction from the displaced first
contact. This gives an independent check of both the order
of the points and the normalization. Set $Y=Y(b)$ throughout
this computation, and denote the first correction in (2) by
$Z$, omitting $\hbar$. The [first contact](../ward.md) gives
the following $Q_1$ on the ordinary product:
$$
  \frac{g^2\tau}{32\pi^2}\int_{0<v<w<1}
       \operatorname{Tr}\left(
       (\partial_{\dot a}c)_v
        [[(\partial^{\dot a}c)_w,X_1],Y]\right)\,dv\,dw .       \tag{3}
$$
Indeed for the path starting at the second insertion the two
adjoint actions are $[Y,[X_1,\cdot]]$. The two path directions
give the same integral after reversing endpoints. This removes
the factor $1/2$ in the fan. The signs are the same as in
the [class measurement](quantum-class.md#evaluation-on-the-marked-classes).

Divide the classical differential by $\mathrm i g$. It acts
on $c,X,Y$ by $c^2,[c,X],[c,Y]$ respectively. Write
$$
     F(A,B,H)=\operatorname{Tr}(A[[B,H],Y]).
$$
In particular $F(A,B,H)=\operatorname{Tr}(B[H,[A,Y]])$
for odd $A,B$ and even $H,Y$, by graded cyclicity.
For the integrand of $Z$ the divided differential gives
$$
 \begin{aligned}
 &-F((\partial_{\dot a}c)_v,(\partial^{\dot a}c)_w,X_w)\\
 &+ F((\partial_{\dot a}c)_v,c_v-c_w,(\partial^{\dot a}X)_w)
 + F(c_v-c_0,(\partial_{\dot a}c)_v,(\partial^{\dot a}X)_w).
 \end{aligned}                                                 \tag{4}
$$
Here $c_0=c(b)$. To see the two differences subtract a common
gauge rotation by $c_v$ in the trace. The derivative of the
rotation of $X_w$ gives the first term. The other two terms
are the remaining rotations at $w$ and at $0$.

A dot will denote the derivative in the segment parameter,
so $\dot X_r=(a-b)\cdot\partial X_r$. In (4) write
$c_v-c_w=-\int_v^w\dot c_s\,ds$,
$c_v-c_0=\int_0^v\dot c_s\,ds$.
Replace $X_w$ in the first line by
$X_1-\int_w^1\dot X_r\,dr$. After renaming the ordered
variables, the remaining integral on $0<v<w<r<1$ has integrand
$$
 \begin{aligned}
 &F((\partial_{\dot a}c)_v,(\partial^{\dot a}c)_w,\dot X_r)
 -F((\partial_{\dot a}c)_v,\dot c_w,(\partial^{\dot a}X)_r)\\
 &\hspace{2cm}
 +F(\dot c_v,(\partial_{\dot a}c)_w,(\partial^{\dot a}X)_r)=0.
 \end{aligned}
$$
This is the three-covector alternating identity in two tangent
dimensions, with the order of the odd letters fixed. Thus (4)
integrates to the negative of the integral in (3). Since
$(-\mathrm i g\tau)(\mathrm i g)=g^2\tau$, we have
$Q_0 Z+Q_1 O=0$ for the ordinary product $O$.
The third normal label is absent from $Z$, giving $Q_j Z=0$
for all $j>0$. This verifies full closure directly.

## Exactly which measure is forced

Within the displayed ordered channel, allow any linear
functional on polynomials in the two parameters $v,w$ in place
of integration over $0<v<w<1$. Keep the differentiated ghost,
differentiated first spectator, and the second spectator at
$b$ with the stated trace. Requiring the Ward equation on
the quadratic factors fixes **every** polynomial moment of
this functional.

Indeed choose $b=0$, $a=(1,0)$ in tangent coordinates $x,y$.
Take $f=\operatorname{Tr}((\gamma^1)^2)/2$, $G(K)=K$, with
$X=t_1$, $Y=t_2$ constant in a Pauli block, and
$$
       c=\xi\frac{x^{p+1}}{p+1}t_1+\eta\,x^q y\,t_2 ,
                     \qquad p,q\ge0 .
$$
Only the first term of (4) survives. The two orientations
have colors $\operatorname{Tr}(t_1[[t_2,t_1],t_2])=-\tau$
and $\operatorname{Tr}(t_2[[t_1,t_1],t_2])=0$. Thus the
coefficient of $\xi\eta$ fixes the moment at $v^p w^q$ to
$$
                 \frac{1}{(p+1)(p+q+2)}.
$$
This proves uniqueness on the polynomial test space without a
positivity assumption. It leaves open other derivative placements,
additional closed corrections and the physical origin of the
joint dependence in (1). The derivation uses the **given**
first contact. It supplies no independent unmarked bulk charge
or dynamical choice of seam.

## Exact checks

The [program](quantum-conditions.py) works directly with
$Q_0c,Q_0X,Q_0Y$ before the rearrangement (4). It compares the
triangle and the correction on 3,993 monomial profiles and all
4,140 equality patterns of the row and column indices on four
matrix units. Grouping the ten distinct color tuples gives
16,531,020 exact comparisons, of which 166,980 have nonzero
fan term. The ordered moment test covers $0\le p,q\le31$.

~~~sh
python3 -B quantum-conditions.py | cmp - quantum-conditions.json
~~~
