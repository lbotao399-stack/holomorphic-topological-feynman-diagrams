# Trivalent pressure coordinates for all three rank coefficients

The [shifted formula](shift.md#formula) uses 1,293 graphs, each with
18 edges. Here is an alternative to expanding the two blocks of
current differentials. At fixed electrical currents the lengths
have **six linear coordinates**. Their metric is the Hessian of
a cubic in those coordinates. One Gaussian cofactor gives all
three signed densities. After changing variables to the currents
and these coordinates, the remaining five-dimensional projective
integral at fixed currents has a degree-15 numerator over a
determinant to power $7/2$.

The construction works for any positive even loop number $h$
on the open set described below. It extends the [common null
vector](height.md#a-null-vector-on-every-fixed-current-fibre).
All statements on the integrated column use the 1,293 rows without
further shifts.

## Linear coordinates

Take a connected trivalent graph with $2h+1$ vertices, $3h$
internal edges and three terminal flags at distinct vertices.
Let $C$ be an integral cycle basis, with column $c_e$ at edge
$e$, using the [incoming tail convention](soft.md#explicit-six-loop-formula).
For any column $s$ on edges put
$$
 G(s)=C\operatorname{diag}(s)C^t,\qquad G=G(t),\qquad U=\det G.
$$
Fix incoming momenta $(1,0),(0,1),(-1,-1)$ at the three flags.
Write $I_e$ for the actual two-component internal flow at the
tail, so the signed sum at each vertex, including the external
flag if present, vanishes. Its variation over the full affine
space of flows is $C^t Y$, where $Y$ has two columns of length
$h$. Order $Y$ by these columns. Assume the local determinant
$D_v$ of any two incoming flags at vertex $v$ is nonzero. Only
its sign depends on the ordering. This excludes a null set for
each graph in the application, as verified below.

Let $B$ have columns $(I_e^1c_e,I_e^2c_e)$ stacked in that order.
The lengths giving this flow satisfy $Bt=0$. Define a linear map
$L$ from $h$ coordinates $u$ to lengths, allowing signs, as follows.
Put $z=C^t u$. At each vertex solve
$$
                 [I_e,a_v]=z_e
$$
using two incident internal edges and the determinant bracket,
taking the global edge directions on both sides. The third
equation is automatic by conservation, with value zero at an
external flag. For an edge $e$ from $v$ to $v'$ define
$$
                 a_v-a_{v'}=(Lu)_e I_e .                       \tag{1}
$$
Indeed the two sides have zero determinant with $I_e$.
The given potentials imply $BL=0$.

Conversely $Bt=0$ gives such potentials by path sums. Translate
them to make the terminal brackets vanish on the first two flags.
Summation by parts gives vanishing at the third too. The common
edge brackets then form a circulation, hence give a unique $u$.
These constructions invert each other, including at signed or
zero lengths. In particular $L$ has rank $h$ and $B$ has rank
$2h$. The admissible currents are exactly those where $Lu>0$
has a solution.

Let $S$ be any right inverse of $B$ and put $J=1/\det[L,S]$.
It is independent of the choice of $S$. We have
$$
 |J|=\prod_v |D_v|,\qquad A(u)=G(Lu)=
           \operatorname{Hess}_u\!\left(\frac{u^t A(u)u}{6}\right).
                                                                  \tag{2}
$$
For the Hessian identity take the potentials of two inputs $u,w$.
The edge difference of $[a_v(u),a_v(w)]$ is
$(Lu)_e c_e^t w-(Lw)_e c_e^t u$. Hence $A(u)w=A(w)u$.
Together with matrix symmetry this gives the full symmetry of
the three indices.

To prove the absolute determinant identity, assign an arbitrary
two-vector $q_e$ to each edge. Use the coordinates
$q_e=s_e I_e+\beta_e n_e$ with $[I_e,n_e]=1$, of unit Jacobian.
Instead, use the two cycle sums $r=(Cq^1,Cq^2)$ and vertex
potentials of the remainder after lifting $r$ on the chords of
a spanning tree. This change has determinant magnitude one.
Indeed differences on a tree use a unimodular incidence minor
and the chord block of $C$ is unimodular. The two translation
conditions on terminal brackets also have determinant one.

Replace these potentials by local bracket coordinates on flags,
with the incoming signs. The first two external entries are
zero. At each vertex the three bracket coordinates sum to zero.
Use two internal entries, or one internal entry at a vertex with
an already fixed zero. This change has absolute determinant
$\prod_v |D_v|$, since the omitted two translation coordinates
are precisely the two fixed external brackets. Now give the sum
of the two bracket entries on each edge, together with $h$
circulation coordinates on the chords. This last change is
unimodular. Given the edge sums and the tail entries on chords,
solve the remaining entries successively by stripping leaves
of the spanning tree rooted at the third terminal. Its free
external entry imposes no further restriction. On circulations
convert the chord entries to $u$ by the unimodular chord block.

The edge sums are $\beta$ up to a linear function of $r$ from
the chosen lifting. Thus at $\beta=0$ the absolute determinant
from $s$ to the $h$ chord coordinates and $r$ is the displayed
product. On $r=0$ the chord coordinates are exactly $u$, and
$r=Bs$ when $\beta=0$. The inverse matrix is therefore $[L,S]$
for one such $S$. This proves (2).

## A Gaussian cofactor

Use the physical edge velocity $w_e$ of a single power and put
$$
 b=\sum_e t_e(w_e^1 c_e,w_e^2 c_e),\qquad N=G(Sb).
$$
The ordered resistance volume contracted with its radial field
is $d\Omega(t)$. Define $f_w$ by the equality
$\rho_h\wedge\iota_{\dot Y}\Theta_h=f_w\,d\Omega(t)$, using the
[metric and differential conventions](README.md#proof-by-one-soft-external-leg).
For a centred Gaussian column $g$ of covariance $G^{-1}$, define
a scalar $Q$ by
$$
           \mathbb E\,[\operatorname{adj}(A(g))Ng]=Q u .
$$
This vector is indeed radial, and at $t=Lu>0$ the formula is
$$
           \boxed{f_w(t)=
          \frac{(-1)^{h/2+1}J\,Q}{2^{h/2} U^{5/2}} .}             \tag{3}
$$
The adjugate is a polynomial also at singular matrices.

**Proof.** Wick pairing of the product of the $h$ rows of
$dG\,g$, with exterior multiplication, gives the Pfaffian
of $dG\,G^{-1}\wedge dG$. Thus the metric factor has coefficient
$(-1/2)^{h/2}/\sqrt U$ times this Gaussian average.
Use the linear frame $dt=L\,d\xi+S\,d\eta$ at the point.
The first $h$ columns of $dG\,g$ are $A(g)$ by (2).
The remaining columns on $b$ give $Ng$.
The two current blocks have derivative
$-\operatorname{diag}(G^{-1},G^{-1})\,d\eta$ by differentiation
of the voltage equations. The velocity uses the same operator on
$b$. Consequently the contracted block is $U^{-2}$ times the
contraction of $\eta$-volume by $b$.

Omit the $k$th $\xi$ coordinate, counting from one. The determinant
of the first $h$ columns with column $k$ omitted and $Ng$ appended
is $(-1)^{h-k}(\operatorname{adj}(A(g))Ng)_k$. The radial volume
on this frame equals $(-1)^{k-1}u_k/J$. The metric form kills
the radial direction because $dG(t)=G$ and the two terms in its
curvature contraction cancel. The current blocks also kill that
direction. Thus all components of the averaged cofactor vector
obey the claimed identity, including those with $u_k=0$.
This proves (3) with the displayed sign. In particular its value
is unchanged by adding any $L$-valued correction to $S$.

## Removing the fixed-current Jacobian

On the positive cone take coordinates $(u,Y)$, with $t=L(Y)u$.
The derivative in $u$ is $L$ and the derivative in $Y$ satisfies
$B\partial_Y t=-\operatorname{diag}(G,G)$. The absolute Jacobian
is therefore $U^2/|J|$. The same factor applies to radial volume
since the radial field on the new variables is just dilation of
$u$. For $h=6$ the contribution of one velocity row on the
[shifted list](shift.md#formula), of scalar denominator $D$, is
$$
 \frac1{48 D\pi^3}\int dY\,\operatorname{sgn}(J)
           \int_{Lu>0}\frac{R(u)}{U^{7/2}}\,d\Omega(u),\qquad
                     R(u)=U^3 Q .                              \tag{4}
$$
Here the inner integral is projective. The outer integral uses
positive Lebesgue measure in the two ordered sets of independent
cycle currents. Add the finite column in the shifted formula.

At fixed $Y$ the numerator in (4) is a homogeneous polynomial of
degree 15. Indeed use $\operatorname{adj}(G)$ for the covariance
in Wick pairing, multiplying the result by $U^3$. The three
covariance factors each have degree five in $u$, while $N$ has
degree one. The resulting vector of degree 16 is parallel to $u$
on an open set, hence identically. Relative primality of the
coordinates of $u$ shows that the scalar quotient is polynomial.
This works without choosing a nonvanishing component throughout
the chamber.

## Certified integration of the five pressure ratios

The following bounds apply for almost every admissible $Y$ and
use only determinants and scalar powers. Intersect $Lu\ge0$ with
$\sum_e(Lu)_e=1$. This is a bounded polytope since $L$ is injective.
Triangulate it with its vertices. Cones on the simplices have
generator matrices $P=(v_1,\ldots,v_6)$, so write $u=P\lambda$
with $\lambda_i>0$ and use the absolute multiplier $|\det P|$.
Use any fixed vertex order and pulling triangulation to make the
selection measurable. The vertices are obtained from sets of
five active edge constraints by linear algebra.

On one cone put $H_i=A(v_i)$ and expand the two polynomials
$$
    R(P\lambda)=\sum_a r_a\lambda^a,\qquad
    U(P\lambda)=\det\sum_i\lambda_i H_i=\sum_b d_b\lambda^b.
$$
The $H_i$ are positive semidefinite and $d_b\ge0$ by
Cauchy–Binet, expanding with columns $c_e\sqrt{(Lv_i)_e}$
for each $i$. In each of the 720 orders relabel the indices so
$1=\lambda_1\ge\cdots\ge\lambda_6$. Write $s_j$ for the rank
of $\sum_{i\le j}H_i$, with $s_0=0$. In the determinant the
monomial with $b_i=s_i-s_{i-1}$ has coefficient $d_*>0$, by
successively extending bases. Every other monomial has prefix
sums bounded above by $s_j$. For $x_j=\lambda_{j+1}/\lambda_j$
we therefore have
$$
 U(P\lambda)=\widetilde U(x)\prod_{j=1}^5 x_j^{6-s_j},\qquad
       d_*\le\widetilde U(x)\le d^*=\sum_b d_b .
$$
For $r_a\ne0$ define
$$
       \gamma_j(a)=\sum_{i>j}(a_i+1)-\tfrac72(6-s_j).
$$
Including ordinary measure on $\lambda_2,\ldots,\lambda_6$
gives the integrand $\prod_j x_j^{\gamma_j(a)-1}/\widetilde U(x)^{7/2}$.
All five exponents $\gamma_j(a)$ are strictly positive.
Indeed the given absolute integrability of each physical density
and (4) imply absolute integrability for almost every $Y$. At one
such $Y$, fix all ratios but $x_j$ at generic interior values.
The terms with smallest $\gamma_j$ have a nonzero combined leading
coefficient there. Distinct degree-15 monomials have distinct
vectors of exponents in the five ratios, and after collecting
one tie the remaining exponent vectors are distinct. Divergence
on this full-measure set would contradict Fubini. This argument
is applied to the collected numerator of each velocity, without
assuming convergence for a formal cofactor expansion.

Consequently the monomial integral on this sector is bounded by
$$
       (d^*)^{-7/2}\prod_j\gamma_j(a)^{-1}
       \ \le I_a\le\ d_*^{-7/2}\prod_j\gamma_j(a)^{-1}.           \tag{5}
$$
There is also a convergent refinement. Put $z=1-\widetilde U/d^*$,
$\eta=1-d_*/d^*$. Replace $\widetilde U^{-7/2}$ by
$$
  (d^*)^{-7/2}\sum_{n=0}^{M-1}\frac{(7/2)_n}{n!}z^n ,
$$
where the rising factorial is the product of $n$ successive
numbers starting with $7/2$. The lower bound obtained this way
uses only polynomial multiplication and the moments
$\prod_j(\gamma_j(a)+k_j)^{-1}$ of $x^k$.
For $\eta(1+5/(2M+2))<1$ its error is at most
$$
 (d^*)^{-7/2}\prod_j\gamma_j(a)^{-1}
 \frac{(7/2)_M\,\eta^M/M!}{1-\eta(1+5/(2M+2))}.
$$
This follows by comparison of successive terms. It applies also
at $\eta=0$ with zero error for $M\ge1$. Multiply positive and
negative coefficients by opposite endpoints for signed bounds.

### Absolute convergence over the currents

The monomial integrals themselves may be added absolutely even
as $Y$ varies. To see the required uniformity, fix $\lambda_1=1$
on the entire cone and use five log coordinates $x$ for the
remaining variables. The density then has numerator
$F(x)=\sum_a r_a\exp(\sum_{i=2}^6(a_i+1)x_i)$.
On a translate of the unit cube use the finite independent family
of exponentials with all these possible exponents. The norm
given by the integral of the absolute value dominates the sum
of absolute coefficients up to a universal constant. This follows
by compactness of the coefficient unit sphere, or by inverting
the Gram matrix on the unit cube and using the suprema of the
basis functions. Translating back gives
$$
 \sum_a |r_a|\exp\!\left(\sum_{i=2}^6(a_i+1)x_i\right)
          \le C\int_{[0,1]^5}|F(x+y)|\,dy.
$$
The ratio of the determinant at $x+y$ to that at $x$ is at most
$\exp(6)$ by positivity of the coefficients. Divide by the
determinant power, integrate in $x$, then sum over simplices and
integrate in $Y$. This bounds the absolute monomial sum by
$C\exp(21)$ times the integral of the absolute original density.
In particular one can use (5) and refine each positive scalar
until the upper and lower bounds differ by a prescribed relative
factor. The resulting absolute enclosures are integrable over the
currents, even without a uniform gap between $\eta$ and one.
The remaining twelve-dimensional current integrals in (4)
are still required for the physical signs.

## Direct check

The [replay](pressure.py) takes the signed rows generated by
[shift.py](shift.py). On row $j$ at edge $e=1,\ldots,18$ it uses
the positive integer length
$$
 1+((17j+491e+83e^2)(129+193e+13ej)\bmod 50003).
$$
The prime is $1000000007$. It constructs $L$ by (1), verifies
all potentials, the signed determinant up to its square, the
Hessian symmetry and recovery of $t$. In particular invertibility
and the nonzero determinants at these controls prove that the
excluded polynomial loci are proper for every row. The orientation
uses the actual signed determinant of $[L,S]^{-1}$.

The Gaussian calculation uses only the degree-six moment functional.
After unit lower triangular factorization of the covariance with
diagonal entries $d_i$, use independent formal coordinates of
variances $d_i$. Odd powers vanish. On degree six the even moments
are $15d_i^3$, $3d_i^2d_j$ and $d_i d_j d_k$ for distinct indices.
For each triple average the four evaluations at $(1,\pm1,\pm1)$
with weight $d_i d_j d_k$. Subtract its resulting contributions
from all pair and singleton targets. On a remaining pair, averaging
over the sign in $(1,\pm1)$ or $(1,\pm2)$ gives the respective
mixed moments $(1,1)$ and $(4,16)$. Solve this two-by-two system
and correct the singleton moments at the six coordinate vectors.
That uses $20\cdot4+15\cdot4+6=146$ evaluations, with no Gaussian
approximation. Singular adjugates use Cayley–Hamilton.

The [receipt](pressure.json) records the first and last controls
and a digest of the compact JSON list of all controls. Each row
contains $j,U,J$, six components of $u$, and the three densities
$f_w\sqrt U$ before division by $D$, in increasing physical power.
All 3,879 entries agree with the distinct twelve-row exterior
product in [soft_main.cpp](soft_main.cpp). Exactly 1,293, 1,293
and 38 are nonzero on this test.

~~~sh
python3 -B shift.py --rows /tmp/shifted.jsonl | cmp - shift.json
python3 -B pressure.py /tmp/shifted.jsonl | cmp - pressure.json
~~~
