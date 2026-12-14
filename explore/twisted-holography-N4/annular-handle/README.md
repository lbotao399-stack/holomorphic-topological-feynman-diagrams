# A one-handle coefficient from two marked angular responses

For a test of the unmarked theory, the [degree obstruction](unmarked/README.md)
covers simultaneous exterior contractions and the specified homogeneous
contact terms. The [charged product](unmarked/product.md) and its
[all-genus coefficients](../../../notes/reviews/2026-12-13-annular-product.md)
give a nonzero comparison on cochains under these assumptions.

The [transverse brane calculation](perpendicular/README.md) derives the
point coupling for a frozen probe. The [polynomial extension](perpendicular/tachyon.md)
fixes the operator ordering of its normal-coordinate source.

Use the resolved D3 insertion and normal linking condition of the
[annular calculation](../annular-ward/README.md), including its
[angular source](../annular-ward/backreaction.md) and the ordered
heat prescription. The input is a cyclic word of brane letters.
Keep the color indices at a cut until the two traces have been sewn.
Write $D_1$ for the resulting odd operation, $Q_0 C=C^2$ for the
classical differential and $D_2$ for a second-order Ward contact.

We obtain, for each $I=1,2,3$,
$$
\begin{aligned}
 D_2\operatorname{Tr}(\beta_1\beta_2\beta_3\gamma^I)
 &=
 \frac{\mathrm i g^2\tau^3}{48(32\pi^2)^2}
 (N^2+6) C_{DEF}(\gamma^I)^F\\
 &\qquad{}\times
 (\partial_{+\dot a}\partial_{+\dot b}c^D)
 (\partial_+{}^{\dot a}\partial_+{}^{\dot b}c^E).
\end{aligned}
$$
The first term comes from splitting twice. The second comes from
splitting and joining. Both are fixed by the same two first-order
sources. The ratio is $6/N^2$. The
[boundary value](../independent_bulk_reconstruction/README.md#2-two-concrete-coefficient-benchmarks)
serves only for comparison.

The result is a **marked Ward completion**. We construct the contact
on all words without input derivatives, verify the order-two Ward
equation there, and prove uniqueness among local connected contacts
of the stated degrees. We use the prescribed charged seam, including
its first holomorphic displacement. The unmarked closed action alone
does not specify that source or forbid independent redefinitions on
composite operators. In particular we do not evaluate an unmarked
genus-one gravitational vertex or identify an entire quantum
observable complex across a geometric transition.

## Color and position at a marked cut

Use matrices $t_A$ with $\operatorname{Tr}(t_A t_B)=\tau\delta_{AB}$,
$\tau=1/2$, $[t_A,t_B]=\mathrm i C_{ABR}t_R$, and $A=\mathrm i g c$
for the gauge letter. We use $+$ and $-$ for the two dotted indices,
$\epsilon^{+-}=1$, $\partial_{+\dot a}=-2\partial/\partial z_a$
and $\Omega=2dz_1 dz_2$. Keep the common convention
$$
 C=A+\sum_i\theta_i\gamma^i-\sum_{(i,j,k)\ \mathrm{cyclic}}
 \theta_j\theta_k\beta_i+\theta_1\theta_2\theta_3 b/(\mathrm i g).
$$
Two inputs $\gamma_A^i(u),\beta_i^B(v)$ are at formal holomorphic
displacements. Their antiholomorphic coordinates remain zero. The
Hessian at the cut has a unit entry on this ordered pair. Raising a
slot by the kinetic pairing and closing the seam gives the two
orientations with factor $1/2$ each. On the normal contraction algebra
the degree-one and degree-two entries are opposite, as in
[the original matter mark](../annular-ward/README.md#1-the-insertion-and-its-classical-companion).
The supertrace weights both negatively. On the color space the
entries are the two transposed matrix units. For example
$$
 M_{BA}(Z)=t_B\operatorname{Tr}(t_A Z)/\tau
  =\tau^{-1}\sum_{j,k} t_B e_{jk}t_A Z e_{kj}
$$
with ordinary matrix units $e_{jk}$. Thus a color-selected cut is
a sum of actual two-sided insertions. The remaining portions of the
word supply the linear combination of these entries. Only the
contracted word is required to be gauge invariant. Summing with
$\tau\delta_{AB}$ gives the original trace mark on the traceless
space. Any extra central color in the propagation is annihilated by
the adjoint action. The normal trace cancellation works for each entry
by the [ordered Koszul argument](../annular-ward/quadratic.md#1-odd-changes-of-the-seam-lift-to-the-resolved-brane).

Put $q=2\pi\mathrm i$. Use the same shell field $F_\chi=\chi U P$
as for the unit-winding charge, with
$P=\xi_{z_1}\xi_{z_2}$ and
$\int\bar\partial\chi\wedge U\wedge d^3w/q^3=1$.
For $0\le s\le1$ put $z(s)=z+(1-s)v+su$. Let
$H_s$ act by the tangent bulk Hamiltonian of $A(z(s))/q$
in the adjoint representation. Precisely, expand $A$ in colors and
apply each scalar Hamiltonian
$-\sum_a \partial_{z_a}(A^D(z(s))/q)\partial_{\xi_{z_a}}$
tensored with $\operatorname{ad}_{t_D}$. The products are compositions
on the color space. We do not require a Schouten algebra of
noncommuting matrix coefficients. For one orientation use
$$
 \int_{0\le t\le s\le1} H_s H_t F_\chi\,ds\,dt .
$$
This is the quadratic term of the ordered flow from $v$ to $u$.
It solves the shell equation with the same ordered operations on
$\bar\partial\chi\wedge U P$ since both operations commute with the
free differential. Products of two angular fields vanish by normal
form degree. The two insertions here act on a single angular field.
Composition of two **measurements** below uses two separate residues.
The tangent complement sends each action to multiplication by
$d_z A_{\rm ad}(z(s))/q$, where $d_z$ differentiates the common
base point. At equal displacements the area is $1/2$ and we recover
the normalized second response. At unequal displacements the
ordering and measure require a local calculation.

### The ordered path is fixed by the heat contact

Use three heat times $t_1,t_2,t_3$ from $u$ through $x,y$ to $v$ and
$T=t_1+t_2+t_3$. The tangent Duhamel term has the two contractions
$J=-2\sum_a\iota_a\partial_{z_a}A_{\rm ad}$. With the holomorphic
displacements the Gaussian mean at $x,y$ is
$$
 \left(z(1-t_1/T),\ z(t_3/T)\right)
$$
in common translated coordinates. Indeed the stationary equations
equate the three slopes along the broken line, and the barred means
stay at the common barred coordinate. Completing the square introduces
the factor $\exp(-(u-v)\cdot(\bar u-\bar v)/(2T))=1$. Equivalently,
Taylor-expand first and use holomorphic Gaussian moments. There are
no contractions among the holomorphic Taylor increments. The
Duhamel simplex after division by $T$ is precisely $1\ge s\ge t\ge0$,
with $s=1-t_1/T$ and $t=t_3/T$. This proves the path formula from the
heat insertion, including for noncommuting ordered waves.

One can also apply the displaced kernels before taking the ultraviolet
face. Every barred numerator is unchanged. The three cut wedges give
the same barred determinant as in
[the local contact](../annular-ward/contact.md#wick-orientation-and-local-source).
Each of its two rows must pair with a holomorphic fluctuation.
Pairing them at the same wave gives zero by antisymmetry. The only
remaining contractions take one derivative at each mean, leaving the
ordered matrix product. The same scalar density
$t_j\,dt_k\,dt_l/T^3$ on cut $j$ therefore applies separately to each
Taylor coefficient. The three cuts fill the same simplex once. This
fixes the displaced charge for this prescription. A displaced mark
with an independently added finite contact would require new data.

Write $p_a^D=\partial_{+\dot a}c^D$ and
$u_{ab}^D=\partial_{+\dot a}\partial_{+\dot b}c^D$ for jets at the
common point, with arguments displayed for displaced jets. Let
$L=64\pi^2$. The two oriented readings give the same result.
In fact the transpose reverses the two adjoint matrices with two
minus signs, reversing the two odd differentiated ghosts gives
another minus and reversing the dotted contraction gives the last
minus. The variable change is $(s,t)\mapsto(1-t,1-s)$. The output is
$$
 D_1(\gamma_A^i(u)\beta_i^B(v))
 =\frac{g^2}{L}C_{ARD}C_{BRE}
   \int_0^1 ds\int_0^s 2\,dt\ p_a^D(z(s)) p^{Ea}(z(t)).
$$
For the coefficient, the tangent character inside the negative
marked trace is $d_z A_{\rm ad}(s)d_z A_{\rm ad}(t)/(q^2\Omega)$.
Moving a differential past the first odd ghost, converting both
derivatives and dividing by the volume gives $-1/8$ times the
dotted contraction. The two matrix entries multiply to
$-g^2 C_{ARD}C_{BRE}$ before the dotted contraction. Together with
$q^2=-4\pi^2$ and the negative seam this gives $2g^2/L$
before integration. The trace of the two ordered colors remains
valid without commuting the waves.

The two formulas needed for sewing, with $(i,j,k)$ cyclic, are
$$
\begin{aligned}
 D_1(\beta_i^A\beta_j^B)
 &=\frac{\mathrm i g}{L}
 (C_{ARD}C_{BRE}+C_{BRD}C_{ARE})
 p_a^D\partial_+{}^{\dot a}\gamma_E^k,\\
 D_1((\partial_{+\dot b}\gamma_E^k)\beta_k^C)
 &=\frac{g^2}{L} C_{ESX}C_{CSY}
  \left(\tfrac23 u^X_{ba}p^{Ya}+\tfrac13 p_a^X u_b^{Y\,a}\right).
\end{aligned}
$$
For the first formula use $R_k\gamma^i=\beta_j$,
$R_k A=\gamma^k$, and the anticommutator $R_kD_1+D_1R_k=0$.
Apply it to $\gamma_B^i\beta_i^A$ before setting the constant ghost
to zero. The [normal bulk Hamiltonian](../annular-ward/backreaction.md#4-genuine-bulk-translations-of-the-backreaction)
$\{-w_k,-\}$ realizes this operation and commutes with the color
tags. For the second formula the two averages of $s,t$ are $2/3,1/3$.
The displacement derivatives and output jets use the same factor
$-2$ in physical coordinates.

## Solving the second Ward equation without a two-loop kernel

We use the local connected prescription. Its degree-one operation at
order $n$ has excess $1-n$ of output over input letters and gains
$2n$ tangent derivatives. A connected surface with one marked
interaction and trivalent disks has, on removing the mark, $V$
vertices, $E$ internal ribbons, $k$ ends at the mark and $m$ free
ends. Then
$$
 3V=2E+k+m,\quad E+k-V=n,\quad m-k=1-n,
 \qquad V=n+1,\quad E=n+2-m.
$$
Connectedness after removal of the mark gives $m\le2$. An invariant with positive derivative
gain needs two outputs. For derivative-free inputs the only
$SL_2$-invariant symbol is the $n$th power of the two momenta's
determinant. Thus at $n=2$ the contact has three inputs and two
Hessian outputs. The two-ribbon tree left on deleting the mark
identifies all odd coordinates, by the diagonal pairing of the
resolved exterior algebra. This is a restriction on the class of
contacts. An independent four-letter contact on the mark is outside
it, as in [the scheme test](../local-scheme/REPORT.md).

Use the local superfield derivative $\delta_A(\theta)$ with
$\delta_A(\theta)C^B(\eta)=\delta_{AB}\prod_i(\theta_i-\eta_i)$.
It is even and the integral $\int d^3\theta$ is odd, with
$\int d^3\theta\,\theta_1\theta_2\theta_3=1$.
The coefficient of $\partial^L_{\beta_i^A}$ is $-\theta_i$,
that of $\partial_{\gamma_A^i}$ is $-\theta_j\theta_k$.
The operation on a pair, in this notation, is
$$
 -\frac{C_{ARD}C_{BRE}}{2L}
 \int d^3\theta\,
 (\partial_{+\dot a}C^D)(z(s),\theta)
 (\partial_+{}^{\dot a}C^E)(z(t),\theta)
 \delta_A(\theta)\delta_B(\theta)
$$
averaged with $2\,ds\,dt$ over the same ordered triangle, using the
arguments of the two differentiated slots as endpoints. The factor
$1/2$ is for ordered slots. This follows by closing the raised Hessian
against two multiplication operators on the contraction algebra.
Indeed a product of two such operators has kernel multiplication
by their product times the odd diagonal. Contracting both indices
against the Hessian gives exactly the two displayed functional
derivatives. All letters occur in the odd field $C$ and the overall
sign and factor were evaluated on $\gamma\beta$ above.

### Reduction of the Ward equation

On derivative-free words $Q_0D_1+D_1Q_0=0$. Two applications on
disjoint slots cancel by odd parity. Varying one slot of an
adjoint tensor by the constant ghost superfield cancels the same
variation of the other slots by invariance. Two derivatives hitting
one $C^2$ produce the square of the odd diagonal, which vanishes.
The only other possible terms would differentiate both factors in a
variation of one first jet, which is impossible.

For $D_1^2$, the disjoint terms cancel again, and two derivatives
hitting the same pair of outputs give the same square-zero diagonal.
Exactly one differentiated output must be contracted. The remaining
diagonal sets the two odd coordinates equal. Thus we obtain terms
with three even derivatives, two first jets and one second jet at
one $\theta$. The same reasoning for $Q_0D_2+D_2Q_0$ leaves only the
terms in which a Hessian of $C^2$ differentiates both factors. The
undifferentiated superfield actions cancel by color invariance at
the common point.

The complete identity of these tensors can be tested on
$\beta_1\beta_2\beta_3$, with arbitrary incoming colors, retaining
the pure ghost outputs. Indeed three $\beta$ derivatives supply the
top monomial, and the constant term of every jet of $C$ is the
corresponding jet of $\mathrm i g c$. The three even derivatives
symmetrize the incoming colors. Polarization therefore allows all
three colors to equal $a$. This test recovers the coefficient of
every integrated tensor of this form. Also
$\operatorname{Sym}^2\mathbb C^2\otimes\mathbb C^2\otimes\mathbb C^2$
has only one invariant, obtained by contracting each Hessian index
against a first jet. It suffices to take the ordered Grassmann
monomial $p_+^X p_+^Y u_{--}^Z$ with arbitrary colors $X,Y,Z$.

### The two annuli and the classical primitive

Use the invariant metric on the color Lie algebra and the real
bracket with structure constants $C_{ABR}$, i.e. the matrix
commutator divided by $\mathrm i$. In this paragraph put
$M X=[a,X]$ in that bracket. It is skew for the metric.
Cyclically choosing the first two $\beta$ slots has sign $+1$.
Their two terms give multiplicity two at equal color, and the
second odd operation crosses the first ghost, giving a minus.
With $X$ that first ghost, the near differentiated endpoint gives
$u_{--}^Z p_+^Y$ and the far one gives $p_+^Y u_{--}^Z$.
The first reordering cancels $\epsilon^{-+}=-1$. Both have the
same overall minus sign. Subtract the exchange of $X,Y$.

Stripping the common $-6\mathrm i g^3/L^2$, the two terms are
$$
\begin{aligned}
 \mathrm{near}
 &=\langle Z,[M^2X,MY]-[M^2Y,MX]\rangle
   =\langle Z,M[MX,MY]\rangle,\\
 \mathrm{far}
 &=\langle Y,[M^2X,MZ]\rangle-\langle X,[M^2Y,MZ]\rangle\\
 &=\langle Z,M^3[X,Y]-2M[MX,MY]\rangle.
\end{aligned}
$$
For instance the first color pairing is
$\sum_R C_{aRX}C_{aRE}=-(M^2X)_E$.
Contracting this with $C_{ESZ}C_{aSY}$ gives the first near term.
The final equality follows from expanding $M^2[X,Y]$ by derivation.
The ordered charge weights $2/3,1/3$ therefore give
$$
 [p_+^X p_+^Y u_{--}^Z]\ D_1^2
 (\beta_1^a\beta_2^a\beta_3^a)
 =-\frac{2\mathrm i g^3}{L^2}\langle Z,M^3[X,Y]\rangle .
$$
This cancellation is before tracing the source.

Now $Q_0c^D=-g C_{ABD}c^A c^B/2$. Varying one Hessian gives
$-2g[X,Y]$ on the ordered two first jets. Varying the other gives
the same contribution after accounting for the parity of the
first Hessian and the skewness of the output tensor. Consequently
the coefficient of
$\langle E,M^3D\rangle u_{ab}^D u^{Eab}$ on this input must be
$-\mathrm i g^2/(2L^2)$. Every color is a linear combination of
brackets in a perfect Lie algebra, so there is no homogeneous
solution on this tensor. In particular the result is unique for
$\mathfrak{sl}_N$, $N\ge2$.

For existence on every derivative-free word define the symmetric
color tensor $T_{ABC;DE}$ by
$T_{aaa;DE}=\langle E,M^3D\rangle$ and polarization. Use
$$
 D_2=-\frac{\mathrm i}{12L^2}\int d^3\theta\,
 T_{ABC;DE}
 (\partial_{+\dot a}\partial_{+\dot b} C^D)
 (\partial_+{}^{\dot a}\partial_+{}^{\dot b} C^E)
 \delta_A\delta_B\delta_C .
$$
On the three equal-color inputs the derivatives give
$-6\theta_1\theta_2\theta_3$, and the two gauge jets give $-g^2$.
The preceding computation therefore proves the full equation
$Q_0D_2+D_2Q_0=-D_1^2$ on this domain. No two-loop coefficient
or presumed existence of a primitive entered the construction.

For the required source the scalar is a spectator in $D_2$.
Indeed each scalar derivative has exterior degree two and each
$\beta$ derivative has degree one. Three derivatives including the
scalar would have degree at least four. In $Q_0$ of the source
the constant ghost contributions cancel by trace invariance, and
varying a $\beta$ leaves just two $\beta$ letters. Hence $D_2Q_0$
vanishes on this source, even though its classical variation need
not vanish. In $D_1^2$ any disjoint pair contributions have already
canceled. The color trace of the three-slot calculation gives the
whole answer.

## Split and join computed directly from the two punctured responses

Perform the color sum before taking the primitive. In this paragraph
brackets are **matrix commutators**. Regard $X,Y,Z$ as the traceless
matrices labeling the three ghost jets and $F$ as the scalar
spectator matrix. Let $d$ be the first ghost and $x,y$ the two
colors at the second insertion, one of which carries the Hessian.
For each of the six assignments of the three $\beta$ slots put
$$
 [t_r,d],\qquad [t_r,[t_s,x]],\qquad [t_s,y]
$$
into the assigned positions in a trace ending with $F$.
Sum $r,s$. This is exactly the product
$C_{ARD}C_{BRE}C_{ESx}C_{Cs y}$ with $R=r$, $D=d$, $S=s$
and the input colors in their assigned positions. Four factors
$1/\mathrm i$ give $+1$. The slots can be permuted without a
further sign because the three cyclic choices and the first
symmetric pair have already included all exterior signs.

Use $\sum_r t_r\otimes t_r=\tau\sum_{i,j}e_{ij}\otimes e_{ji}$
inside these commutators. The omitted center vanishes separately for
each contracted color. The first sum cuts the cyclic trace at the two
$r$ positions. If the two $s$ positions now lie on one trace, cut
it again. If they lie on different traces, remove $s$ and concatenate
the two remainders starting just after $s$. Each step contributes
$\tau$. Drop any term containing the trace of a single external
matrix. The entire list left after antisymmetrizing $X,Y$ is
shown here. Trace words are cyclic. Units are
$\mathrm i g^3\tau^2/L^2$ before the ordered position average.

| Endpoint differentiated | Topology | $FXYZ$ | $FYXZ$ | $FZXY$ | $FZYX$ |
|---|---|---:|---:|---:|---:|
| near | both | 0 | 0 | 0 | 0 |
| far | two splits | $-N^2$ | $N^2$ | $N^2$ | $-N^2$ |
| far | split then join | $-6$ | $6$ | $6$ | $-6$ |

In particular the two-trace products of nonempty pairs cancel as
well. Starting with one circle, each split or join is an oriented
pair of pants. Two splits leave three circles in genus zero, with
two empty traces in the surviving terms. A split and join leave
one circle in genus one. This distinguishes the flux and handle
contributions without assigning genus by inspection of a fitted
polynomial in rank.

The far row is weighted by $1/3$. Thus the result for $D_1^2$
is $-\mathrm i g^3\tau^2(N^2+6)/(3L^2)$ times
$\operatorname{Tr}(F[[X,Y],Z])$. This trace is
$-\tau C_{XYD}C_{DZF}$. The classical variation on the same jet
coefficient multiplies the desired coefficient by $-4g$.
The Ward equation gives $\mathrm i g^2\tau^3(N^2+6)/(12L^2)$,
as claimed.

[Exact computation](check.py) · [Receipt](checks.json)

~~~sh
python -B check.py | cmp - checks.json
~~~

The verifier expands the two holomorphic time moments through
bidegree $(16,16)$, tests the metric color identity by formal
cyclic words, and performs both rim contractions from the two
annuli for all twelve spinor assignments. The zero near row and
absence of extra products of traces are checked before using the
classical variation.

The [independent matrix calculation](../../../notes/reviews/2026-12-13-annular-handle.md)
gives a closed form for the two uncontracted color sums, with a
separate component test. The [all-order reconstruction](ward.md)
extends the displaced-source argument to every jet in the absolute
cyclic D3 algebra using the local bracket identity for existence.
