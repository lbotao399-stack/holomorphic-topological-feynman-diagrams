# Quantum master equation after the further twist of eleven-dimensional supergravity

Use the [flat model](README.md) on $\mathbb C^5\times\mathbb R$
with cubic coefficient $g\ne0$ and total field strength
$F=\partial\gamma$. On the chart $F_{12}\ne0$ the unrooted
holomorphic full-wedge equation admits a **formal solution to all
loop orders**. It needs no one-loop vertex. The coefficient
$\lambda$ of the [fourth Chern interaction](../curvature-coupling/README.md#closing-the-vertex-under-the-cubic-differential)
can be independent of the loop parameter $\hbar$, including
$\lambda=0$.

More precisely, let $I$ be the classical interaction, including the
holomorphic quadratic differential, $J$ the unit curvature vertex,
and $K$ the [seven-input correction](../curvature-coupling/third-order/constant-forms/ward.md)
with its [density lift](../curvature-coupling/third-order/comparison.md#restoring-the-density-without-a-scalar-potential).
Put $u=\hbar^2$. The even interaction
$$
 A=I+\lambda J+\lambda^2 K+
 \sum_{\substack{m,n\ge0,\ m+3n\ge3\\
                  \mathrm{curvature\ and\ loop\ powers}}}
      \lambda^m u^n A_{m,n}
$$
can be chosen to satisfy
$$
 \boxed{\displaystyle
 \mathcal F_u(A)=\tfrac12\{A,A\}
 +\sum_{\substack{r\ge1\\\mathrm{loop\ pairs}}}
 u^r\mathcal O_{2r}(A)=0 .}
 \tag{1}
$$
Here the braces are the local BV bracket and $\mathcal O_{2r}$
is the [connected heat contact](../curvature-coupling/even-weights/tadpole/angular.md)
with all Wick placements. At $k=m+3n$ the local corrections may
use at most $6k+2$ holomorphic derivatives on a single vector
or potential and $6k+1$ on a single field strength or density.
The coefficients are in the [Laurent algebra](rigidity.md) of
$X=\mu/(1-\nu),F,\nu$ at signed arity $3+2k$ and principal weight
$10k-5$. In this class the solutions are equivalent by the
flows below. The curvature term itself becomes a tree boundary.

This statement is local in field space. In particular it gives
a positive-scale solution in fluctuations at
$f=t_*\,dz_1\wedge dz_2$, $t_*\ne0$, without moving this vacuum.
At $F=0$ the bare two-loop obstruction is
[nonzero](../collaboration/current_complex/README.md#nonzero-integrated-order-g-obstruction-on-the-three-plus-six-cycle).
The [calibration at the origin](../curvature-coupling/third-order/comparison.md)
remains necessary there with the specified lower vertices.

## 1. The vertices on the chart

Use signed arity $D$ and weight $W$ from [rigidity](rigidity.md).
An undifferentiated potential $\gamma$ has $(D,W)=(1,-3)$
and the scalar $\beta$ has $(2,-5)$. A holomorphic derivative
raises $W$ by two. The source terms of $I$ all have $(3,-5)$.
The tree action on $X,F,\nu$ is the [differential $Q_g$](README.md#1-the-two-gradings-and-the-descent).

First one may take **all** of $J$ in field strengths. For its
five-field part the potential and vector Euler derivatives have
only field strengths in the remaining potential slots by
[exact-shift invariance with independent momenta](../curvature-coupling/third-order/constant-forms/ward.md#2-why-these-equations-imply-the-full-primitive-equation).
The higher density terms already have such representatives
by the scalar-free lift. Write $E^a$ for the potential Euler
derivative of $J$. It satisfies $D_aE^a=0$ and has auxiliary cost
$5+5-(-2)=12$. By the [horizontal bound](rigidity.md#from-potentials-to-field-strengths)
in exterior degree one, $E^a=D_b H^{ba}$ for a skew tensor
$H^{ba}$, even before localization. At fixed $\nu$ homogeneous
variation now gives
$$
 5J\equiv X^a\frac{\delta J}{\delta X^a}+\gamma_a E^a
       \equiv X^a\frac{\delta J}{\delta X^a}-\tfrac12 F_{ba}H^{ba}.
$$
We write integrated densities modulo total derivatives throughout.
Similarly $K$ already uses field strengths.
The [two lower equations](../curvature-coupling/third-order/comparison.md#which-orders-of-the-master-equation-vanish)
are
$$
 Q_gJ=0,\qquad Q_g K=-\tfrac12\{J,J\}.
$$
They hold in field strengths by the integration injection in
[rigidity](rigidity.md#from-potentials-to-field-strengths). Thus
$J=Q_g H$ there for an odd $H$ by (1) of that calculation at $k=1$.

The only exceptional potential interaction is the classical cubic
$\frac g6\int\gamma\wedge F\wedge F$. Its Euler derivative is
$g F\wedge F/2$. For fluctuations with $F=f+\partial\gamma$
integrate this derivative along the segment of potentials starting
at zero. Since $f\wedge f=0$, the shifted cubic and quadratic
terms are
$$
 g\int\left(
 \tfrac16\gamma\wedge\partial\gamma\wedge\partial\gamma+
 \tfrac12\gamma\wedge f\wedge\partial\gamma\right).
$$
In the other tree terms substitute the total $F$ directly.
The shift preserves the tree equation. Its Euler identity is the
original one evaluated at a potential with the additional constant
field strength, since all Euler derivatives of $I$ are independent
of undifferentiated $\gamma$. A density with zero Euler derivatives
in the fluctuation potentials is constant modulo derivatives by
homogeneous scaling at each fluctuation order. The odd tree
equation has no constant.

## 2. Contacts in the field-strength algebra

For a positive-loop contact there are $10r+2$ vertices and $12r+1$
edges. Every vertex has at least two incident flags by the
[degree bound on the complementary set](../curvature-coupling/even-weights/tadpole/angular.md#contacts-and-closed-forms).
Hence $\beta D_a\mu^a$ leaves no external $\beta$. In a tree
bracket of $I$ with a correction the gradient of $\beta$ drops
out against the divergence-free potential Euler derivative.
Brackets between corrections use only the $\mu,\gamma$ contractions.

At the exceptional cubic, the second and third variations on
potential flags $\eta,\zeta,\chi$ are
$$
 g\int\eta\wedge\partial\zeta\wedge F,\qquad
 g\int\eta\wedge\partial\zeta\wedge\partial\chi.
$$
These are symmetric after integration by parts. They apply with
the total $F$ on the shifted background as well. Integration by
parts at a contracted flag is allowed by the
[input derivative identity](../curvature-coupling/even-weights/tadpole/angular.md#derivatives-and-the-quadratic-identity).
Thus every positive-loop output is in field strengths. At other
vertices take ordinary polarized variations in the canonical
fields and use the chain rule on $t^{-1}$, $t=F_{12}$, and
on $(1-\nu)^{-1}$.

For a fixed graph the number of variations is finite. The
holomorphic Taylor degree used by its contact is $10r$ plus
the order of derivatives on its contracted flags. The Taylor
operators on all remaining coefficients are total derivatives.
Hence these formulas define Laurent outputs and commute with
Taylor expansion at $f$. At fixed density count there are only
finitely many possible input density counts, bounded by the
output count plus the number of contracted slots. Formal expansion
in fluctuations likewise uses only finitely many input arities at
each output arity.

A contraction removes ordinary degree two and adds five to
principal weight, in either canonical pair. Derivatives on
contracted slots transfer to the output. At a $2r$-loop contact
with sum of input orders $k-3r$ the output therefore has
$$
 \begin{aligned}
 D&=3(10r+2)+2(k-3r)-2(12r+1)=4+2k,\\
 W&=-5(10r+2)+10(k-3r)+5(12r+1)+20r=10k-5 .
 \end{aligned}
$$
This includes the bracket at $r=0$. Odd loop numbers give zero
for the local holomorphic contacts by reflection of the real
coordinate. The flat heat operations preserve the compact
subgroup $S(U(2)\times U(3))$ and translations.

## 3. Induction and the first mixed coefficients

Suppose $A_{<k}$ solves (1) through order $k-1$. For $m+3n=k$
take the indicated coefficient
$$
 R_{m,n}=[\lambda^m u^n]\mathcal F_u(A_{<k}).
$$
In potential fluctuations the [signed contact identity](../curvature-coupling/even-weights/tadpole/angular.md#derivatives-and-the-quadratic-identity)
is $\mathcal F'_u(A)\mathcal F_u(A)=0$. At order $k$ every
lower residual vanishes, hence $Q_g R_{m,n}\equiv0$ there.
This density has $D=5+2k$ and $D+W=12k$. The integration
injection proves the same equation in the Laurent algebra.
The second vanishing in [rigidity](rigidity.md) yields an even
solution of
$$
 Q_g A_{m,n}=-R_{m,n}.
$$
One can average it over the compact subgroup. All nonlinear
occurrences of this correction enter later orders. This proves
(1) inductively, using only nonnegative powers of $u,\lambda$.

For example, put $B=-A_{0,1}$ and $\mathcal O_g=\mathcal O_2(I)$.
The two independent order-three equations and both order-four
equations are
$$
 \begin{aligned}
 Q_g B &=\mathcal O_g,&
 Q_g A_{3,0}&=-\{J,K\},\\
 Q_g A_{1,1}&=\{J,B\}-\mathcal O'_2(I)J,&
 Q_g A_{4,0}&=-\{J,A_{3,0}\}-\tfrac12\{K,K\}.
 \end{aligned}
$$
The derivative $\mathcal O'_2(I)J$ marks one of twelve vertices,
so on labelled inputs its coefficient is $12/12!=1/11!$.
At four loops with $\lambda=0$,
$$
 Q_g A_{0,2}=-\mathcal O_4(I)+\mathcal O'_2(I)B-\tfrac12\{B,B\}.
$$
In particular the vanishing result concerns the complete residual
and does not require any one of these three contributions to
vanish separately. The original five theta integrals still give
$-63g/(256\pi^{10})$ on the [conserving test](recursion.md#4-a-coefficient-fixed-by-the-graph).
For the formal two-loop choice starting at ten fluctuations that
test fixes the converted coefficient $63g/(256t_*\pi^{10})$.
The Laurent construction does not impose that extra choice
of representative.

## 4. Equivalence and locality

Compare two solutions in the specified Laurent degrees.
Their first difference is $Q_g$-closed. By the first vanishing
in [rigidity](rigidity.md) it equals $Q_g H$ in that order,
where the odd generator $H$ includes the corresponding parameter
monomial. Use the formal path with parameter $s$
$$
 \frac{d A(s)}{ds}=\mathcal F'_u(A(s))H .
$$
Here the derivative on an odd input uses the graded Wick signs,
with tree term $\{A(s),H\}$. Polarize the signed contact
identity once in $H$. It expresses $\mathcal F'_u(A)^2 H$
as a term linear in $\mathcal F_u(A)$ with the other input $H$.
Thus the derivative of the residual is homogeneous in the
residual and the flow preserves (1). This argument can be made
in potential fluctuations and passed through the same integration
injection. Each generator has positive parameter order, so the
flow is polynomial in $s$ at fixed order by triangular integration.
At $s=1$ it corrects the first difference without changing lower
orders. Iteration gives equivalence in the formal filtration.
In particular taking the solution at $\lambda=0$ as constant
in $\lambda$ proves the asserted local redundancy of the curvature
coupling in this class.

An action correction has auxiliary cost $12k-2$. Only the five
odd undifferentiated vectors have negative cost, each $-1$.
Consequently an order-$l$ vector satisfies $2l-1\le12k+3$,
and a two-form or density $2l\le12k+3$. This gives the stated
jet bounds. The generators have still smaller cost $12k-3$.
No inverse momentum occurs.

The undifferentiated background has cost zero. A constant or
linear correction after the shift therefore vanishes modulo
derivatives. In fact for the invariant choice even the quadratic
corrections vanish in potential fluctuations. At this background
$SU(2)\times SU(3)$ still acts, hence so does its complexification
on polynomial symbols. On the open set of one independent
momentum with both blocks nonzero, take it to $dz_1+dz_3$.
The covector weights $(1,-1,1,0,-1)$ give this momentum weight
one. Each of the two undifferentiated $X,F,\nu$ polarizations
has weight at least $-2$. A quadratic correction with $v$ vector
letters would have
$$
  \frac{12k-2+v}{2}\ge5
$$
momentum factors even before writing fluctuating $F$ as
$\partial\gamma$. Invariance forces zero. This test applies to
a representative averaged before imposing the form constraints.
Polynomiality extends the identity to all momenta.

## 5. Positive heat scale

Apply the [marked heat comparison](../curvature-coupling/even-weights/tadpole/finite.md)
to the shifted solution, taking compactly supported smooth tests.
There are extra quadratic vertices already in $I$. To check
finiteness independently of their contractions, let $N$ count
vertices, $l$ graph loops and $a$ external slots. The
$N+l-1$ unmarked propagators give five component differentials
each and the tests at most $6a$. Integration requires $6N$.
With one heat mark the available degree increases by one. Thus
$$
 N\le6a+5l-5\quad\text{unmarked},\qquad
 N\le6a+5l-4\quad\text{with one mark}.
$$
Valences sum to $2(N+l-1)+a$. This bounds the entire expansion
at fixed external arity and fixed powers of $\lambda,\hbar$.
The Taylor, collision and Gaussian estimates in the comparison
apply graph by graph. The only one-point effective contributions
with edges would have to take all six center differentials from
the one test. The remaining relative edge product would have
to be top degree, impossible because the differentiated propagators
annihilate the common relative radial and rotation vector $H$
of the [link calculation](../curvature-coupling/even-weights/tadpole/angular.md#contacts-and-closed-forms).
The bare first variation at the background is zero as well.

With $d'=d_{\mathbb R}+\bar\partial$, scale-$L$ heat contraction
$\Delta_L$ and induced bracket $\{-,-\}_L$, the connected
effective interaction $A[L]$ satisfies for all $L>0$
$$
 d'A[L]+\hbar\Delta_L A[L]+\tfrac12\{A[L],A[L]\}_L=0 .
$$
The odd-loop reflection statement used in (1) concerns local
holomorphic contacts. General effective vertices on smooth tests
can have odd powers of $\hbar$. The construction is for the
flat further twist at fixed nonzero $g$. Neither removal of the
Laurent denominators nor quantization of untwisted supergravity
follows from it.

[Degree replay](orders.py) · [log](orders.log) · [two-loop coefficient](pairing.log).
Run `python3 -B orders.py | diff - orders.log` here.
