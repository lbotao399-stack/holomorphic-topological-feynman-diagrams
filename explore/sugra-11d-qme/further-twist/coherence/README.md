# The further twist on all nonzero field strengths

Take the flat minimal twist of eleven-dimensional supergravity
on $\mathbb C^5\times\mathbb R$ with cubic coupling $g\ne0$.
Let $f=F_0$ be the constant part of the total holomorphic field
strength $F=\partial\gamma$. The [single-chart quantum master
equation](../orders.md) extends to the ten opens $f_{ij}\ne0$
with **compatible homotopies on every intersection**, to all orders
in the loop parameter $\hbar$ and the fourth Chern coefficient
$\lambda$. There is no one-loop correction to the local interaction.

Use the classical interaction $I$, [unit curvature term](../../curvature-coupling/README.md#closing-the-vertex-under-the-cubic-differential)
$J$ and [seven-input term](../../curvature-coupling/third-order/constant-forms/ward.md)
$K$ with their density lifts. Put $u=\hbar^2$ and use order
$k=m+3n$ for $\lambda^m u^n$. As in the [two-loop calculation](../puncture.md),
the local terms use Laurent polynomials in the inverted coordinates
and formal dependence on the density fluctuation $\nu$.
Above $I$, use only differentiated vectors $X=\mu/(1-\nu)$,
closed field strengths and densities, modulo total derivatives.
The additional differential $d_\Delta$ below acts on polynomial
forms on the intersection simplices.

$$
 \begin{aligned}
 A&=I+\lambda J+\lambda^2 K+
 \sum_{\substack{m,n\ge0,\ m+3n\ge3\\
                    \mathrm{curvature\ and\ loop\ powers}}}
 \lambda^m u^n A_{m,n},\\
 0&=d_\Delta A+\mathcal F_u(A),\\
 \mathcal F_u(A)&=\tfrac12\{A,A\}
 +\sum_{\substack{r\ge1\\\mathrm{loop\ pairs}}}
       u^r\mathcal O_{2r}(A).
 \end{aligned}                                                    \tag{1}
$$
The braces are the local BV bracket and $\mathcal O_{2r}$
is the sum of the connected unrooted heat contacts with $2r$
loops. At simplex degree $p$ the correction has signed field
arity $3+2k-p$ and principal weight $10k-5$.

| Comparison with lower orders held fixed | Independent choices modulo the linearized equation |
|---|---|
| First order | The [curvature class](low.md) generates the field-strength group. |
| Orders two through four | None |
| Fifth order | One [global class](cohomology.md#the-frame-test) for each of $\lambda^5,\lambda^2\hbar^2$ |
| Every order above five | None |

The fifth-order difference is even, of total signed arity 13 and
weight 45. It restricts to a boundary on every chart. It uses the
[Metoki class](planar.md) of planar Hamiltonian fields. Each of
its two coefficients can be varied independently and extended
to every higher order. With $\lambda=0$ the possible orders
are multiples of three, so this ambiguity is absent altogether.
The table refers to the specified field-strength algebra.
[Allowing potential generators](potentials.md) changes the
first-order answer. The [full potential calculation](quantum.md)
gives a new third-order choice at $\lambda^3,\hbar^2$. Requiring
a quantum extension of $\int\nu$ fixes both third-order
coefficients and leaves the two fifth-order coefficients free.
[Scalar cohomology](scalar.md) and [integer pairing](verify/area7.log).

With undifferentiated vectors the [full classification](translations/)
gives two further choices at $\lambda^4,\lambda\hbar^2$. Either
nonzero coefficient obstructs the quantum homotopy for every
nonzero holomorphic translation. Both admit [holomorphic source
profiles](translations/profiles.md) to all orders. The first
[infinitesimal stabilizer](translations/stabilizer.md) has order
six. Its construction uses the [rank-one area map](translations/area.md)
from planar weight 24 to weight 22.

Ordinary gluing still fails for the bare two-loop term. At the
origin the graph and the curvature bracket give on the conserving
cycle
$$
 3\,483\,648\,\lambda^3-\frac{63g\hbar^2}{256\pi^{10}} .
$$
The [polynomial comparison](../../curvature-coupling/third-order/comparison.md)
requires $\lambda^3=g\hbar^2/(14\,155\,776\pi^{10})$ through
order three. The construction here leaves $\lambda,u$ independent
on the puncture. It does not establish higher-order regularity
at the origin.

## Differentiated vector representatives

First, $J,K$ can be taken in the indicated algebra. For the
five-field part of $J$ separate the numbers $w=1,3,5$ of
potentials. Its potential Euler derivative $E^a$ has only
field strengths in the other potential slots and differentiated
vectors by the [independent momentum test](../../curvature-coupling/third-order/constant-forms/ward.md#2-why-these-equations-imply-the-full-primitive-equation).
The exact-shift identity is $D_aE^a=0$ for total derivative
$D_a$. The cost is $5+5-(-2)=12$. The [positive-vector horizontal
bound](cohomology.md#removing-translations) in Koszul degree one
therefore gives $E^a=D_bH^{ba}$ with $H^{ba}=-H^{ab}$ and all
vectors still differentiated. Scale just the potentials. For
the corresponding term $J_w$,
$$
 wJ_w\equiv\gamma_a E^a\equiv-\tfrac12 F_{ba}H^{ba}
$$
modulo total derivatives. Use the
[scalar-free density lift](../../curvature-coupling/third-order/comparison.md#restoring-the-density-without-a-scalar-potential)
on this representative and on $K$. Thus
$Q_gJ=0$, $Q_g K=-\{J,J\}/2$. Tree variation by $I$ drops
the common transport after integration by parts, adding
multiplication by $\operatorname{div}X$. The potential gradient
drops out against the Euler identity. Two corrections contract
only $\mu$ against $\gamma$. At fixed density
$\delta X=\delta\mu/(1-\nu)$, so differentiating a contracted
slot cannot lower the order of any remaining $X$.

At loop number $l>0$, the [collision degrees](../../curvature-coupling/even-weights/tadpole/angular.md#contacts-and-closed-forms)
force $l$ even, $N=5l+2$ vertices and $E=6l+1$ edges.
Self-edges and univalent vertices give zero. In particular
$\beta D_a\mu^a$ must contract its $\mu$. Move that derivative
to the other endpoint. The [input derivative identity](../../curvature-coupling/even-weights/tadpole/angular.md#derivatives-and-the-quadratic-identity)
gives the divergence of the full polarized potential current,
which is zero also after the remaining variations.
There is no $\beta$ left to contract a density.
The second and third variations of the classical Chern term
on potential flags $\eta,\zeta,\chi$ are
$$
 g\int\eta\wedge\partial\zeta\wedge F,\qquad
 g\int\eta\wedge\partial\zeta\wedge\partial\chi .
$$
Only total field strengths remain externally.

A bare $X$ can now occur only at the classical vertex with
two $\mu$ slots and one $F$, divided by $2(1-\nu)$.
Exactly one $\mu$ and the potential are contracted, leaving
the whole factor $\mu/(1-\nu)=X$. This vertex is bivalent.
Ground a vertex of valence at least three, possible since
$2E-2N=2(l-1)>0$. Every such bivalent source momentum is
then independent.

For clarity here is the marked version of the
[unsourced vertex test](../../../../subject/foundations/reach/REACH.md).
Fix positive edge times. Write $K_t$ for the heat kernel and
$P_t=(d')^*K_t$ for the propagator integrand with free differential
$d'=d_{\mathbb R}+\bar\partial$. At zero source, integrate the
bivalent vertex first. The holomorphic test at this vertex is
constant in its relative coordinate. Transfer every holomorphic
edge derivative to an outside endpoint of the convolution.
Up to the common orientation sign,
$$
 P_s*P_t=((d')^*)^2K_{s+t}=0,\qquad
 K_s*P_t=P_s*K_t=P_{s+t}.
$$
The constant-coefficient adjoint squares to zero by the
anticommuting contractions. With the heat mark away from the
vertex the first equation applies. With the mark at it the
remaining propagators have degree $5(E-1)=6(N-2)$ on relative
coordinates. They all annihilate the [same relative vector](../../curvature-coupling/even-weights/tadpole/angular.md#contacts-and-closed-forms)
$H$, so this top product vanishes. A collapsed self-edge also
pulls back to zero. This is a Gaussian computation for polynomial
contact tests at positive cutoffs. The local limit is the one
in the [angular comparison](../../curvature-coupling/even-weights/tadpole/angular.md#convergence-and-the-heat-limit).
Equivalently use the cycle formula at each time. Holomorphic
edge derivatives insert harmonic currents, since pairs of
antiholomorphic coordinates and mixed real and antiholomorphic
coordinates have zero connected covariance.

Consequently the contact polynomial lies in each of the bivalent
source ideals. They involve disjoint blocks of variables, so
their intersection is their product. At least one derivative
lands on every remaining $X$ simultaneously. No pointwise
claim on arbitrary smooth external fields at positive heat
scale is needed.

## The compatible equation

On an ordered set of charts use polynomial differential forms
on its simplex, with coefficients on the corresponding intersection.
On every face impose equality to the restricted form for that
face. Use the exterior product on the simplex coefficients.
The field operations still act on integrated local functionals.
There is no multiplication of densities modulo derivatives.

With forms written first, on inputs $\alpha_i x_i$ of form
degrees $p_i$ and field parities $|x_i|$, an odd contact carries
the sign
$$
 (-1)^{\displaystyle
 \sum_{\substack{i\\\mathrm{inputs}}}p_i+
 \sum_{\substack{i<j\\\mathrm{ordered\ input\ pairs}}}|x_i|p_j}.
$$
Collect the forms and then move the odd operation past them.
For total-even $A$ this gives
$d_\Delta\mathcal F_u(A)=-\mathcal F'_u(A)d_\Delta A$.
The [signed heat identity](../../curvature-coupling/even-weights/tadpole/angular.md#derivatives-and-the-quadratic-identity)
therefore yields
$$
 (d_\Delta+\mathcal F'_u(A))(d_\Delta A+\mathcal F_u(A))=0 .
$$

Fix, for example, a common background with $f_{ij}=j-i$ for
$i<j$. It is the wedge of covectors with components $(1,1,1,1,1)$
and $(1,2,3,4,5)$, and belongs to every open. Expand in arbitrary
fluctuations including transverse ones. The [integrated injection](../rigidity.md#from-potentials-to-field-strengths)
and the [positive-vector injection](cohomology.md#removing-translations)
bring the identities back from potentials to the Laurent quotient.
Indeed the order-$k$ action, defect and next identity have
total arities $3+2k,4+2k,5+2k$ and common weight $10k-5$ by
[contact counting](../orders.md#2-contacts-in-the-field-strength-algebra).
At $k\ge3$ the action cost is $12k-2-p\ge25$.
If ordinary arity is zero the only action case is $k=3,p=9$,
of odd cost 25. Each monomial has a vector. Scaling just the
vectors at each vector count proves the same injection there.

Suppose (1) holds below order $k\ge3$. Take the coefficient of
$\lambda^m u^n$ in the residual, denoted $R_{m,n}$. The identity
just proved gives
$$
 (d_\Delta+Q_g)R_{m,n}=0.
$$
Integrate the top coefficient on each simplex to obtain the
linear map $R$ to alternating Čech cochains. Stokes gives
$\delta+(-1)^p Q_g$ there, with $\delta$ alternating restriction.
For the inverse on cohomology use Whitney extension $W$
and the polynomial simplex homotopy $h$,
$$
 RW=1,\qquad d_\Delta h+h d_\Delta=1-WR .
$$
Here $W$ in this formula acts on cochains.
For ordered vertices $i_0,\ldots,i_p$ and barycentric coordinates
$t_i$, the extension uses
$$
 p!\sum_{\substack{0\le j\le p\\\mathrm{omitted\ vertex}}}
 (-1)^j t_{i_j}\,
 dt_{i_0}\wedge\cdots\wedge\widehat{dt_{i_j}}\wedge\cdots\wedge dt_{i_p}.
$$
These are the face-compatible Whitney and Dupont maps
([polynomial contraction](https://arxiv.org/abs/1807.02517)).
They are linear and natural for coefficient restrictions.
The odd homotopy anticommutes with the extended $Q_g$.

By [(1) of the cohomology calculation](cohomology.md) there is a
Čech cochain $b$ with
$(\delta+(-1)^p Q_g)b=-R R_{m,n}$. Thus one can use
$$
 A_{m,n}=Wb-hR_{m,n},\qquad
 (d_\Delta+Q_g)A_{m,n}=-R_{m,n}.
$$
All higher contacts are computed on compatible forms themselves.
This proves (1) and keeps all powers of both parameters nonnegative.
A single vector, density or field strength uses at most $6k-1$
derivatives, since no letter
has negative cost and $2j-1,2j\le12k-2$ for the respective
orders $j$ in $X$ and $F,\nu$. In replacing $F$ by $\partial\gamma$
one must allow **$6k$** derivatives on the potential.

The first unequal coefficient of two solutions is closed for
$d_\Delta+Q_g$. An exact difference is removed by the formal
flow with an odd generator $H$ of that same parameter order,
$$
 \frac{dA(s)}{ds}=(d_\Delta+\mathcal F'_u(A(s)))H .
$$
The once-polarized signed identity proves preservation of (1),
as in the [chart flow](../orders.md#4-equivalence-and-locality).
At fixed parameter order the integration is triangular.
This gives the table by the [first-order calculation](low.md)
and (1) of the higher-order calculation. At fifth order adding
any closed difference preserves the equation through that order.
All later obstructions vanish by the same induction.
No quotient by stabilizers acting at earlier orders is assumed.

## Positive heat scale

At a common decomposable background, for compact smooth tests,
apply the [heat comparison](../../curvature-coupling/even-weights/tadpole/finite.md).
Simplex coefficients carry no spacetime differentials.
At fixed powers and $a$ external slots the graph bounds are
$N\le6a+5l-5$ unmarked and $N\le6a+5l-4$ marked.
A one-point contribution with edges must supply all six center
differentials from the single test. Its relative propagator
product would be top degree and annihilated by $H$.
Bare corrections have positive cost and therefore no constant
or linear term modulo derivatives. This preserves the background.

The simplex differential commutes with even heat propagation
and anticommutes with the odd heat contraction. On the exponential
it adds the propagation of $d_\Delta A$ to that of $\mathcal F_u(A)$.
They cancel. At scale $L>0$ the effective interaction obeys
$$
 (d'+d_\Delta)A[L]+\hbar\Delta_L A[L]
                  +\tfrac12\{A[L],A[L]\}_L=0 .
$$
Here $\Delta_L$ contracts the scale-$L$ heat kernel and the
bracket is the induced one. Faces and scale composition commute.
Odd-loop vanishing in (1) concerns the local holomorphic contacts.

## Independent checks

The marked check uses a theta graph with path lengths $4,4,5$.
All 13 control faces agree and are nonzero. Setting the momentum
to zero at any of the ten bivalent vertices kills every face,
with a chosen four-derivative multiplier nonzero in all cases.
For scaled incidence matrix $B$ the positive Laplacian is
$L=B^{\mathsf T}B$. The columns of $\operatorname{adj}(L) B^{\mathsf T}$
have outer-product sum $\det(L)\operatorname{adj}(L)$, so summing
the quadratic determinant evaluations implements the full real
covariance up to a common factor. The [replay](marked.py) uses
[1859 integer determinants](marked.log) of order 78.

The [simplex check](forms.py) verifies [2036 differential identities,
18378 faces, 45574 Leibniz signs and 161647 composition signs](forms.log).
The two scripts are independent AI checks. Use Python with
`python-flint` for the first.

~~~sh
python3 -B marked.py | cmp - marked.log
python3 -B forms.py | cmp - forms.log
~~~

[Planar chains](planar.md) · [independent rank checks](verify/).
