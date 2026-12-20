# Translation symmetry in further-twisted eleven-dimensional supergravity

On the [punctured space](../README.md) of constant field
strengths $f=(\partial\gamma)_0\ne0$, allow undifferentiated
vectors $X=\mu/(1-\nu)$ as well as all other potential jets.
Keep the cubic coupling $g\ne0$ fixed. Use the [compatible local
master equation](../quantum.md) on all intersections, its
polynomial simplex forms and the same nonnegative powers of
the curvature parameter $\lambda$ and of $u=\hbar^2$.
For $\lambda^m u^n$ call $k=m+3n$ its order. The classical
interaction is $I$ and all flows have positive order.

There are **six independent scalar choices** for solutions
starting at $I$. One may prescribe the usual first terms
$\lambda J+\lambda^2K$ without changing the list.
The coordinates below use fixed linear splittings. The
third-order coefficients are measured from a field-strength
solution and the fourth-order ones from a solution with
differentiated vectors.

| Order | Independent monomials | Physical test |
|---:|---|---|
| 3 | $\lambda^3,\ \hbar^2$ | Must vanish for a quantum extension of the volume $\int\nu$ |
| 4 | $\lambda^4,\ \lambda\hbar^2$ | Must vanish for a quantum Hamiltonian homotopy for even one nonzero holomorphic translation |
| 5 | $\lambda^5,\ \lambda^2\hbar^2$ | Unrestricted by both tests |

Each test is necessary and sufficient. Both can be imposed
simultaneously. Only order four admits [arbitrary holomorphic
coefficients](profiles.md) as a first nontrivial infinitesimal
coupling. Its full source equation has a local solution to every
order, including the transformation under a divergence of the
source. The [infinitesimal stabilizers](stabilizer.md) first
occur at order six. At $\lambda=0$ there is one volume-preserving
equivalence class and a nontrivial stabilizer starting at $\hbar^4$.

These are statements about compatible local functionals in the
minimal twist after localization. For the classical inner action
see [Raghavendran–Saberi–Williams, §§3–4](https://arxiv.org/abs/2111.03049)
and the quantization question of
[Hahner–Paquette–Raghavendran, §4.3.2](https://arxiv.org/abs/2506.02246).
Only the specified Hamiltonians are tested here. This gives no
positive-scale Ward identity or quantization of the entire
residual super-Poincaré algebra.

## Solutions and flows

For the local BV bracket and connected heat contacts write
$$
 \begin{aligned}
 \mathcal F_u(A)&=\tfrac12\{A,A\}+
 \sum_{\substack{r\ge1\\\mathrm{loop\ pairs}}}
       u^r\mathcal O_{2r}(A),\\
 R(A)&=d_\Delta A+\mathcal F_u(A),\qquad
 D_A=d_\Delta+\mathcal F'_u(A).
 \end{aligned}
$$
Here $d_\Delta$ differentiates the simplex forms. The
[contact identity](../quantum.md#closure-under-the-heat-contacts)
gives $D_A R(A)=0$ and $D_A^2=0$ on solutions. Its Laurent
argument applies to all vectors. At fixed density count and
parameter order the contacts use finitely many derivatives of
jet coefficients. The translation resolution uses all total
derivatives and odd weights. In particular no integration
injection at zero weight is assumed.

For the [classical differential](groups.md) $D=d_\Delta+Q_g$
the defect groups vanish at every positive order. Subtract
a $D$-primitive of the first error and iterate. At any one
order a closed addition preserves the equation through that
order, and an exact one is realized by an odd generator $H$
through $\partial_s A=D_A H$. The only action groups are
the three lines in the table. Both of the first two terms can
be removed by the [differentiated-vector flows](../quantum.md#formal-solutions-and-equivalence)
if already prescribed. For arbitrary solutions one can also
match to those prescribed terms by unrestricted flows.

To check independence, two equivalent solutions agreeing below
some order $k\le5$ have exact difference there. Apply the
[interval argument](../quantum.md#formal-solutions-and-equivalence),
making each lower generator constant in the flow variable at its
leading order and subtracting a $D_A$-boundary. All generator
groups strictly below $k$ vanish. The first nonzero generator
group at six cannot identify any listed choice. After order five
all action groups vanish, so matching the listed choices
suffices for equivalence. In particular normalization to zero
at orders one and two leaves a differentiated representative
available through order three. At order four its reference
correction may be taken zero, since with these lower orders
the residual has no fourth-order term.

## Ordinary translations and their inner action

Let $D_i$ be the total holomorphic derivative in a coordinate
direction and put $\rho=1-\nu$. The Hamiltonian
$T_i=\int\rho\gamma_i$ has the odd insertion
$\mathcal I_i$ as its BV action. It differentiates the constant
vector at fixed $\gamma,\nu,\beta'=\beta+X^a\gamma_a$.
The ordinary translation Hamiltonian is
$$
 P_i=\mathcal I_i I=\int(\mu^aD_i\gamma_a+\beta D_i\nu).
$$
By the [univalent and unsourced bivalent tests](../README.md#differentiated-vector-representatives)
positive-loop contacts with either input vanish. Hence
$$
 D_A T_i=\mathcal I_i A .
$$
The Hamiltonian $P_i$ is central in these integrated operations,
since its tree action is a total derivative. In particular every
solution considered is invariant under ordinary translations.

For a fixed nonzero constant vector $v$ with components $v^i$,
the following are equivalent.

1. There exists an even $\widehat T$ reducing to $v^i T_i$ at
   order zero with $D_A\widehat T=v^iP_i$.
2. Both fourth-order coordinates vanish.
3. The action is equivalent to one with differentiated vectors
   in its corrections.
4. All five directions extend at once. With independent even
   constants $t^i$ there is a formal family starting at $A$
   when $t=0$, reducing to $I+t^iT_i$ at order zero and
   satisfying $R(A(t))=t^iP_i$.

In fact, for a differentiated representative $A_*$ the family
is exactly $A_*+t^iT_i$. The brackets of two $T$'s vanish.
Flowing this family transports the equation because polarization
with an odd parameter on the left gives
$\partial_s R=D_A^2H=\mathcal F''_u(A)(H,R)$,
and every term with $P_i$ vanishes. This also
transports the linear equation alone by using square-zero $t$.
The weight at order $k$ and source degree $l$ is $10k-5+2l$,
always odd. Differentiation of the family proves the first
condition.

Conversely choose a differentiated solution matching $A$ through
order three, up to flows, by the table. In the homotopy equation
at order $k$ only terms of arity $1+2k$ and weight $10k-3$
can contribute. In [(1) of the group calculation](groups.md#exterior-degree)
only exterior degree one is available. Its absolute degrees
are exactly $(2+2k,10k-5)$, the exterior-zero generator groups.
They vanish through order three. Remove earlier corrections to
$\widehat T$ in order by subtracting $D_A$-exact terms.
If the fourth-order difference is $C$ at either monomial, its
remaining equation is
$$
 D\widehat T_{m,n}=-v^i\mathcal I_i C.
$$
The right side represents $-v^i\tau_i[C]$, nonzero for every
$v\ne0$ if $[C]\ne0$. Thus both differences vanish. They can
then be removed. Match the two fifth-order choices inside the
differentiated subcomplex, whose inclusion is onto there.
Every further difference is exact. This proves the equivalences.

## Volume and the origin

Choose the same first two terms $\lambda J+\lambda^2 K$ for
the action and a field-strength reference. The
[volume obstruction](../quantum.md#the-volume-test) already
allowed unrestricted corrections to the observable. Its two
third-order tests are unchanged. Conversely if they vanish,
both fourth-order differences are represented in **unrestricted
field strengths** by the [absolute calculation](groups.md).
They extend there even with the prescribed $J,K$, by the
[source construction](profiles.md) specialized to constants.
Its source-free background can already carry the two fifth-order
choices. Holding the fourth-order parameters fixed, a change of
the background at order five cannot affect any source term
through that order, since each source contributes four.
Thus all remaining action classes can be matched in field
strengths. The linear $V=\int\nu$ is then closed exactly. One
can add an arbitrary formal multiple of $V$ and transport the
whole family as in the [volume proof](../quantum.md#a-finite-change-of-the-volume-coefficient).
If the fourth-order parameters vanish too, a single
differentiated field-strength representative has both properties.

There is a consequence for a possible regular solution at $f=0$.
Use the [calibrated interaction](../../../curvature-coupling/third-order/comparison.md)
through order three, including its differentiated representative
$-\hbar^2 B$. In the branch
$$
 u=\frac{14\,155\,776\pi^{10}}{g}\lambda^3
$$
use $\lambda$ as the one remaining parameter. The same graded
proof applies, now with one monomial at each order.
On the puncture a differentiated continuation through order four
exists with **these** lower terms. If a polynomial continuation
through four exists, its insertion $\mathcal I_i A_4$ is a
polynomial $D$-cocycle since the lower insertions give only $P_i$.
Subtracting the differentiated continuation leaves the same
insertion. A nonzero fourth-order class would contradict the
[polynomial test](groups.md#test-at-the-origin) on this insertion.
Consequently any all-order polynomial continuation with those
lower terms restricts to the branch admitting all five inner
translations. This excludes the extra fourth-order parameter
from that continuation. Existence of an order-four polynomial
primitive at the origin remains open.

[Groups and the product between orders four and five](groups.md) ·
[area ranks and independent tests](area.md) ·
[space-dependent couplings](profiles.md) ·
[generators](stabilizer.md).
