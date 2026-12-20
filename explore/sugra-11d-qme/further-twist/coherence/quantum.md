# A two-loop choice detected by the volume observable

Use the flat eleven-dimensional [compatible master equation](README.md)
on the ten opens $f_{ij}\ne0$ for the total holomorphic field
strength $f=(\partial\gamma)_0$. Fix the cubic coupling $g\ne0$.
In the corrections allow the [original potentials](scalar.md)
in the coordinates $\beta'=\beta+X^a\gamma_a$, $\gamma$,
density fluctuation $\nu$ and differentiated $X=\mu/(1-\nu)$.
Use the same local heat contacts and the formal density completion.

For the tree action $I$, write $u=\hbar^2$ for the loop pair
parameter and $\lambda$ for the curvature parameter. Use order
$k=m+3n$ for $\lambda^m u^n$. Keep the parameters fixed under
equivalence and use only flows of positive order. Then the
formal local solutions starting at $I$ have the following
independent choices after fixing representatives at earlier orders.

| Order | Parameter monomials with a free coefficient | Detection on the plane |
|---:|---|---|
| 3 | $\lambda^3,\ \hbar^2$ | Scalar potential times the [Gelfand–Kalinin–Fuks class](scalar.md) |
| 5 | $\lambda^5,\ \lambda^2\hbar^2$ | [Metoki class](planar.md) with the linear degree-three factor |

There is one scalar choice for each listed monomial and none
elsewhere. The coordinates depend on linear splittings. Every
choice extends to all orders. The same holds with the first two
orders prescribed as the [unit curvature term and its correction](README.md#differentiated-vector-representatives)
$\lambda J+\lambda^2K$. The first-order term itself is removable
by a flow. Neither nonzero difference class can be detected on
one chart.

The volume observable admits quantum corrections precisely on
the family represented by [field-strength solutions](README.md).
This fixes **both** third-order coefficients and leaves both
fifth-order coefficients free. At $\lambda=0$ it selects exactly
one equivalence class. The distinguishing obstruction already
occurs at $\hbar^2$.

## Closure under the heat contacts

Write $A$ for the interaction and put
$$
 R(A)=d_\Delta A+\mathcal F_u(A),\qquad
 D_A=d_\Delta+\mathcal F'_u(A),\qquad
 \mathcal F_u(A)=\tfrac12\{A,A\}+
 \sum_{\substack{r\ge1\\\mathrm{loop\ pairs}}}
 u^r\mathcal O_{2r}(A) .
$$
Here $d_\Delta$ is the simplex differential, the braces are the
local BV bracket, and $\mathcal O_{2r}$ is the sum of connected
unrooted heat contacts with $2r$ loops. At order $k$ the total
signed arities of generator, action and defect are respectively
$2+2k,3+2k,4+2k$, counting simplex degree. Their common weight
is $10k-5$. Indeed either contraction removes two units of
arity and removes weight $-5$ before transfer of derivatives.
There are $10r+2$ vertices, $12r+1$ contractions and $10r$ new
derivatives in the [contact count](../orders.md#2-contacts-in-the-field-strength-algebra).
Both the tree bracket and all polarized contacts have these
degrees, with the corresponding arity shifts for distinguished
inputs.

For the insertions $\mathcal I_i$ of the [translation comparison](scalar.md#translation-comparison)
use $\rho=1-\nu$ and the coordinate basis $(e_i)^a$. Their
canonical components are
$$
 \mathcal I_i\mu^a=\rho(e_i)^a,\quad
 \mathcal I_i\beta=-\gamma_i,\quad
 \mathcal I_i\nu=\mathcal I_i\gamma=0.
$$
These are the affine Hamiltonian variations of $\int\rho\gamma_i$
in the [source bracket convention](../../curvature-coupling/even-weights/tadpole/README.md).
The linear part therefore preserves the inverse pairing. Explicitly,
on the possible mixed pair $\mu^j,\beta$ the two terms from
$\rho$ and $-\gamma_i$ cancel. Derivatives of each field transform
by that same linear part. The constant part acts only on uncontracted
slots. Hence the full Wick sum, including both endpoint orientations,
obeys the insertion identity with the graded signs. The scalar
heat kernels and their spacetime derivatives commute with this
linear action. The [two-endpoint calculation](verify/wick_insertions.py)
tests 1296 monomials separately for affine and linear insertions.
Keeping only one orientation fails on 567 of them in each case.
[Replay](verify/wick_insertions.log)

On corrections these insertions vanish. On $I$, with $D_a$
the total derivative and $F=\partial\gamma$, direct substitution
gives
$$
 \mathcal I_i I
 =\int(-\gamma_iD_a\mu^a-\beta D_i\rho+\mu^a F_{ia})
 =\int(\mu^aD_i\gamma_a+\beta D_i\nu).
$$
Its tree action is a total translation. In a positive-loop
contact it gives a bivalent vertex with no external source,
which vanishes by the [marked convolution calculation](README.md#differentiated-vector-representatives).
The outputs thus lie in the joint kernel in the integrated
quotient. By the translation comparison they have representatives
in the prescribed jets, compatible under restriction. The same
argument applies to the polarized operations on the generators.

For clarity the [polynomial contact identities](../../curvature-coupling/even-weights/tadpole/angular.md#derivatives-and-the-quadratic-identity)
extend to these Laurent potentials as follows. Fix parameter
orders and output density count. Each contraction removes at
most one density, so only finitely many input counts occur.
At a fixed graph the Euler derivatives of an identity involve
only finitely many partial derivatives of its coefficient
functions on finite jet space. Match this finite list at any
ordinary jet with all required denominators nonzero by Taylor
polynomials, retaining the odd variables algebraically.
The polynomial identities force all these Euler derivatives
to vanish identically on each intersection.

If $L$ is the residual density, integration by parts now gives
$\delta L=d_H B$ with $\delta$ the vertical differential and
$d_H$ the spatial differential. This supplies the first step
of the [vertical descent](potentials.md#passing-to-integrated-potentials)
in spatial degree five. All subsequent steps have spatial
degree below five. At odd weight the same Euler contraction
makes $L$ a divergence. This also proves independence of
divergence representatives. A constant substitution for $f$
alone would fail to commute with total derivatives on
undifferentiated $\gamma$. The argument uses no such shift.

## Formal solutions and equivalence

With simplex forms first the [signed identity](README.md#the-compatible-equation)
is $D_AR(A)=0$. On a solution $R(A)=0$, polarization gives
$D_A^2=0$. If the equation holds below order $k$, its order-$k$
error is closed under $d_\Delta+Q_g$. The defect groups in
[(1)](scalar.md) vanish, so subtract a primitive at this order.
One may pass between simplex forms and alternating Čech cochains
for this linear step using Whitney extension and the simplex
homotopy. Differences at the same order are precisely the
action groups modulo boundaries. Integrate the flow
$$
 \partial_s A(s)=D_{A(s)}H(s)
$$
for a total-odd generator $H(s)$ of positive parameter order.
The polarized identity preserves the equation. The recursion
in orders is triangular, so an exact leading difference can be
removed. It remains to rule out identifications by lower-order
generators.

Take a path between two solutions and let $j$ be the least
order in its generator. Regard $A(s)+ds\,H(s)$ as a solution
with the extra interval differential. Use an auxiliary flow in
$t$ generated by the $ds$-independent element
$$
 K(s)=-\int_0^s H_j(v)\,dv+s\int_0^1 H_j(v)\,dv
$$
formed from the initial order-$j$ generator. Here $K(s)$
denotes only this auxiliary generator. The endpoints stay fixed. The coefficient of $ds$ in this flow obeys
$$
 \partial_t H=\partial_s K-\mathcal F''_u(A)(H,K).
$$
Here $\mathcal F''_u$ is the graded symmetric odd Taylor
coefficient. On two odd slots its tree part is $-\{H,K\}$.
The last term starts at order $2j$, so at $t=1$ the leading
generator is the constant average. If the endpoints agree
through order $j$, this average is closed for $d_\Delta+Q_g$.
By generator vanishing in (1) it equals $(d_\Delta+Q_g)L_j$.
Subtract $D_{A(s)}L_j$ from $H(s)$. This leaves the path
unchanged by $D_{A(s)}^2=0$ and raises its least generator order.
Iterate to the first unequal order. The endpoint difference there
must be exact. This argument also works for concatenated paths
by piecewise integration. It proves the stated independence
of the choices under the specified equivalence.

## The volume test

Use the [linear volume observable](../../curvature-coupling/even-weights/volume.md#strict-restriction-and-the-inserted-slot)
$V=\int\nu$ with the sign for which $b=\{V,-\}$ sends the
undifferentiated scalar $\beta_0$ to one. The odd derivation $b$
kills the other generators, including derivatives of $\beta$.
It anticommutes with $Q_g$ and with the five insertions. Its
degree shifts are $(-2,5)$ in arity and principal weight.

Compute the observable equation in **unrestricted integrated
potentials**, so ordinary total derivatives vanish. This choice
matters already for $V$. At tree level its variation is the
integral of $D_a\mu^a$. In the quotient requiring differentiated
vectors even in divergence witnesses, the transport formula
would leave $D_aX^a$ from
$(1-\nu)D_aX^a+\nu D_aX^a$. Its elementary primitive uses $X_0$.
The action and flow generators still use the differentiated
vector complex.

Let $A_*$ be any field-strength solution with first two terms
$\lambda J+\lambda^2 K$. Then $D_{A_*}V=0$ exactly. Indeed $bI$
is a divergence, the corrections contain no scalar potential,
and contacts with a linear vertex vanish at positive loop number.
For another solution $A$ with the same first two terms write
$$
 A-A_*=\lambda^3 C_{3,0}+u C_{0,1}
            +\text{orders at least four}.
$$
Each $C$ here is closed for $D=d_\Delta+Q_g$. Its class is
independent of the chosen field-strength reference at this order.

The class of $bC$ has total integrated arity seven and weight
thirty. Under [(2) of the scalar calculation](scalar.md#translation-comparison)
it is the image, up to orientation, of the $\beta_0$ coefficient
in $A^{12}_{20}$ in the notation of (3) there. The scalar
projection at order three is an isomorphism onto that line.
The only possible kernel on returning to potentials is
$\kappa A^9_{25}$, zero by acyclicity of planar weight ten.
Thus even with unrestricted observable corrections,
$$
 [bC]=0\quad\Longleftrightarrow\quad[C]=0 .                     \tag{2}
$$

Seek a compatible observable $\widehat V$ with constant term $V$
and $D_A\widehat V=0$. Only its component of total arity $2k$
and weight $10k$ at each order $k$ can affect the indicated
equations, by the contact counts. Write $V_{m,n}$ for its
coefficient at $\lambda^m u^n$. The equation at $u$ is
$$
 D V_{0,1}=-b C_{0,1}.
$$
For the curvature terms, write $B_1=\{J,-\}$ and $B_2=\{K,-\}$.
The first three equations give
$$
 \begin{aligned}
 DV_{1,0}&=0,\qquad DV_{2,0}=-B_1 V_{1,0},\\
 DV_{3,0}&=-b C_{3,0}-B_1 V_{2,0}-B_2 V_{1,0}.
 \end{aligned}
$$
The lower observable coefficients cannot cancel the scalar
class. To see this take odd generators $H_1,H_2$ with
$$
 DH_1=J,\qquad DH_2=K+\tfrac12\{H_1,J\}.
$$
The right sides are closed by $DK=-\{J,J\}/2$ and Jacobi,
and exact by [(1)](scalar.md). For $T=\{H_1,-\}$,
$S=\{H_2,-\}$ the commutators are
$$
 [D,T]=B_1,\qquad [D,S]=B_2+\tfrac12[T,B_1].
$$
Hence
$$
 \begin{aligned}
 D\big(TV_{2,0}+\tfrac12 T^2 V_{1,0}+S V_{1,0}\big)
 &=B_1V_{2,0}+
 \left(-TB_1+\tfrac12(B_1T+TB_1)+B_2+\tfrac12[T,B_1]\right)V_{1,0}\\
 &=B_1V_{2,0}+B_2V_{1,0}.
 \end{aligned}
$$
Together with (2) this proves necessity in
$$
 \boxed{\ \exists\,\widehat V,\quad
 \widehat V|_{\lambda=u=0}=V,\quad D_A\widehat V=0
 \quad\Longleftrightarrow\quad [C_{3,0}]=[C_{0,1}]=0.\ }        \tag{3}
$$

For sufficiency match $A$ to a field-strength solution by flows
starting at order three. Exact differences through order four
are removable. At order five both differences can be matched
by changing the field-strength coefficients, since their
inclusion is onto by (3) of the scalar calculation at that
order. All subsequent differences are removable. Transport $V$
along the inverse flows by taking the coefficient of a formal
even square-zero parameter $\epsilon$ in the flow starting at
$A_*+\epsilon V$ with the matched choice of $A_*$. The linear
part of the equation is exactly $D_A\widehat V=0$. All new
observable coefficients have weight at least thirty, so the
same horizontal argument applies.

One can also start with arbitrary first and second orders and
flow to the specified $J,K$ before testing (3). For transport
of the observable in order one, weight ten, only the tree
operation occurs. The identity there follows directly from
$bQ_g+Q_g b=0$ and $bI$ being a divergence. At every higher
order the weight exceeds ten. Thus existence of the observable
is invariant under these flows.

## A finite change of the volume coefficient

The linear test is also sufficient for an extension to **all
powers** of an independent formal volume coefficient $\tau$.
Require the term of order zero in $\lambda,u$ to be $I+\tau V$.
Use unrestricted integrated potentials for this extended
equation. Necessity follows by differentiating at $\tau=0$.
For a field-strength representative the answer is exactly
$A_*+\tau V$. Indeed $D_{A_*}V=0$, $\{V,V\}=0$ and every
positive-loop contact containing the linear vertex vanishes.
Transport this whole family by the same flows. At order
$\lambda^m u^n\tau^l$ the total arity and weight are
$$
 3+2k-3l,\qquad 10k-5+5l,\qquad k=m+3n .
$$
For $l\ge1,k\ge1$ only $(l,k)=(1,1)$ has weight at most ten,
handled above. Thus no further condition occurs. The statement
allows a change in the scalar-ghost equation at nonzero $\tau$.
It is formal in $\tau$ and asserts no convergence.

~~~sh
python3 -B verify/wick_insertions.py | cmp - verify/wick_insertions.log
~~~

These statements concern the formal local equation on the
punctured field-strength space. They impose neither a positive
heat-scale vacuum for general bare potentials nor a continuation
across $f=0$.
