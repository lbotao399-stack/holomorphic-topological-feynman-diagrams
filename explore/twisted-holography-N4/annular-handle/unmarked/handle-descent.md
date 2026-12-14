# Which composite cochains can use only the single-graviton character?

Keep all parameters of the [single-graviton measurement](bulk-gravitons.md),
allowing independent parameters on different factors. Write
$\mathcal F(C)=\operatorname{Tr}\exp(dC)$ including its tangent jets,
and let $\mathcal A$ be the algebra of its coefficients. One can
also use the centered version, dropping the free center. We work in
the algebra of superfield polynomials at finite rank, retaining
odd variables. Take $N\ge2$ and nonzero $g$.

Consider a bulk construction in which the D3 dependence enters only
through $\mathcal F(C)$. It can use arbitrary multilinear kernels,
products, loops and coefficient extractions on these data. Each
cochain it produces then belongs to $\mathcal A$, coefficientwise
in formal parameters. This hypothesis permits nonlinear dependence
on arbitrarily many modes. It excludes a derivative with respect
to an independent D3 letter before passage to the character, such
as the Hessian at a [marked cut](../README.md). We investigate
closure of a prescribed **representative**. A change of the
classical representative by a boundary or an identification
only after taking cohomology is outside this test.

* On words with jets in one tangent direction and no differentiated
  ghost, the complete obstruction in this algebra is $Q_1$.
  If it vanishes, the word itself is closed at every order.
* Take the three cyclic single gravitons and multiply by any nonzero
  scalar and first-ghost polynomial in the character. No such product
  admits a closed completion in this algebra. The first failure is
  at order two exactly for full traceless ghost saturation, and at
  order one otherwise. We give an explicit single correction outside
  the algebra in the saturated case.
* The one-handle output on the marked four-letter test fails to
  factor through $\mathcal F$ even by itself. This obstruction does
  not use the restriction to particular bulk vertex kernels.

## Two symmetries of the character

Write $R$ for simultaneous color transpose on the individual matrix
letters and jets, keeping the order of all odd coefficients. It
fixes $\mathcal F$ since $dC$ is even and all entries of the same
$dC$ commute. Also $Q_0\mathcal A=0$, by
$Q_0(dC)=[C,dC]$ and the derivation rule. With $\mathbf Q$
in the [all-order fan normalization](../../../../sources/LLC_main.tex#L3972),
$$
                         R Q_n R=(-1)^{n+1} Q_n .                \tag{1}
$$
Indeed the trace form is unchanged and each trivalent commutator
changes sign. There are $n+1$ vertices. At order zero transposing
the two odd factors of $C^2$ gives the same minus sign.

Suppose $O_0+\hbar O_1+\cdots$ is $\mathbf Q$-closed with all
$O_j\in\mathcal A$. Then
$$
          Q_1 O_0=0,\qquad Q_2 O_0=0,\qquad Q_1 O_1=0 .          \tag{2}
$$
At order one $Q_0 O_1$ vanishes. At order two $Q_0 O_2$ vanishes,
while $Q_2 O_0$ and $Q_1 O_1$ have opposite transpose signs.
For the first equation it even suffices that $O_1$ be transpose
invariant, since $Q_0 O_1$ would be odd under $R$.

## Recovering the two contracted letters from one loop

Let $O$ be any cochain with all tangent derivatives along the
first axis and no differentiated ghost. This part needs no
gauge invariance. The undifferentiated ghost may occur. At the
common odd coordinate $\theta$ denote the even variational derivative
on an order-$j$ first-axis jet by $\nabla_{A,j}(\theta)$, with
color $A$. Thus replacing $\partial_1^j C^B(\theta')$ by
$\delta_A^B\prod_i(\theta_i-\theta'_i)$ defines its action.
Use ordinary derivatives, with no factorial in the jet basis.
Set $\nabla_A(p)=\sum_{j\ge0}p^j\nabla_{A,j}(\theta)$ and form
$$
       H_{DE}(p,q)=\sum_{A,B,S} C_{ASD}C_{BSE}
                       \nabla_A(p)\nabla_B(q)O .
$$
Here $C_{ASD}$ are the antisymmetric color structure constants.
In particular $H_{DE}(p,q)=H_{ED}(q,p)$ by commutation of the
even operations. All sums of jet orders on a polynomial terminate.

**Claim.** $Q_1O=0$ if and only if $H_{DE}=0$ for every pair
$D,E$. Either condition implies $Q_nO=0$ for every $n\ge1$.

Use the [displaced triangle](../../../../sources/LLC_main.tex#L2697).
For first-axis endpoint momenta $p,q$ the transfer of the spoke
orders to the endpoints acts on the polynomial $H$ by
$$
 \mathcal T H(p,q)=\int_{r,s\ge0,\ r+s\le1}
        H((1-r)p+s q,\;r p+(1-s)q)\,dr\,ds .                  \tag{3}
$$
The two fixed spinor derivatives on the endpoints are still to
be applied. Read the coefficient of
$\partial_1^{i+1} c^D$ times
$\partial_1^j\partial_2 C^E_S$, where $C^E_S$ now denotes the
coefficient of $\theta^S$ in $C^E$, including the component
normalization. Neither of these two letters can be a spectator.
The first comes from the first-axis spinor derivative,
the second from the second-axis derivative. Reversing endpoints
gives the same term by exchanging $r,s$ and $p,q$, since the
spinor sign cancels the sign from exchanging odd superfields.
Even for $S$ empty and equal colors the two jets are distinct.
Thus up to nonzero normalization and the fixed ordering sign
this coefficient reads twice the $p^i q^j\theta^{S^c}$ coefficient
of $\mathcal T H_{DE}$. This works for all eight supports $S$.

On homogeneous polynomials of degree $m$, use the basis
$p^j(p+q)^{m-j}$, $0\le j\le m$. The sum $p+q$ is fixed in
(3) and $p$ goes to $(1-r-s)p+s(p+q)$. Integration gives
$$
 \mathcal T\big(p^j(p+q)^{m-j}\big)
    =\frac{\sum_{l=0}^{j}p^l(p+q)^{m-l}}{(j+1)(j+2)},\qquad
 \det\mathcal T=\frac1{(m+1)!(m+2)!}.                         \tag{4}
$$
The test therefore recovers the entire $H$. Conversely zero
$H$ kills the triangle. In each longer fan, contract the first
two adjacent color vertices and fix their incoming jet orders.
This gives precisely a coefficient of $-H$ with the remaining
spoke derivatives applied to it. The latter are even with constant
field-independent coefficients, at the same $\theta$. The kernel
transferring the jet orders depends on the spoke positions and
orders alone, so every such term vanishes before integration.
This proves the claim. On $O\in\mathcal A$ the classical equation
already holds, giving the first result by (2).

There is a simpler test in the derivative-free case. The
criterion is exactly
$$
             \nabla_{A,0}(\theta)\nabla_{B,0}(\theta) O=0
                  \quad\text{for all traceless colors }A,B .   \tag{5}
$$
To prove the additional implication take any symmetric tensor
$h_{AB}$ on those colors whose double adjoint
$\sum h_{AB}[t_A,[t_B,Z]]$ vanishes for all $Z$. This is
precisely the color kernel of the test, by invariance of the
trace pairing. Put $K=\sum h_{AB}t_A t_B$. Then
$KZ+ZK=2\sum h_{AB}t_A Zt_B$. Left and right multiplication
identify the tensor product of the matrix algebra and its opposite
with all endomorphisms of matrices, by the matrix units.
Taking the trace on the first tensor factor gives
$\operatorname{Tr}(K)I+NK=0$. Taking a further trace gives
$K=0$, hence $h=0$. This holds also coefficientwise with exterior
variables. Apply it to the symmetric Hessian of $O$. Central
spokes make zero contribution throughout.

## Exactly when the three cyclic gravitons reach order two

Use the [ordered three traces](../../README.md#the-three-trace-joining-symbol-and-the-four-point-bulk-tree)
$$
 L=\operatorname{Tr}(\beta_1\gamma^2)
      \operatorname{Tr}(\beta_2\gamma^3)
      \operatorname{Tr}(\beta_3\gamma^1),\qquad
 X=\partial_{+\dot+}c,\quad Y=\partial_{+\dot-}c .
$$
Each trace occurs as $-1/2$ times the coefficient of $\theta_k$
in $\operatorname{Tr}((\partial_{\theta_j}C)^2)$ for cyclic
$(i,j,k)$. Use $X_0,Y_0$ for the traceless parts and put
$$
              d=N^2-1,\qquad \Omega=(\operatorname{Tr} X_0Y_0)^d .
$$
The top tangent coefficient of the length-two character contains
$\operatorname{Tr}XY$ with a nonzero normalization. Subtracting the
center, or using the centered character, gives the indicated pair.
The trace pairing is nonsingular, so $\Omega$ spans the top
exterior power of the $2d$ traceless first jets.

Take any polynomial $P$ in $\gamma^i,X,Y$. Then
$$
 \begin{aligned}
  Q_1(LP)=0
       &\ \Longleftrightarrow\
           P=\Omega Z(\gamma^i,\operatorname{Tr}X,\operatorname{Tr}Y),\\
  Q_2(L\Omega Z)&=(Q_2L)\Omega Z \ne 0\quad (Z\ne0),\\
  Q_n(LP)&=0\quad(n\ge3).
 \end{aligned}                                                 \tag{6}
$$
For centered fields drop the central arguments of $Z$.
The claims in (6) precede any requirement of gauge invariance.

Indeed the odd-coordinate cost of differentiating a first ghost,
a scalar or a partner $\beta_i$ is respectively three, two or
one. A positive fan never touches the first ghosts here. At
one loop the possible pairs are two partners, or one partner
and one scalar. Only the first kind leaves exactly one partner,
and that surviving flavor fixes the pair. Its coefficient also
contains one differentiated scalar, absent from $P$. By the
[partner formula](../../../../sources/LLC_main.tex#L4072)
the two ordered colors give the anticommutator
$$
             \operatorname{ad}_{\gamma^i}\operatorname{ad}_{\gamma^j}
            +\operatorname{ad}_{\gamma^j}\operatorname{ad}_{\gamma^i}
                                                               \tag{7}
$$
on $X_0 P$ and on $Y_0 P$, with the differentiated scalar
testing every output color. Here $\operatorname{ad}_A(B)=[A,B]$.
The index pair runs through all different spectator scalars.
The remaining linear trace in the surviving partner can be
canceled by reading any nonzero scalar coefficient of that
partner. Multiplication by such a scalar polynomial is injective
on the free exterior module.

The joint kernel of (7) on traceless matrices is generically
zero. Set the first two scalars to the same regular diagonal $A$
with distinct entries and the third to a matrix $B$ with every
off-diagonal entry nonzero. The first test forces a diagonal
matrix $D$ since $\operatorname{ad}_A^2 D=0$. The next gives
$[A,[B,D]]=0$, so $D$ is scalar, hence zero. Both $A,B$
can be traceless. A full minor is thus nonzero over the
polynomial fraction field. The free module embeds into this
localization, so all traceless first jets annihilate $P$.
This forces the indicated top exterior factor. Conversely every
one-loop term contains a new traceless first ghost and vanishes
on $\Omega Z$.

Only the three partners can be hit at order two. One embedded
two-color block proves nonvanishing in every rank. Take the usual
Pauli matrices divided by two as $t_1,t_2,t_3$ and specialize
$\gamma^1=\gamma^2=\gamma^3=t_3$. With
$u^D_{\dot a\dot b}=\partial_{+\dot a}\partial_{+\dot b}c^D$
the [two-loop formula](../../../../sources/LLC_main.tex#L4080)
gives the coefficient
$$
           [u^1_{++}u^2_{--}]Q_2L
                   =\frac{\mathrm i g^2}{32768\pi^4} .         \tag{8}
$$
The six permutations give $-6\epsilon_{3DE}$ by cubing the
adjoint matrix, the reversed odd jets double the result and
the traces give $1/8$. Internal colors stay in the same block.
Thus one Hessian coefficient is a nonzero scalar polynomial,
acting injectively on the module of the remaining variables.
The two new odd Hessians are independent of the first ghosts.
Four or more spokes already exceed the exterior budget. This
proves (6).

For $P\in\mathcal A$ the product $LP$ belongs to $\mathcal A$,
so (2) now excludes every nonzero such dressing. In particular
$L\Omega$ is an obstruction that first occurs at two loops.
The degree $2d$ in traceless first ghosts is necessary for
this delay in the entire family (6).

## A sharp correction and its cohomological scope

Take gauge-invariant $P=\Omega Z$ in (6) and write $T=Q_2L$.
Use the $3d$ independent traceless Hessian letters $u_j$, one
per color and symmetric spin pair. Remove the constant gauge
action for the following calculation. In the resulting classical
variation let $q_j=Q_0 u_j$. They are independent exterior
quadratics in the traceless first jets. Indeed they are the
three spin components of the brackets of $X_0,Y_0$, up to the
fixed nonzero ghost normalization. The three types of jet pair
are disjoint and the bracket of traceless matrices is onto
as a map on the exterior square. Choose dual bivectors $B_j$
with $\langle B_j,q_l\rangle=\delta_{jl}$, so the dual family
transforms contragrediently. Such a splitting exists by compact
color and spin averaging. Equivalently use the adjoint of the
bracket for the color trace pairing and the dual symmetric spin
basis. Denote by $\iota_{B_j}$ exterior contraction, ordered
so $q_l\iota_{B_j}\Omega=\delta_{jl}\Omega$. Put
$$
                        W=\sum_j u_j\iota_{B_j}\Omega .
$$
All contractions are invariant, so restoring the constant ghost
gives the same identities. The derivation rule and the Hessian
degree of $T$ give
$$
 \begin{aligned}
       Q_0 W&=3d\,\Omega,\\
       Q_0(W T Z)
          &=\Omega\left(3d\,T-\sum_j u_j\partial^L_{u_j} T\right)Z
            =(3d-2)\Omega T Z .
 \end{aligned}                                                 \tag{9}
$$
The first ghosts and scalars have zero relative classical
variation. Every positive fan on $W T Z$ vanishes for lack of
partners. Hence the single correction
$$
                      L\Omega Z-\frac{\hbar^2}{3d-2} W T Z      \tag{10}
$$
is closed to all orders. The new term lies outside the character
algebra by (9). The splitting can also respect transpose, with
$W$ odd under transpose because $q_j$ has the opposite transpose
law from $u_j$. Thus (10) can retain transpose symmetry for
transpose-invariant $P$.

The leading saturated product itself equals $Q_0(WLZ)/(3d)$.
It is essential to distinguish this representative test from a
new cohomology class or a nonzero higher differential. Without
the restriction to character data the [marked products](../../../../sources/LLC_main.tex#L4125)
already supply closed lifts of graviton products. In the
unsaturated example $L$ the classical class is nonzero on
constant Cartan fields and the first obstruction is at one loop.

## The one-handle coefficient itself

Consider the [marked result](../README.md) on
$\operatorname{Tr}(\beta_1\beta_2\beta_3\gamma^I)$.
Both the $N^2$ and the $6$ term contain
$$
             C_{DEF}(\gamma^I)^F
                 u^D_{\dot a\dot b}u^{E\,\dot a\dot b}.
$$
This is odd under $R$ by invariance of the trace and sign
reversal of the commutator. With $\gamma^I=t_3$ the coefficient
of $u^1_{++}u^2_{--}$ is $2$. In particular the one-handle
contribution alone has coefficient
$\mathrm i g^2\tau^3\,6/(24(32\pi^2)^2)$, $\tau=1/2$.
Two configurations exchanged by transpose have exactly the
same character and opposite nonzero measured coefficients.
Thus even an arbitrary function of the full character with
the input label fixed cannot give this output. This argument
concerns the specified cochains. It does not require that the
four-letter input be a graviton and does not forbid independent
additional bulk data.

## Exact replay

The [program](handle-descent.py) integrates (3) independently on
the original monomials through degree 16, checks (4), and computes
rational ranks of the double commutator in (5) and the joint
test (7) through rank six. It uses the
[three-trace component routines](../../code/ternary_product.py)
in the two-color case. On exterior dressings independent of
scalars the ranks by degree of the first variation are
$1,6,15,20,15,6,0$. The program also applies the displaced fan
directly to the saturated product, checks the 63 surviving
two-loop monomials, and verifies (9) on the 588 terms in the
repair with the constant ghost retained.

Reproduce the [record](handle-descent.json) with

~~~sh
python3 -B handle-descent.py | cmp - handle-descent.json
~~~
