# A transverse brane pair and its quantum point insertion

The [affine image theorem](unit_log.md) determines all orders of
the connected logarithm for determinant-one affine tags under the
prescribed coupling. See the [independent jet calculation](../../../../notes/reviews/2026-12-13-unit-log.md).

This gives the [gauged endpoint operator](../../finiteN_k2/quantum-brane/README.md)
from a specified transverse brane action. The two new ingredients
are the compactly supported mixed-arrow pairing and a selection rule
for interactions that survive at the point. We use the
[angular Ward reconstruction](../ward.md) for the ambient algebra,
including free color indices. We do not start with a two-loop or
higher boundary kernel.

On $\mathbb C^2_z\times\mathbb C^3_w$ take the original stack
on $w=0$ and an auxiliary stack on $z=0$ with $k$ copies in each
parity. The auxiliary self-fields are **frozen**. Constant matrices
in that sector may be inserted as external tags. The other fields
are the cyclic D3 algebra and the arrows between stacks. We use
the B-model morphism complexes of the coordinate sheaves, the flat
Calabi-Yau trace and the point Batalin–Vilkovisky integral of the
mixed modes. This realizes the Koszul dual choice of probes. Indeed
the two self-algebras on formal jets are
$$
 \mathbb C[[z_1,z_2]]\otimes\Lambda(\theta_1,\theta_2,\theta_3),
 \qquad
 \mathbb C[[w_1,w_2,w_3]]\otimes\Lambda(\theta_{z_1},\theta_{z_2})
$$
before the color and parity factors. The ordinary Koszul dual of
each polynomial generator is an exterior generator and conversely,
by the one-generator resolutions and tensor product. This is a
calculation for the charged probe. It does not integrate dynamical
auxiliary self-fields, tachyon fluctuations or closed gravity.

## 1. Compact mixed strings and the scale of the trace

Write $K(x)$ for the two-term resolution of the coordinate plane
$x=0$, with unit in degree zero and $e$ in degree $-1$,
$d e=x$. Use the order $z_1,z_2,w_1,w_2,w_3$ and tensor signs.
The D3 sheaf uses the three $K(w_j)$ and the auxiliary one the
two $K(z_a)$. For self-morphisms the generators $\theta$ above are
contractions against the corresponding $e$'s. Composing with the
augmentation computes their exterior algebra, since the defining
coordinates vanish on the target.

In one variable, $\operatorname{Hom}(K,\mathcal O)$ has a single
cohomology copy of the residue field in degree one, represented by
$f(e)=1$, $f(1)=0$. The reverse arrow is represented by $g(1)=1$
in degree zero. Hence the arrows from the auxiliary stack to D3
have a single spatial mode $T$ in degree two and the reverse arrows
a mode $S$ in degree three, before assigning parities to the
auxiliary copies. Both are supported at the origin. Compactly
supported representatives matter here. Ordinary multiplication
in the noncompact sheaf Ext groups followed by an ordinary degree
five sheaf trace would miss the pairing.

Use a smooth radial function $\chi$ zero near zero and one outside
a compact set. With the Dolbeault differential included in $D$
on morphisms put $h=\bar\partial\chi/x$. Take
$$
 g_\chi(1)=1-\chi-h e,\qquad
 f_\chi(e)=1-\chi,\qquad f_\chi(1)=h.
$$
Indeed subtract $D(\chi e/x)$ from $g$, and subtract $D$ of
the degree-zero map taking $1$ to $-\chi/x$ and $e$ to zero from
$f$. These are compact cocycles. Their ordered products give
$$
 f_\chi g_\chi=\operatorname{str}_{K}(g_\chi f_\chi)
 =2(1-\chi)h,\qquad
 \int_{\mathbb C} 2(1-\chi)h\wedge dx=2\pi\mathrm i=q.
$$
In the first product the degree-one map crosses $h$ with a minus.
For the integral use $2(1-\chi)\bar\partial\chi=
\bar\partial(2\chi-\chi^2)$ and the positively oriented circle.
The same integral results for $\operatorname{str}_{K}(g_\chi f)=h$.
Compact support computes all mixed modes since the two Hom
complexes have point-supported cohomology. Equivalently, away
from this point any nonzero coordinate gives a contracting
homotopy on its Koszul factor.

Take $T=f_\chi^{\otimes2}\otimes g_\chi^{\otimes3}$
and $S=g_\chi^{\otimes2}\otimes f_\chi^{\otimes3}$ with the
appropriate coordinate in each factor. To fix the overall
Calabi-Yau trace, require the original D3 trace on a compact
tangent input times $\theta_1\theta_2\theta_3$. In the
[physical orientation](../../annular-ward/contact.md#tangent-diagonal-with-two-gauge-variations)
the tangent integral is the negative of complex orientation.
Use complex orientation on the three normals. The trace of a
compact top endomorphism is
$$
 -\frac{1}{\tau q^3}\int_{\rm physical\times complex}
   \operatorname{str}(\,\cdot\,)\wedge
   (2dz_1dz_2)\wedge dw_1dw_2dw_3 ,
 \qquad \tau=\tfrac12,
$$
including matrix trace. For D3 the three contraction representatives
$g_\chi f$ give the three $h$ factors. Grouping them with the
holomorphic normal differentials gives sign $(-1)^3$.
The remaining trace is exactly the D3 top coefficient divided
by $\tau$ with its physical holomorphic volume. For $TS$ all five
factors now have the one-coordinate integral $q$.
No odd factor in $T$ crosses an odd factor of $S$ in the tensor
composition. The grouping sign is $(-1)^{10}$ and the physical
orientation contributes a minus. The mixed pairing is therefore
$2q^2/\tau$ per matrix unit. Use
$$
 S^{\vee}=\frac{\tau}{2q^2}S
$$
as dual to $T$. Rescaling one basis inversely to the other has no
effect on the action below.

## 2. What can couple at the point

First consider a tree-level cyclic transfer, preserving the five
coordinate rotations and cohomological degree. The trace transforms
by the inverse product of the five rotation characters. To see this
at the level of representatives, $e_x$ has the character of $x$,
$f_\chi$ its inverse and $g_\chi$ character one. The compact
integral loses one coordinate character in each direction when the
holomorphic volume is held fixed. Homotopies can preserve rotations,
for example by averaging a contraction over the compact torus on
each weight space. The statement uses these five rotations with
the volume character retained.

Suppose a connected interaction at the point has $r\ge1$ mixed
pairs. They occur in pairs since the word closes on the two stacks.
Count all other external D3 letters as holomorphic Taylor modes
$z^\alpha\theta^I$. Every mixed pair supplies the five inverse
characters. In each normal direction the other letters supply
$-m_j$ where $m_j\ge0$ counts the contractions in that direction.
A tree trace therefore requires $-r-m_j=-1$ for each $j$.
Hence $r=1$ and all $m_j=0$. The tangent character now forces all
$\alpha=0$. Only the undifferentiated gauge ghost can occur. This
uses the holomorphic jet space, with contractible Dolbeault
directions removed.

At arity $p$ the cyclic product uses an operation of degree $3-p$
before the trace. This also follows by counting the $p-3$ internal
homotopies of a trivalent tree. The two mixed arrows have total
spatial degree five, and the allowed D3 coefficients have degree
zero in the morphism complex. The trace has degree $-5$, forcing
$p=3$. The same test with a constant auxiliary tag instead of the
ghost permits exactly one such third entry. The auxiliary parity
shifts cancel around the cyclic word, or one can keep them in a
separate supermatrix factor throughout.

This excludes additional endpoint terms even in a connected
rotation-preserving local transfer with internal inverse pairings.
For $V$ trace vertices and $E$ such pairings the character exponent
in every direction is $E-V=\ell-1$, with $\ell$ the loop number.
Each inverse pairing has the inverse trace character and a
homotopy contributes none. In a holomorphic local action with
$r\ge1$ external endpoint pairs the condition
$$
 -r-m_j=\ell-1
$$
forces $\ell=0$. In particular this excludes extra local interactions
of that type with the mixed strings, without declaring a general
loop amplitude zero. With only D3 inputs, a one-loop localized
action from the mixed sector could use only constant ghosts,
which have positive ghost number. A ghost-neutral action allows
only a scalar there. Here the unscaled one-loop action has order
zero in the coupling. At higher loops the normal condition already
fails. These counts concern local action terms with no other
sources. They do not exclude contacts with a marked observable.

## 3. Signs of the mixed cyclic cubic

Let $+$ denote an even auxiliary basis element and $-$ an odd one,
with $k$ copies of each. Use $e_\pm$ and $e_\pm^*$ for the
inclusion and extraction maps on this factor. Take arrows
$$
 T_+=T\otimes e_+^*,\quad T_-=T\otimes e_-^*,\qquad
 S_+=S^\vee\otimes e_+,\quad S_-=-S^\vee\otimes e_- .
$$
The minus in the last formula is forced by duality. In
$T_-S_-$ the odd extraction passes the spatial arrow of degree
three. Both ordered pairings on D3 are now $+1$.

Place coefficients on the right. The mixed part of the odd
superfield is
$$
 T_+\psi+S_+\bar u+T_-u+S_-\bar\psi .
$$
Thus $\psi,\bar\psi$ are odd and $u,\bar u$ even. The endpoint
ghost grading used on [the meson complex](../../../../code/holography/bg_complex.py)
assigns zero to the odd integration variables and $-1$ to the
even antifields. This is the point Batalin–Vilkovisky grading.
It is not the unsuspended integer Ext degree. The cyclic construction
here uses parity, with the point ghost grading on its coefficients.

Now write $c$ for the constant coefficient of $C$, absorbing
$\mathrm i g$ as in the absolute brane convention. In the cubic
trace divided by three the three cyclic copies of a mixed word
cancel the denominator. For the order $c T_+\psi S_+\bar u$ the
coefficient is $c\bar u\psi$. For $c T_-u S_-\bar\psi$ the odd
$c$ crosses the odd $T_-$, giving $-c\bar\psi u$. With all indices
and the $k$ copies understood the point action is
$$
 S_{\rm pt}=c^A J_A,\qquad
 J_A=\sum_{a=1}^k(\bar u_a t_A\psi_a-\bar\psi_a t_Au_a).
$$
The inverse pairing in this basis gives the point operator
$$
 \Delta=\sum_{a=1}^k(\partial_{\bar\psi_a}\partial_{u_a}
                +\partial_{\bar u_a}\partial_{\psi_a}).
$$
It uses left derivatives. Equivalently the kinetic sign is fixed by
requiring the classical action of the cubic on each off-diagonal
block to agree with $Q_0 C=C^2$. On each column this is left
multiplication by $c$. On rows it is negative right action of the
generator with the odd coefficient on the left. Both follow from
$[\Delta,J_A]_{\rm gr}=-L_A^{\rm aux}$, since $\Delta J_A=0$
and the cross derivatives give precisely those two signs.
The bracket of $\Delta$ with multiplication by $S_{\rm pt}$ is then
$c^A L_A^{\rm aux}$.

We have normalized the integration coordinates so the point
exponential is $e^{S_{\rm pt}}$. Starting instead with the common
action divided by $\hbar$ amounts to multiplying the two mixed
arrow coefficients in each conjugate pair by $\hbar^{1/2}$.
This removes the same $\hbar$ from the inverse pairing in the
quantum operator $\hbar\Delta_{\rm bare}$. The change is a grading
of the point variables with a field-independent measure factor.

## 4. Auxiliary tags and the relative character

For a one-way polynomial tag see the [mass calculation](tachyon.md)
and the [three-variable extension](all_tags.md). The latter covers
quadratics, arbitrary tree degrees with one compact mixed root, and
a larger weighted class for the local loop terms. The auxiliary
fields remain external.

The four constant tags on the auxiliary stack have the following
couplings. The first two are odd coefficients on the diagonal
blocks. The other two are even coefficients on the odd matrix
units. An arrow is composed right to left. Matrix entries are written
with the first index at the target.
$$
\begin{array}{c|l}
 \text{tag}&\text{term in the action}\\ \hline
 f_{++}&-\sum_{a,b}(f_{++})_{ab}\,\bar u_b\psi_a\\
 f_{--}&+\sum_{a,b}(f_{--})_{ab}\,\bar\psi_b u_a\\
 m_{+-}&+\sum_{a,b}(m_{+-})_{ab}\,\bar\psi_b\psi_a\\
 r_{-+}&+\sum_{a,b}(r_{-+})_{ab}\,\bar u_b u_a
\end{array}
$$
For example in $T_+\psi\,m_{+-}S_-\bar\psi$ moving $\psi$
past the odd matrix unit gives a minus. The unit crosses the odd
spatial part of $S_-$ with a further minus, canceled by the dual
basis sign. Moving $\psi$ to the right of $\bar\psi$ gives the
positive sign in the table. The mass label here is the transpose
of the matrix in a row-times-matrix-times-column notation. With
the measure fixed by
$\int e^{\bar\psi M\psi}=\det M$, the mass coupling gives
$(\det m_{+-})^N$. This fixes the empty determinant convention
without an extra sign.

The point Laplacian on the four terms gives
$N(\operatorname{Tr} f_{++}-\operatorname{Tr} f_{--})$.
The odd coefficient is crossed once in each diagonal block. More
explicitly the commutators with multiplication by the three
unweighted empty mesons give
$$
\begin{aligned}
 [\Delta,\bar u_b\psi_a]_{\rm gr}
   &=N\delta_{ab}-\psi_a\partial_{\psi_b}
                        +\bar u_b\partial_{\bar u_a},\\
 [\Delta,\bar\psi_bu_a]_{\rm gr}
   &=N\delta_{ab}-\bar\psi_b\partial_{\bar\psi_a}
                        +u_a\partial_{u_b},\\
 [\Delta,\bar u_bu_a]_{\rm gr}
   &=u_a\partial_{\psi_b}+\bar u_b\partial_{\bar\psi_a}.
\end{aligned}
$$
Color sums are implicit. Removing the three generators with at
least one antifield and taking the resulting relations gives the
two weight-$N$ equations and the odd relation of the
[original relative space](../../finiteN_k2/determinant-sector/general-flavour-endpoint/recovered_comparison.md#1-the-original-relative-space-and-its-positive-adjoint).
Explicitly the original $\alpha,b,\beta,c$ endpoint variables are
$\bar\psi,u,\psi,\bar u$, respectively. The first even equation
comes from the minus block and the second from the plus block.
The empty meson $m_{ad}=\bar\psi_a\psi_d$ has indices opposite
to the mass tag. Its commutator
$$
 [\Delta,m_{ad}]=\psi_d\partial_{u_a}
                        -\bar\psi_a\partial_{\bar u_d}
$$
gives the signed cross term of the original differential on the
empty mesons. In the diagonal auxiliary action the two signs
combine into the
$N$th power of the Berezinian character. This computes the character
for the given relative choice. The choice to keep the mass block and
to make the other three blocks relative is part of the polarized
endpoint problem.

## 5. Quantizing the point coupling

Use one local insertion for the point action and its observable.
The ambient differential $Q$ is the absolute one
[reconstructed from the angular charge](../ward.md). Write $q_0$
for the terms neither using nor producing the constant ghost, and
$F^A$ for the coefficient of its left derivative in positive
orders. Here the subscript on $q_0$ means free of the constant
ghost, including all loop orders. Then
$$
 Q=(c^2)^A\partial_{c^A}+c^A L_A+q_0+F^A\partial_{c^A}.
$$
The two-output derivative bound excludes a constant ghost output.
A ghost input uses the entire top odd monomial in the differentiated
slot. All other incoming slots in $F^A$ must therefore be top
letters and both output letters are differentiated ghosts.
Consequently $F^A$ is even, commutes with $c$ and contains no
endpoint operation. It is computed in every order by the same
triangular rule. The [extremal calculation](../ward.md#a-closed-all-order-ghost-coefficient)
exhibits a nonzero coefficient at every order for rank two.

In this point prescription the observable enters the path integral
as $e^{S_{\rm pt}}$ times its polynomial. Transport its differential
by this multiplication:
$$
 \widehat Q=e^{-S_{\rm pt}}(Q+\Delta)e^{S_{\rm pt}}
    = Q+\Delta+c^A L_A^{\rm aux}+J_A F^A .
$$
For clarity the classical physical commutator gives multiplication
by $(c^2)^A J_A$. The first point commutator is
$c^A L_A^{\rm aux}$. Half its commutator with $S_{\rm pt}$ gives
$-(c^2)^A J_A$, since
$L_A^{\rm aux}J_B=-f_{AB}{}^D J_D$ for
$[t_A,t_B]=f_{AB}{}^D t_D$. The single positive-order ghost
derivative gives $F^A J_A$, and its next commutator vanishes.
There is no Leibniz assumption on the higher differential.
As $Q$ and $\Delta$ act on different factors, the transported
operator squares to zero. In particular $\widehat Q(1)=0$,
so the point action obeys the insertion Ward identity.

Restricting to constant-ghost-free simultaneous invariants gives
$$
 \boxed{D=q_0+\Delta+J_A F^A.}
$$
The correction is invariant for the two auxiliary even actions.
The odd relation differentiates its two summands into identical
terms with opposite signs. Thus these contacts descend to the
relative space. Setting the antifields to zero and integrating the
odd variables kills $J_A F^A$, and kills $\Delta$ by integration by
parts. This is the required quantum chain operator with the
original integration map.

All conclusions use the stated transverse pair, the frozen auxiliary
background and local holomorphic insertion prescription. The input
that products with the point action are taken at one mark fixes
a contact convention. In particular the result does not constrain
arbitrary unmarked closed-string contact terms or assert the same
effective theory with the auxiliary stack made dynamical.

The four tags are external sources. The nonzero $N$ times
supertrace term above explains why an arbitrary tag assignment
cannot simply be substituted as a solution of the unadjusted quantum
master equation. The [independent tag calculation](../../../../notes/reviews/2026-12-13-annular-perpendicular.md)
treats the corresponding character identity.

## Exact replay

[Program](check.py) · [Receipt](checks.json)

~~~sh
python -B check.py | cmp - checks.json
~~~

The one-coordinate test multiplies the compact representatives in
both orders and integrates the cutoff polynomials exactly. The
fivefold test uses all 120 orderings for each of six dimension
splits, including the D3 split. The six cyclic cubics are checked
in all three positions with separate spatial, auxiliary and
coefficient parities. For every pair of color and flavor sizes from
one through three, a polynomial exterior calculation tests the
point operators on all matrix units. The 4,320 generator tests
are supplemented by the scalar terms, the odd relative relation
on each $J_A$, and the exact identity
$2Q_0 S_{\rm pt}+\Delta(S_{\rm pt}^2)=0$.

## Finite-rank selection

The [finite-rank proof](finite_tags.md) includes all polynomial
tags for $N=1$ or $kN\le2$, and gives a sharp local Ward
test for scalar cubic tags. At every size the ghost-free part
of the integrated source keeps its tree value in the stated integer
grading. The [independent calculation](../../../../notes/reviews/2026-12-13-finite-tags.md)
constructs both a three-tag matrix example and a family of
even-order scalar examples.

## Integrated cohomology

The [minimum-derivative calculation](ghost_period.md) determines the
full relative row, its product and the survival of its classes in
absolute cohomology. It gives the least degree at which a permitted
change of the integrated source can survive. The [independent calculation](../../../../notes/reviews/2026-12-13-ghost-period.md)
also checks the sharp Wick degree. The [determinant computation](mass_period.md)
gives all ranks for scalar quadratic and two-by-two affine tags.
These results use the prescribed mixed trees. Dynamical selection of
the source remains open.

The [two-color formula](secant_period.md) and [determinant-one theorem](unit_period.md)
give the least tag degree at which the integrated class can differ from
the unit. For at least two colors this is three, two and one at auxiliary
sizes two, three and at least four respectively. See the
[independent proofs](../../../../notes/reviews/2026-12-13-mass-period.md).
