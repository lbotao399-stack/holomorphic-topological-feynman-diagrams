# Independent check of the two-annulus Ward contact

[Ward construction](../../explore/twisted-holography-N4/annular-handle/README.md) ·
[Finite-color check](2026-12-13-annular-handle.py) ·
[Receipt](2026-12-13-annular-handle.json)

I get the coefficient
$$
 \\frac{\\mathrm i g^2\\tau^3(N^2+6)}{48(32\\pi^2)^2}
$$
multiplying the displayed $C_{DEF} (\\gamma^I)^F$ and the contracted
two ghost Hessians. The derivation below keeps the prescribed charged
seam and reconstructs the color sum by two matrix identities. It does
not require a two-loop kernel.

## Local prescription

Use $L=64\\pi^2$, $q=2\\pi\\mathrm i$ and $\\tau=1/2$ as in the
construction. For a displaced $\\gamma_A^i$ and $\\beta_i^B$, raising the
Hessian gives the two transpose matrix units with weight $1/2$.
The full normal trace is negative, since changing the normal
degree from one to two reverses both the supertrace sign and
the entry of the seam. With $[t_A,t_B]=\\mathrm i C_{ABR}t_R$,
the matrix element of
$\\operatorname{ad}_{t_D}\\operatorname{ad}_{t_E}$ between these
slots is $C_{ARD}C_{BRE}$. The two $\\mathrm i g$ factors give
$-g^2$. Moving the odd first ghost past the second tangent
differential, converting derivatives and dividing by $2dz_1dz_2$
gives $-1/8$. With the negative marked trace and $1/q^2$, this
is $2g^2/L$ before integrating the two ordered positions. The
reversal of the order gives two transpose signs, one sign for
the odd jets and one for the antisymmetric dotted contraction.
Thus the weighted sum of the two readings equals one oriented
reading.

The [fixed heat kernel](../../explore/twisted-holography-N4/annular-ward/contact.md)
sets the first displacement moment. Let the three positive times
from the displaced end to the other end be $t_1,t_2,t_3$, with
sum $T$. In the two-interaction Gaussian bridge the stationary
equations equate all three slopes. Consequently the two holomorphic
centers are at fractions $1-t_1/T$ and $t_3/T$ of the displacement
measured from the other end. There is no barred displacement.
The barred determinant in the kernel kills two fluctuations
paired to the same wave, and no pair of holomorphic fluctuations
can contract. Thus precisely one derivative acts on each wave,
evaluated at these means. On the three cut regions the common
measure becomes uniform on the normalized time simplex. By
symmetry each $t_i/T$ has mean $1/3$. The two derivative weights
are $2/3$ and $1/3$ even with the color matrices in fixed order.

The odd translation acting on the other input
$\\gamma_B^i\\beta_i^A$ produces $-\\beta_i^A\\beta_j^B$ for
$(i,j,k)$ cyclic. Its anticommutation with the annulus
operation therefore removes this minus. Translating the two
ghost jets replaces either by the derivative of $\\gamma^k/(\\mathrm i g)$,
with the opposite sign for the second. Reordering the dotted
indices of the first term leaves the symmetric color sum with
coefficient $\\mathrm i g/L$.

## Direct matrix contraction

For the ordered coefficient of $p_+^X p_+^Y u_{--}^Z$ write
$X,Y,Z$ for the corresponding traceless matrices and $F$ for
the scalar spectator. Here $p$ is a first ghost derivative and
$u$ a second one. The only contribution has two first-step
fermion inputs and a second step on the resulting differentiated
scalar and the remaining fermion. An ordinary scalar–fermion
step first would leave two first ghost jets and two undifferentiated
fermions. Acting on the latter yields a third first ghost jet,
and acting on a ghost and a fermion is excluded by exterior degree.
Cyclically choosing the first two fermions has positive sign.
The second odd operation crosses the first ghost, giving a minus.
For a Hessian at the nearer end the sign from $\\epsilon^{-+}$
cancels the sign from commuting the Hessian past the next ghost.
The farther placement has neither of these two signs.

In this section use matrix commutators. For each matrix unit
$R=e_{ij}$ put $R^*=e_{ji}$, and use an independent pair $S,S^*$.
The identity direction can be freely included inside the commutators.
This leaves a common $\\tau^2$ outside the sum. For fixed matrices
$D,E,G$, let $T(D,E,G)$ be the sum over $R,S$ and all six orders
of the product
$$
 [R,D],\\quad [R^*,[S,E]],\\quad [S^*,G].
$$
Two orders come from the symmetric first contraction and three
from the cyclic choice. Throughout we may discard scalar multiples
of the identity after completing a product, because $F$ is
traceless.

Put $U=[S,E]$ and $W=[S^*,G]$. Write
$\\{A,B\\}=AB+BA$. The two identities used repeatedly are
$$
 \\sum_R R A R^*=\\operatorname{Tr}(A)1,
 \\qquad
 \\sum_R \\operatorname{Tr}(RA)R^*=A.
$$
For the four orders in which the first two commutators are
adjacent, summing $R$ gives
$-N\\{\\{D,U\\},W\\}-4\\operatorname{Tr}(DU)W$.
The two other orders give
$2\\operatorname{Tr}(DW)U+2\\operatorname{Tr}(WU)D$
modulo scalar matrices. Now
$$
 \\begin{aligned}
 \\sum_S UW &=-NEG-\\operatorname{Tr}(EG)1,\\\\
 \\sum_S UDW &=
 \\operatorname{Tr}(ED)G+\\operatorname{Tr}(DG)E
 -\\operatorname{Tr}(EDG)1,\\\\
 \\sum_S\\operatorname{Tr}(DU)W &=[[E,D],G].
 \\end{aligned}
$$
Exchanging $E,G$ gives the other ordered products. Hence
$$
 \\begin{aligned}
 T(D,E,G)={}&N^2(DEG+GED)\\\\
 &-2N\\big(\\operatorname{Tr}(EG)D+
 \\operatorname{Tr}(DG)E+\\operatorname{Tr}(DE)G\\big)\\\\
 &+4[[D,E],G]+2[[G,D],E]
 \\pmod{\\mathbb C1}.
 \\end{aligned}
$$
The term linear in $N$ is completely symmetric. Jacobi now gives
$$
 \\begin{aligned}
 T(X,Z,Y)-T(Y,Z,X)&=0,\\\\
 T(X,Y,Z)-T(Y,X,Z)&=(N^2+6)[[X,Y],Z].
 \\end{aligned}
$$
Thus the nearer placement drops out **after the trace contraction**.
The farther one carries $1/3$. Restoring the sign gives
$$
 [p_+^X p_+^Y u_{--}^Z]D_1^2 O
 =-\\frac{\\mathrm i g^3\\tau^2}{3L^2}(N^2+6)
 \\operatorname{Tr}(F[[X,Y],Z]),
 \\qquad O=\\operatorname{Tr}(\\beta_1\\beta_2\\beta_3\\gamma^I).
$$
In the matrix calculation a closed additional index cycle supplies
one $N$. Two splits leave two such cycles. A split followed by a
join leaves none. Terms with two nonempty traces have canceled.

## Ward primitive and scope

Here the contacts are local, connected after removal of the mark
and diagonal in the exterior coordinates. They have the arity
and derivative degrees of the trivalent prescription. At second
order two outgoing momenta are necessary, since a determinant
cannot be formed from one spinor. The only invariant of degree
four is their squared determinant. Its two input Hessian factors
are odd, so the color tensor on these outputs is skew. There
are three incoming slots. Three even functional derivatives
symmetrize their colors. The exterior weight of a scalar derivative
is two, and that of a fermion derivative is one. Thus a scalar
is a spectator on this input and there is no three-slot term
on its classical variation, which has only two fermions after
the common gauge action cancels.

For the general word claim, two independent slot pairs cancel by
odd interchange. Two applications on both output legs give the
square of the same odd diagonal, hence zero. With exactly one
leg in common the diagonal identifies the two exterior arguments.
The corresponding classical calculation cancels the
undifferentiated gauge actions by invariance, leaving the two
separate first-derivative hits on the factors of a square.
The residual tensor has a unique dotted contraction of two first
jets against a symmetric second jet. Three independent fermion
flavors saturate the common exterior integral without using any
higher components of the jets. Polarizing an equal incoming
color therefore detects every coefficient under these restrictions.

For this polarization take the invariant metric bracket (matrix
commutator divided by $\\mathrm i$) and $M=[a,-]$ for incoming
color $a$. Skewness and the derivation rule give the nearer tensor
$\\langle Z,M[MX,MY]\\rangle$ and the farther tensor
$\\langle Z,M^3[X,Y]-2M[MX,MY]\\rangle$ before tracing the source.
The weights leave $\\langle Z,M^3[X,Y]\\rangle/3$.
The three cyclic choices and two symmetric terms give the overall
$-2\\mathrm i g^3/L^2$. In the classical variation either Hessian
in the skew pair supplies $-2g[X,Y]$. The second variation has
the sign of both an odd interchange and a skew tensor reversal.
The two contributions thus give the same sign. Dividing by
$-4g$ after moving the annular term to the other side gives
$-\\mathrm i g^2/(2L^2)$ for the equal-input primitive.
All colors are spanned by brackets for $\\mathfrak{sl}_N$,
so a homogeneous solution on this tensor must vanish.

In matrix variables the primitive on the traced source is
$$
 \\frac{g^2\\tau^2(N^2+6)}{6L^2}
 \\operatorname{Tr}(F u_{ab}u^{ab}).
$$
Varying it gives $2\\mathrm i g$ times its scalar coefficient
on $\\operatorname{Tr}(F[[X,Y],Z])$. Since the Hessian components
anticommute, the color conversion uses
$\\operatorname{Tr}(F[t_D,t_E])/2=\\mathrm i\\tau C_{DEF}/2$
for $F=t_F$. This gives the coefficient at the top of this note.

The proof fixes the connected Ward contact in this normal seam and
heat prescription. It leaves independent composite counterterms,
changes of the source, derivative-dependent input words and an
unmarked genus-one bulk calculation outside the conclusion.

## Finite controls

The [check](2026-12-13-annular-handle.py) multiplies the three
commutators directly with transposed matrix units on the paired
edges. The external basis is all off-diagonal units and all diagonal
differences to the first slot. For ranks two through four all
$81+4,096+50,625=54,802$ ordered components agree with the
matrix formula. Each nearer difference vanishes. The numbers
of nonzero farther differences are 12, 252 and 1,104 with factors
10, 15 and 22. Before tracing the incoming color the nearer
tensor is nonzero on 276 and 2,268 tested components at ranks
three and four, respectively. The largest matrix size is four
and all products are integer sums. Even the bound
$6N^8\\cdot16$ for a traced contraction is below $2^{63}$.

~~~sh
python3 -B 2026-12-13-annular-handle.py | cmp - 2026-12-13-annular-handle.json
~~~
