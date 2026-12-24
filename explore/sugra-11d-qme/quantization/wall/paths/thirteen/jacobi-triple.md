# The ordered Jacobi term with its two spinor equations

Use the [ordered derivative](ordered.md) and the
[ambient projection](inflow.md#the-universal-operators) to
thirteen cyclic Lie-degree-two factors. There is an operator
comparison for the ordered Jacobi term **together with** the
spinor and paired entries below. After the tangent change it
reduces their corrected projection through six to the specified
sixth source. It applies to a finite-pole lift with a rational
component. In particular it retains the possible high error in
the full affine four-to-two contact.

## The extra high term

Write $S=T^{[2]}(0,-)$ for the first spinor derivative on a
spin pair, $P_2=T_2^{[0]}(0,-)$ for its pure second derivative,
and $B$ for its pure spin hexagon. Let $\widehat\beta$ be the
[shifted bracket](../four-spin/output-maps.md#a-low-meromorphic-comparison)
including the rational Jacobi term. Use $G$ for the ordered
four-to-two hexagon. Unless specified otherwise the two-spinor
**output** is taken modulo $m-l\ge7$, with Clifford degree $2m$
and relative momentum order $l$. Call the excluded subcomplex
of full two-spinor coefficients the high terms.

At effective skew degree $q$ take a pair $V=(D,X)$, with $D$
a [low meromorphic coefficient](../four-spin/output-maps.md#a-low-meromorphic-comparison)
on four spinors at degree $q$ and $X$ a high two-spinor term
at skew degree $q+2$. In this calculation $X$ denotes that term
only. Write $\mathbb D$ for the differential on the meromorphic
coefficient and $d_S$ for the abelian-spinor differential.
Set
$$
 \begin{aligned}
 \mathbb D_V(D,X)&=(\mathbb D D+\widehat\beta X,d_S X),\\
 \mathcal G(D,X)&=G D+S X .
 \end{aligned}                                                     \tag{1}
$$
The output has effective degree $q+5$, counting any new
vectors. One has
$$
 \mathbb D_V^2=0,\qquad
 d_S\mathcal G+\mathcal G\mathbb D_V=0,\qquad B\mathcal G=0 .
$$
In fact $\mathbb D\widehat\beta+\widehat\beta d_S=0$ and
$G\widehat\beta=G\beta$. On the high terms $B=P_2=0$ by
[the parallel estimate](../four-spin/four-arms.md#the-two-loop-cutoff),
also on $d_S X$. Thus the [two identities on a full spin
input](../four-spin/output-maps.md#the-maps) give
$$
       B S X=0,\qquad d_S S X+S d_S X=-G\widehat\beta X .
$$
These identities use the full input to $S$. Its tree terms
preserving two spinors just vary an old vector by pure
expressions, so on $X$ they are still high and drop out.

Now let $U$ be a low meromorphic coefficient. Write $F$ for
its affine residue after the ordered projections. Let $g U$
be the **full** contraction of $F$ by the four-to-two
hexagon, and define
$$
                 x U=(d_S g+g\mathbb D)U .
$$
It is high by the local [end count](ordered.md#filtering-the-finite-residue).
More explicitly it is the negative of the full ordered
contraction of the finite residue of the principal parts of
the rational component. Also $d_S x=x\mathbb D$ and $B g=0$
by exchange in all grades. No choice of a closed all-grade
representative of the contracted fifth input is needed.

## The even map

For operators write $\partial L=d_{\rm out}L-(-1)^{|L|}L d_{\rm in}$.
In the pure and spinor positions on operators of $U$ use
$d$ and $d_S$ on the output, respectively. Take $c U=C(F)$
and $\theta U=\Theta(F)$ from [the ordered identity](ordered.md).
Put $A$ equal to **all** vector substitutions of the first
tree on a wall coefficient with pure leaves, and use
$\widetilde A(B',Y)=(AB',-AY)$ on shifted sections. The
lowest change of vector count is $-1$, the tree in
[the seventh inflow](inflow.md). The other changes of count
are $1,3$ by [the order-one list](../../inserted.md#three-operations).

Define the following operators, each of even parity, on $U$:
$$
 \begin{aligned}
 P&=P_2g+\partial c+B\theta=-\mathcal J(F),\\
 E&=Sg+G\widetilde A+\partial\theta,\\
 D&=\widehat\beta g+\{\mathbb D,\widetilde A\},\\
 V&=(D,x).
 \end{aligned}                                                     \tag{2}
$$
In the first line $\mathcal J(F)$ denotes the operator taking
$U$ to that expression. On the right of the $\partial c$
identity the difference between $d_S F$ and the affine
residue of $\mathbb D U$ is killed by $C$. This is precisely
the low Laurent estimate in the ordered identity. No such
commutation has been used for $\theta$.

The relations are
$$
            \partial P=-B E,\qquad
            \partial E=-\mathcal G V,\qquad
            \partial V=0 .                                      \tag{3}
$$
For the proof first omit $\partial c+B\theta,\partial\theta$.
The ordinary two identities, $Bg=0$ and $P_2x=0$ give
$$
 \begin{aligned}
 \partial(P_2g)&=-B Sg,\\
 \partial(Sg+G\widetilde A)
          &=-G\widehat\beta g-Sx-G\{\mathbb D,\widetilde A\},\\
 \partial D&=-\widehat\beta x,\qquad \partial x=0 .
 \end{aligned}
$$
The first line is unchanged by adding $G\widetilde A$ after
$B$. This proves (3) for the omitted expressions, including
the off-diagonal term of (1). Finally $\partial(B\theta)
=-B\partial\theta$ and $\partial^2=0$. Hence (3) holds as
written. These signs follow the positive paired-residual
convention of [the inflow](inflow.md#the-projected-identity).

All four entries of (2) have nonnegative vector change. For
$E$ the terms where a tree cuts an old vector in $Sg$ and
$G\widetilde A$ have opposite signs by disjoint cuts. They
cancel also at change $+1$. The remaining tree acts only
on a vector supplied by the inner hexagon. In $D$ the gauge
anticommutator with $\widetilde A$ vanishes by gauge closure
of the pure leaves. The transport anticommutator with the
lowest tree is the prolonged variation by the two-current
vector on the nonvector slots and zero on the old vectors,
by [the point calculation](../four-spin/output-maps.md#passing-to-point-actions).
The other transport anticommutators start at change two.
The two ordered loop operations cannot cut an old vector.

To use (3) on point operators, first take inputs without old
vectors. At changes zero and one each operator acts trivially
on vector spectators, by the preceding calculation. At change
two a possible action on an old vector only occurs in the
transport anticommutator in $D$. On the point input there is
no such vector, and on a term in its differential with an
old vector this action first enters at three. Thus the
operator equations on point inputs hold through two explicit
vectors, with positive vector jets, including the outgoing
equation. In passing to the point one must keep the value of
the vector inside the prolongation in $D$. Constant external
translations cancel in the operator equation because the maps
commute with translations. The [grounded-vertex test](../four-spin/output-maps.md#passing-to-point-actions)
proves the point identities with free momentum at the old
insertion. It applies to $c$ and $\theta$ by the same current
formula, with the sums at the marked vertex fixed by the
unmarked ones.

## Translation modules for the augmented equations

Only divergence-free fields occur in the operator identities.
For a translation splitting of the **input gauge complexes**
allow projective fields as an auxiliary test and transform
each spinor as a scalar. In this test the ordinary bracket
of two spinors is a scalar as well. Thus the point gauge
differentials, including $\widehat\beta$, commute with the
auxiliary fields. For the rational term this uses the entire
momentum of the triple on the inserted slot, by the
[Jacobi insertion formula](../four-spin/ten-principal.md#the-rational-jacobi-insertion).
Principal parts and residue projections are colour operations.
Both the high filtration and the low local conditions are
preserved by this auxiliary action. This argument does not
require the hexagon to be equivariant for the auxiliary
fields on scalar spinors.

Here is the additional freeness check when the spinor jets
can have order zero. Filter the raw tensor spaces by **at
least** a prescribed number of spinor slots of positive order.
Total translations and the projective operators preserve
this filtration. In fact the projective operator on a scalar
momentum of degree $r$ acts by $(r-1)$ times a momentum
derivative, including zero on orders zero and one. On the
graded space every zero-order slot is constant, and all the
other slots have the positive-scalar norm of the
[translation argument](../README.md#why-integration-costs-no-additional-gauge-degrees).
For the Koszul differential of the five total translations
use exterior multiplication by the corresponding projective
operators as the homotopy. At exterior degree $l>0$ the
anticommutator on a graded piece is bounded below by
$l(N-4)$ where $N$ is the total derivative degree. All the
modules used below have more than four positive skew jets.
Thus this anticommutator is invertible on the graded spaces,
and by finite filtration it is invertible before grading.

This last conclusion passes to every subquotient preserved
by the two sets of operators. Indeed at fixed total weight
the inverse is a polynomial in the anticommutator on the
ambient finite-dimensional space. One may first bound the
finite pole sets and orders and take the union after the
calculation. The homotopy divided by the anticommutator
gives zero Koszul homology in positive degrees. Lifting
homogeneous generators modulo translations gives freeness,
also on gauge cycles, images and quotients. In particular
one may use integration on the point diagrams and the
prescribed gauge-cycle submodules before or after these
linear operations. This proof uses the filtration only
on the ambient tensors, so no signed projection or spinor
relative-momentum relation has to split by the number of
zero-order slots.

## One more ambient gauge degree

Use the [ambient spinor quotient](inflow.md#the-universal-operators)
with threshold $21$ on $L=2a+m+l$ for $a$ closed cycles,
Clifford degree $2m$ and relative order $l$. Its gauge
cohomology vanishes in skew degrees $20$ through **24**.
For the extra degree the [count](jacobi-triple.py) gives just
one high term at level 21 in degree 25, with five singletons,
two triples, seven two-form currents and no relative order.
No high term has level above 21 there. Above 21 use the
same exact sequence and singleton contraction. At 24 there
is no surviving term with only long odd paths on the spinors,
since the skew degree is even and negative transpose requires
an odd number of such paths at order zero. At exactly 21 the
[whole last-level contraction](../four-spin/nine-spin.md#the-whole-last-level)
applies first. Indeed after the Lie-degree restrictions only
the five singleton directions and metric currents occur there.
The high terms do not meet this page. The integer contracted
on that level is $21-2a>0$.

Write $\pi=\pi_{13}$. Use the ambient quotient on the
two-spinor output and $\pi B$ into the pure projection.
There are even operators $J,Z$ on (1) satisfying
$$
                  \partial J=\mathcal G,\qquad
                  \partial Z=\pi B J .                            \tag{4}
$$
Start on gauge cycles at effective degree 19. Extend to all
cochains at 18 and 17. In the table the middle column gives
the successive gauge degrees to solve for the right side
of the $J$ equation, including the outgoing test for the $Z$
equation. The last column is the only explicit vector degree
at which $Z$ can have a transport obstruction.

| Effective input degree | Spinor gauge degrees | Transport degree |
|---:|---|---:|
| 19, gauge cycles | 24, 23, 22, 21 | 2 |
| 18 | 23, 22, 21 | 1 |
| 17 | 22, 21 | 0 |

For example on a cochain at 18 move $J\mathbb D_{V,g}$ to the
right side of the first equation, where $\mathbb D_{V,g}$ is
the gauge differential in (1). Its input is a cycle at 19,
so was already treated. The operator differential now uses
only transport on this input and all differentials on the
output. Its right side is closed by (1) and (4) at 19.
For the second equation similarly move $Z\mathbb D_{V,g}$
to the right. Closure uses $B\mathcal G=0$. The same
procedure applies at 17.

The spinor steps use the gauge vanishing just proved. In the
pure projection the sole gauge group consists of thirteen
metric currents in degree 26. The input at effective degree
$q$ gives pure degree $q+9$ before removing explicit vectors
on the right of the second equation. Use homogeneous
translation generators and proceed by their derivative
degree as in the [universal operator construction](../four-spin/triple.md#universal-operators-on-the-paired-error).
On the dual of each generator the spatial slots are upper,
since every input index came from a derivative. The two
steps add two determinants. The base weight in the
[rank-four point calculation](../marked-scaling.md#point-assertion)
is at least twenty. Restriction is injective up to degree
two by codimension three. Thus all three transport groups
in the last column vanish. At degree zero this is the
vanishing of the remaining right side itself. This proves
(4) through its respective transport degrees. The construction
also gives the $J$ equation through every entry of the
middle column.

## The ordered source comparison

On gauge cycles $U$ of effective degree fifteen and on all
cochains of degree fourteen there are odd operators $Y,R$
such that
$$
 \boxed{\quad
       \partial Y=E+JV,\qquad
       \partial R=\pi(P-BY)-ZV .
       \quad}                                                     \tag{5}
$$
The two right sides are closed by (3) and (4). The first
uses the full augmented coefficient $V$, including $x$. For
$Y$ the degrees to solve are $23,22,21$ on the cycles and
$22,21$ on the preceding cochains. For $R$ the only possible
transport obstruction occurs at one and zero explicit vectors,
respectively, since $P$ has pure degree $q+12$. Its determinant
gain is three. Thus the same point proof works with base
weight at least thirty. In extending the odd operators, move
the already constructed values on the gauge differential to
the right with **minus** sign. This proves (5) through degree
one on cycles and degree zero on the preceding cochains.
It also gives the outgoing $Y$ equations through two and
one, respectively. The output of $R$ has pure degree $q+11$
before explicit vectors, so $R$ has just its zero-vector
part $R_0$ on cycles and is zero on degree fourteen.

In particular on a gauge cycle at fourteen the corrected
point expression $\pi(P-BY)-ZV$ is zero. At fifteen the
point expression is a gauge differential and its outgoing
one-vector equation is included. The construction does not
assert that $\pi\mathcal J$ vanishes separately.

Apply (5) to the fifth and sixth rows of the
[tangent-adjusted input](../four-spin/ten-four-ordered.md),
before dropping the rational component. Take the low
meromorphic choices with the fourth and fifth free poles
restored, as in the [fifth local comparison](../four-spin/ten-four-free.md#keeping-four-unchanged-through-seven).
Thus $\mathbb D_g U_5=0$. Write $A_6$ for the **shifted**
sixth source with sign
$$
             \mathbb D_g U_6+\mathbb D_X U_5=-A_6 .
$$
Here $\mathbb D_X$ denotes transport, distinct from the
high term in (1). The gauge differential of $A_6$ is zero.
If necessary the lower Laurent moves on the fourth
coefficient and its fifth source can be undone together.
Their poles are low by the whole-pair bound. The signed
fifth equation before moving them has
$\mathbb D_X(\mathcal P C_{\rm free}(4),0)=-(\mathcal P L,0)$
and so gives exactly the gauge-cycle assertion. A change
of the preimage by a full shifted boundary preserves this
equation whenever its fourth entry is kept fixed.

On $U_5+U_6$ the corrected projection of the ordered
Jacobi term and its companions (2) is therefore
$$
 \begin{aligned}
 [\,\pi(P-BY)-ZV\,]_5&=d_g R_0 U_5,\\
 [\,\pi(P-BY)-ZV\,]_6&=d_X R_0 U_5-R_0 A_6 .                   \tag{6}
 \end{aligned}
$$
In particular, modulo the differential of the fifth pure
coefficient the only remaining term is $-R_0 A_6$.
The spinor equation in (5) similarly gives
$E+JV=d_SY-YA_6$ through six, with the source term at six
alone. All operators in (6) act before substitution of the
old coefficient jets. Formula (6) uses the specified entries
(2). It does not identify other contributions to the actual
spinor or paired residuals or set their sum to zero.

## Replay

The [replay](jacobi-triple.py) checks the extra gauge degree,
the input and output ranges and the graded signs in (1)–(5).

~~~sh
python3 -IB jacobi-triple.py | cmp - jacobi-triple.log
~~~
