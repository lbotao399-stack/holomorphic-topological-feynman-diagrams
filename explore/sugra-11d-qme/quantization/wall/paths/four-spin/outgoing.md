# The outgoing differential of the corrected metric coefficient

Use $B,G$ and $J_j,Z_j$ of the [seventh-vector calculation](triple.md).
In this section $J$ with no subscript denotes the **tenth pair**
of [the two-spinor source](second-source.md). The two uses will
not occur in the same operator expression. Keep abelian-spinor
differential $d_S$ and the constrained [shifted
differential](constrained.md) $\mathbb D$. Put
$$
       \partial(R,E,D)=(dR+BE,\ d_S E-GD,\ \mathbb D D).
$$
Then $\partial^2=0$ by the two contact identities and $BG=0$.
Use the quotient $m-l<7$ on two spinors.

For a matched source $\mathcal A$ at ten and contracted
subtraction $V$ with $BV=0$ take
$$
\begin{aligned}
 R&=d\widetilde H_{12}+T^{[0]}(K_0,0)+BK_2+T_2^{[0]}J
                                 +T_3^{[0]}H+\Phi(R_{12}),\\
 E&=d_S K_2+S+G\mathcal U-V,\\
 D&=-\mathcal A-\mathbb D\mathcal U,\qquad
 S=\beta K_0+T^{[2]}J+T_2^{[2]}H.
\end{aligned}                                                       \tag{1}
$$
Here $H$ uses the ordinary ninth pairings. $\mathcal A$
includes the [extra tree](contact-match.md#adding-the-other-terms)
once with positive sign. The third component in (1) has the
**opposite** sign to the residual in (2) of the constrained
comparison. Indeed $G\mathcal A-d_S V=-d_S S$ gives
$d_S E=-G\mathbb D\mathcal U-G\mathcal A=G D$.
The changes used to remove the lower errors are total boundaries.
For example subtracting $\partial(0,Y,T')$ subtracts $BY$ in
the first position, $d_SY-GT'$ in the second, and $\mathbb D T'$
in the third. No change in $\partial(R,E,D)$ results.

Suppose $\partial(R,E,D)=0$ through seven and apply the reduction
in the seventh-vector calculation, making $(R,E,D)$ zero through
six. All three entries of (1) can be extended arbitrarily at
eight within their respective complexes. Put
$$
                   (P,F,K)=\partial(R,E,D)_8 .
$$
Then $d_g P=-B_0 F,\ d_g^S F=G_0 K,\ \mathbb D_g K=0$.
No evaluation-kernel condition at eight is needed.

## The ambient map

For this calculation construct the operators in
[(2) of the seventh-vector calculation](triple.md#universal-operators-on-the-paired-error)
on **all** constrained gauge cycles of effective skew degree
fourteen. This enlargement concerns just the projection. In
fact the ambient vanishing in degrees seventeen through nineteen
uses neither evaluation nor passive bounds on the source.
$G$ still anticommutes with $\mathbb D$ and $BG=0$ on all
constrained sections. The [auxiliary actions](constrained.md#the-point-modules)
give the same translation splittings, and the dual generators
still have only upper spatial indices. The rank-four argument
for $Z$ therefore applies with determinant gain two. Restrict
these choices back to the evaluation kernel for the original
reduction. The estimates on the seventh transport image are
required only on this restriction.

For a point triple $(P,F,K)$ as above define
$$
 \begin{aligned}
  d_g^S U_8&=F-J_0 K,\\
  I(P,F,K)&=\pi_{11}(P-B_0 U_8)+Z_0K .
 \end{aligned}                                                       \tag{2}
$$
As before, $U_8$ uses only the ambient quotient. The map
annihilates all point boundaries
$$
                (d_g C+B_0 Y,\ d_g^S Y-G_0 T',\ \mathbb D_g T').
$$
Indeed the first two inputs $C,Y$ give zero by skew degree,
and the map on $T'$ alone is the equivariant operator of the
[boundary argument](triple.md#gauge-boundaries-and-the-point-image)
with determinant gain two. The proof uses only the same
translation splitting and the two contact identities on gauge
primitives. These statements descend to integrated cochains
with vector spectators by the split point comparison. In
particular changing the eighth extension in (1) contributes
zero to (2).

## The one-vector homotopy

At seven take $d_g^S U=E_7-J_0D_7$ in the ambient quotient.
For computing (2) choose $D_8=0$. A permissible choice is
$$
                         U_8=E_8-d_X^S U-J_1D_7.
$$
Indeed $d_g^S J_1=G_1-d_X^S J_0+J_0 d_X$ gives
$$
  d_g^S U_8=d_g^S E_8+d_X^S E_7-G_1D_7-J_0d_XD_7=F-J_0K .
$$
Thus
$$
 \begin{aligned}
 I(P,F,K)
 &=\pi_{11}\big(d_X R_7+B_1 E_7+B_0 d_X^S U+B_0J_1 D_7\big)
                                                   +Z_0d_X D_7\\
 &=d_X\left\{\pi_{11}(R_7-B_0 U)+Z_0D_7\right\}.                 \tag{3}
 \end{aligned}
$$
The first line uses $\pi_{11}d_gR_8=0$. In the second use
$E_7=d_g^SU+J_0D_7$ and the one-vector identities
$d_X B_0+B_0d_X^S=-d_g B_1-B_1 d_g^S$ and
$d_X Z_0-Z_0d_X=\pi_{11}(B_1J_0+B_0J_1)-d_gZ_1$.
Both remaining pure gauge boundaries start at twenty-one skew
letters. In particular the term $-J_1D_7$ in $U_8$ is necessary.

## A source test with the unknown lifts eliminated

The full wall substitution is closed through eight by the
[interior identity](../../twelve.md#all-lower-bulk-insertions).
Subtract the total boundary $\partial(\widetilde H_{12},K_2,
-\mathcal U)$ in (1) **before** computing $\partial$. The
three entries to insert in (2) become
$$
 \begin{aligned}
 P&=\Big[d\big(T^{[0]}(K_0,0)+T_2^{[0]}J+T_3^{[0]}H\big)
                                             +B(S-V)\Big]_8,\\
 F&=[d_SS+G\mathcal A-d_S V]_8,\\
 K&=-[\mathbb D\mathcal A]_8 .
 \end{aligned}                                                       \tag{4}
$$
Here $[\,]_8$ selects eight vectors. Even if $V$ is specified
only through seven it can be extended by zero. If the source
is specified only through seven its eighth extension can be
chosen freely in the constrained complex. Formula (4) eliminates
all unknown twelfth, eleventh two-spinor and tenth four-spinor
lifts. The remaining test for metric closure is precisely
$I(P,F,K)=0$ on the known lower sources.

A useful sufficient condition for a summand is a point map from
a translation-split module of coefficient jets with only covariant
derivative indices, equivariant under positive divergence-free
fields up to point boundaries. If the maps are translation-linear
and give a strictly positive determinant gain, (2) on that
summand is zero. Indeed (2) kills the point boundaries and is
equivariant by (3). Filter input generators by derivative
degree and apply the same degree-zero rank-four test as on
$T'$. The base weight is $10(b+v+u)>0$ for gain $b$, vertical
ghost count $v$ and vertical upper slots $u$. As usual this
argument must precede substitution of the independent inputs.
