# Three constant field strengths in the last independent equation

Use the [lowering complex](lowering.md) and the
[coefficient convention](ward-two.md) for $I_s$. At seventh order
and unit coupling, with the same lower Ward choices, take any
solution through eleven field strengths on the full polynomial jets.
Write $Y_{11}$ for its eleven-form component. The following implication
holds without changing the six solved equations.
$$
 I_3Y_{11}=0\quad\Longrightarrow\quad
 d_0Y_{13}=-(R_7)_{13}-d_2Y_{11},\qquad I_3Y_{13}=0 .           \tag{1}
$$
Indeed the right side is $d_0$-closed and has at most three constant
field strengths. The four-loop and lower insertions in $(R_7)_{13}$
are differentiated on every field strength. In $d_2Y_{11}$ the new
pair has at least one derivative because the replaced vector does.
The proof below applies to **every** closed right side with this
constant-slot bound. The last two equations follow by the
[fixed-count theorem](../wall/extension.md).

## The cubic lifting statement

Let $f$ be a constant two-form and $D^-_f F=-\partial\iota_X f$,
$D^-_f X=0$. If a differentiated integrated symbol $R(f)$ has
fifteen slots, five vectors and degree three in $f$, then
$$
 D^-_f R(f)=0\quad\Longrightarrow\quad R(f)=D^-_f Y(f)          \tag{2}
$$
with $Y(f)$ differentiated on all fifteen slots, quadratic in $f$
and having four vectors. All equalities hold polynomially in $f$.

At generic nonzero balanced momenta the obstruction is
$\mathbb H^5(C(-2))$ for the projective complex $C$ on
$\mathbf P(\Lambda^2 V^*)$ of the [lowering test](lowering.md#balanced-momenta-and-the-auxiliary-skew-matrix).
Here $V$ is the five-dimensional space of vectors. Remove the finite
set of double incidences throughout the sheaf calculation. This
preserves the required degrees for the locally free complex. Denote
the remaining Grassmannian by $G$ and the individual incidences by
$Z_i$. Use $P,K,K_i,M,M_i,U,U_i$ of that calculation. Its cohomology
sheaf description gives the following diagonal.
$$
\begin{array}{c|c|c}
\text{sheaf degree}&\text{quotient test}&\text{torsion test}\\\hline
3&H^2(M(3))&0\\
4&H^1(M\otimes U(5))&H^1(M_i(3))\\
5&H^0(M\otimes\Lambda^2 U(7))&H^0(M_i\otimes U_i(5))
\end{array}
$$
The torsion in degree four must be tested with its outgoing
differential. We use its actual extension class below.

## The degree-five sections

Use the [conic of three-planes](ward-tail.md#the-linear-lifting-statement)
through a general $K$ with fixed line $L\subset K$. On the parameter
line $K$ splits as $\mathcal O\oplus\mathcal O(-1)^2$,
$P^*$ as $\mathcal O(1)^2$ and $\mathcal O_G(1)$ pulls back
to $\mathcal O(2)$. For $p_i(L)\ne0$ the slot $K_i$ splits
as $\mathcal O(-1)^2$. With $L\subset K_i$ it splits instead
as $\mathcal O\oplus\mathcal O(-2)$ with constant line $L$.
Indeed the two moving entries of $p_i$ are independent linear forms
for a general such conic. One can enforce this for either one or
two specified indices together. The nonvanishing determinant is
an open condition for each, nonempty by choosing the two moving
directions with arbitrary restrictions under that covector.
The resulting conic misses every incidence.

In $\Lambda^2U$ use the summands $\mathcal O,P^*,\det P^*$
from $U=\mathcal O^{10}\oplus P^*$. For the first choose a general
$L$. The maximal line degree is $-15+14=-1$. For $P^*$ choose
$L\subset K_i$ and project the $i$th slot to $K_i/L$.
The degree is at most $-16+14+1=-1$. Varying $L$ in $K_i$ kills
the section. For $\det P^*$ choose $L=K_i\cap K_j$ and project
both slots to their quotients by $L$. The degree is $-17+16=-1$.
Thus contraction of slots $i,j$ with $p_j,p_i$ respectively vanishes
for every pair.

Take four labels. In the dual of each two-dimensional slot the
three contractions towards the other labels define three distinct
lines, since the restrictions of any three momenta to a general
$K$ are independent. Choose a basis of two covectors $x,y$ in
each dual slot so that pairs $12,34$ use $x$ at both ends,
$13,24$ use $y$ and $14,23$ use $x+y$, up to nonzero scalars.
The first four contractions leave just the two components with
patterns $xyyx$ and $yxxy$. The $14$ contraction kills these
separately in the $yy,xx$ components of $23$. Thus the section
vanishes.

On $Z_i$ the conic of the [quadratic test](ward-two.md#the-second-lifting-calculation)
missing the finitely many removed points makes the fourteen remaining
slots $\mathcal O(-1)^2$. The maximal degree is $-14+12=-2$.
This removes the degree-five torsion sections.

## First cohomology in degree four

It suffices to show $H^1(M(5)\otimes E)=0$ for $E=\mathcal O,P^*$.
Use the tensor resolution by $[K\to\mathcal O\to\mathcal O_{Z_i}]$
in degrees $0,1,2$. All vector bundle cohomologies in degrees
zero and one may be computed on the full Grassmannian, since the
removed points have codimension six. For a partition $\lambda$
of length at most three let $S_\lambda$ denote the Schur functor
and $[\lambda]$ the slot Specht module. The two initial Bott entries
are $(9,8)$ or $(10,8)$ respectively, followed by
$(\lambda_1+2,\lambda_2+1,\lambda_3)$.

At resolution degree zero only $E=P^*$ contributes first cohomology.
The shapes are $(7,6,2),(7,5,3),(7,4,4)$ in that order. Project a
slot contraction to the branch obtained by deleting in the last row.
The only competing source comes from a preceding shape. Indeed
a first row of eight gives a repeated Bott entry. For shape $(7,i,j)$
the coefficient representation, ignoring a common determinant,
is $S_{(6-j,6-i)}V^*$. After deleting the last box it is
$S_{(7-j,6-i)}V^*$. Before evaluating the covector the map is
injective by the sequence $0\to K\to V\to P^*\to0$ tensored
with $S_{(7,i,j-1)}K(5)\otimes P^*$. Sections of the last term
vanish since the smaller initial weight before the Bott shift is
at most six. By the multiplicity-one rule for adding a box the
evaluated map is multiplication into the highest weight summand by
the nonzero covector. It is injective, as this multiplication
is the product of sections of the corresponding line bundles
on the irreducible full flag variety. The intersection over labels
of the kernels of the Specht projections is zero by irreducibility.
This proves the required kernel vanishing successively.

It remains to check exactness of the sections in resolution degree
one. The needed shapes at tensor powers fifteen, fourteen and thirteen
are respectively
$$
 (5,5,5),\quad (5,5,4),\quad (5,5,3),\ (5,4,4).
$$
For $E=\mathcal O$ the coefficient spaces after removing the common
determinant are respectively
$$
 \mathbb C,\quad V^*,\quad \operatorname{Sym}^2V^*,\
                              \Lambda^2V^* .
$$
For $E=P^*$ tensor these with $V$ and quotient by the identity
tensor in the mixed slots, with the indicated symmetry in the dual
slots. Here and below the identity tensor is the canonical map on
$V$. These descriptions follow by Bott. Contraction in a deleted
slot is multiplication by its covector with the indicated projection.
Indeed the coefficient map before evaluation is injective by
$K\subset V$ on sections, and the branch occurs once. All maps in
the comparison use the actual permutation signs.

Let $x_i$ be the component with slot $i$ omitted. For each $j\ne i$
project to the $(5,5,3)$ branch. The equation at the pair $i,j$
says that the projection of $x_i$ times $p_j$ equals that of $x_j$
times $p_i$, after the natural identification on the other labels.
In the scalar case the projection of $x_i$ is divisible by $p_i$.
In the vector case view $x_i$ as a vector-valued linear function
on $V$ modulo multiples of the identity. Restrict to $\ker p_i$.
The product with $p_j$ there is a scalar linear function times the
identity vector. Thus the projection sends every vector of $\ker p_i$
to a multiple of itself, first on a dense open and then everywhere.
Linearity makes that multiple constant. Subtract the identity term
to see the same divisibility modulo the identity. The annihilator
of all branch projections is zero on the Specht factor. Consequently
$x_i=p_i y_i$ with $y_i$ in the fourteen-slot Specht module, with
the additional $V$ factor if present.

The restriction of $[(5,5,5)]$ to fourteen labels is exactly
$[(5,5,4)]$. Hence each $x_i$ is the single-slot image of a
unique fifteen-slot section $s_i$. To compare $s_i,s_j$ use
the two-slot image of $s_i-s_j$, zero by the original matching
equation. The two restriction branches at thirteen labels have
multiplicity one. On them the two-slot map multiplies respectively
by $p_i p_j$ and $p_i\wedge p_j$. Both are injective on the
coefficient factor. In the vector case a fixed vector times
$p_i p_j$ cannot be radial unless zero. A fixed vector times
$p_i\wedge p_j$ cannot be an identity tensor wedged with a
covector unless zero, since the latter, when nonzero, has image
of dimension four. Hence $s_i=s_j$ for every pair. This proves
the section exactness needed at degree one, even without the
additional outgoing tests on $\mathcal O_{Z_i}$.

## The two-extension at the incidences

On $G$ form
$$
  T=\bigotimes_{i=1}^{15}[K\xrightarrow{p_i}\mathcal O]
                                             \otimes\mathcal O(3) .
$$
Each bracket is in degrees $0,1$. Its tensor has cohomology sheaves
$M(3)$ and $\bigoplus_i M_i(3)$ in those degrees, since the $Z_i$
are disjoint. The canonical map from the second sheaf to the
first shifted by two is the two-extension of this complex. It
induces the outgoing map
$$
       \bigoplus_i H^1(M_i(3))\longrightarrow H^3(M(3)).         \tag{3}
$$
For $C(-2)$ the outgoing differential on the image of these
torsion groups in degree four is (3) up to an automorphism
of the source and a sign.

Here is the verification, including the embedding in projective
space. Pull back the extension between cohomology sheaves three and
four of $C(-2)$ to the torsion subsheaf of the fourth. Regard all
the sheaves on the common projective open by closed direct image.
Near $Z_i$ choose three good rows spanning $K^*$, and eliminate
their invertible blocks. Their remaining differentials are the
regular sequence cutting out $G$, times invertible two-dimensional
factors, as in the [local calculation](lowering.md#cohomology-sheaves).
Tensoring their Koszul comparison with the other free complexes
reduces to the latter restricted to $G$, shifted by three. Good
remaining slots there split into their two cohomologies. In the
bad slot write the skew matrix locally as the direct sum of a
column and a row on the three normal entries of $p_i|_K$.
One may do this by taking one nonzero covector of the plane
modulo $p_i$ as the first covector of a frame on $V_i$. The other
covector modulo it and $p_i$ has the three defining entries of
$Z_i$, up to a change of frame and units. The column has no kernel.
The row contributes the kernel $K_i$ and the torsion cokernel
$\mathcal O_{Z_i}$. Its extension is exactly
$$
  0\to K_i\to K\xrightarrow{p_i}\mathcal O\to
                \mathcal O_{Z_i}\to0 .
$$
The other slots tensor this row with their kernels in the indicated
degree. Thus locally the restricted extension and the one from $T$
differ only by changes of frames.

To see that local detection suffices, let $A=M(3)$ and let $B$
be the sum of the torsion sheaves. Locally along $Z_i$ the target
is a free factor times $K_i$, of depth two in the three incidence
parameters, by the displayed sequence. On $G$ the sheaves of
extensions $\mathcal Ext^j(B,A)$ vanish for $j<2$. The same holds
in the ambient open by the extra regular Koszul resolution of $G$,
whose normal equations act by zero on the modules. In degree two
only the degree-zero part of that extra resolution contributes.
The displayed extension tensored with the good factors identifies
$\mathcal Hom(B,B)$ with $\mathcal Ext^2(B,A)$. This follows also
by applying $\mathcal Hom(B,-)$ twice, since the free terms on $G$
have no extensions below three from $B$. This identification is
global via the extension of $T$. The local calculation identifies
the pulled-back extension with an invertible endomorphism at each
point. In detail the row and the comparison identify the kernel
and cokernel by isomorphisms, so the connecting map on the local
extension modules is an isomorphism. The vanishing in degrees zero
and one makes the local-to-global map in degree two an isomorphism.
This proves the asserted comparison of (3).

Consequently it suffices to prove $\mathbb H^2(T)=0$. This removes
both $H^2(M(3))$ and the kernel of (3) by the exact sequence of the
two cohomology sheaves. In the original test
$H^1(M\otimes U(5))=0$ gives surjectivity from the torsion
cohomology to the entire degree-four test. Thus the comparison
also eliminates that whole test.

## The fifteen-slot contraction at twist three

Compute $\mathbb H^2(T)$ first on its vector bundle terms. At
resolution degrees one and two the tests on the diagonal are
$H^1(K^{\otimes14}(3))$ and $H^0(K^{\otimes13}(3))$, both zero.
The first part of each partition is at least five. The Bott
sequence begins with $7,6$, so its third entry is at least seven.
The only test left is the kernel of the contractions
$$
 H^2(K^{\otimes15}(3))\longrightarrow
       \bigoplus_{i=1}^{15} H^2(K^{\otimes14}(3)).
$$
The possible shapes are $\lambda=(15-j,\nu)$ with $\nu$ in a
two-by-four rectangle and $0\le j\le8$. Work in decreasing $j$,
projecting to the branch deleting the first-row box as in the
[one-twist calculation](ward-tail.md#the-two-contractions-with-one-extra-twist).
A different contributor would have larger $j$. Before evaluating
the covector the coefficient map is injective, by
$H^1(S_{(14-j,\nu)}K(3)\otimes P^*)=0$ from the Bott entries
$8,6,16-j$. For $j\le6$ there are at least five singleton columns.
Their covectors span, so the same polytabloid argument applies.

At $j=7$ the shape is $(8,4,3)$. Ignoring determinant factors the
coefficient is the traceless part of
$\operatorname{Sym}^2 V\otimes V^*$, with first-row deletion given
by contraction of either symmetric slot. This is the unique
nonzero equivariant branch. Pair with a polytabloid. Its four
singleton labels force both symmetric slots into the common
kernel line of four covectors. Alternate over one singleton and
the two labels of the unique double column. This gives zero,
since every tabloid in the column alternation has two of the
three labels in its first row. Grouping by the singleton label
gives three polytabloids with nonzero scalar multipliers. The
three other singleton covectors fix a two-dimensional subspace.
The three kernel lines in it are distinct, and their symmetric
squares are independent. The tensor paired with each polytabloid
is therefore zero.

At $j=8$ the shape is $(7,4,4)$ and the coefficient map is
ordinary evaluation of $V$. The remaining map is
$$
 V\otimes[(7,4,4)]\longrightarrow
 \bigoplus_{i=1}^{15}[(6,4,4)]_{\widehat i},
 \qquad \text{rank }125125=5\cdot25025 .                       \tag{4}
$$
The subscript denotes the labels with $i$ omitted. Here is an exact
certificate of the generic rank.

Use the Young seminormal representation over the field of 31
elements. Adjacent contents of difference $d$ give a scalar $1$
or $-1$ for $d=1,-1$. For an interchangeable pair the block in
the two tableau coordinates is
$$
 \begin{pmatrix} 1/d&1-1/d\\ 1+1/d&-1/d\end{pmatrix}.
$$
All denominators are units. The first-row projection $\pi$ at
the last label retains $9009$ of the $25025$ tableaux. Apply
the fourteen adjacent transpositions in increasing order for a
cycle $c$. Label the slots by $i=0,\ldots,14$ starting from the
last label and using successive inverse cycles, so their
projections can be taken to be $\pi c^i$.

With $z=9$ of order fifteen, use five coordinate labels
$e=0,1,2,4,8$ and the covectors
$$
 p_{i,e}=z^{ei}\left(1+t
       \sum_{\substack{\ell=0,\ldots,14\\\text{Fourier modes}}}
                                   d_{\ell,e} z^{-\ell i}\right).
$$
The integer array $d$ is given in the [rank replay](ward-three.py).
The cyclic eigenspace for eigenvalue $z^{-k}$ has dimension
$1671$ for $3\mid k$ and $1667$ otherwise, by the character
values $25025,20,20$ on powers $0,5,10$ and zero on the rest.
The replay verifies the projection of each eigenspace has that
full dimension. At $t=0$ the output mode $h$ therefore uses
the concatenated projections at $k=h+e$ modulo fifteen.
For $h=0,\ldots,14$ the kernel dimensions are
$$
 (0,0,0,1,0,2,1,1,0,1,2,1,1,1,1).
$$
In a kernel of mode $h$, multiply the five projected components
by $d_{j-h,e}$ and add to obtain the derivative in mode $j$.
Pass to the cokernel in that mode. For $j=0,1,2,3$ the stacked
ranks are $8,10,11,12$. This last number is the entire kernel
dimension. Hence no nonzero kernel vector lifts to first order.
An element of the rational function kernel could be scaled to
have nonzero constant term and would give such a lift. This proves
(4) over the rational function field and hence generically in
characteristic zero by the nonzero minor.

Every fourteen of the special covectors span at $t=0$, by the
polynomial degrees $0,1,2,4,8$ on distinct roots. Thus generically
one may balance the covectors by nonzero individual scalar factors.
These factors rescale the outputs without affecting the rank.
No special configuration is used in the incidence geometry.

Run `sh ward-three.sh | cmp - ward-three.log` here with a C++20 compiler,
NumPy and python-flint. The deterministic trial vectors are checked
by their ranks. All linear solves use field arithmetic. For the
matrix products the integer bound $9009\cdot30^2+30<2^{23}$
makes binary32 accumulation exact. On division by 31 the rounding
error is less than $1/31$ and integer quotients are represented
exactly, so taking the floor gives exact modular reduction.

This concludes the proof at generic momenta.

## Polynomial extension

Let $C_{m,q}$ denote the full balanced symbol modules with $m$ slots
and $q$ vectors and let $L$ now denote the linear functions on
constant two-forms. Use $D_f^-$ in
$$
 C_{15,2}\longrightarrow C_{15,3}\otimes L
 \longrightarrow C_{15,4}\otimes\operatorname{Sym}^2L
 \longrightarrow C_{15,5}\otimes\operatorname{Sym}^3L.          \tag{5}
$$
The first two maps are exact at their sources on the open with all
momenta nonzero, every three independent and the family spanning.
Indeed for two vectors the cohomology sheaves begin in degree
three. For three vectors and one power of $f$ only $H^0(M(3))$
is tested, zero by Bott. Both results hold also on the corresponding
open in lengths thirteen and fourteen and for fewer vectors with
the same twist $s-q=-2$, where $s$ is the degree in $f$.
For four vectors and two powers of $f$ in lengths fourteen and
fifteen, the only tests are $H^1(M(3))$, $H^0(M\otimes U(5))$
and $H^0(M_i(3))$. The first vanishes by the Bott sequence starting
$7,6$, since the partitions of $m,m-1$ have first part at least
five. The sections on $G$ vanish by the conic bound $-m+11<0$
and those on $Z_i$ by Bott. For three vectors and two powers
of $f$ in length fourteen use $H^0(M(4))=0$. For two or fewer
vectors no diagonal test occurs in these twists.

The two cokernels of the first two maps in (5) are reflexive.
Here are the depth details. Use the [balanced resolutions](ward-two.md#extension-of-the-class-of-primitives).
The first map is injective by generic injectivity and torsion-freeness.
Its cokernel has depth at least that of the three input modules
minus one. This suffices for depth two except at a generic single
zero slot, or at regular points of low codimension, where the
local splitting is described below. Thus it is reflexive.
The induced map from that cokernel to the third module is then
injective by generic injectivity. Its own cokernel has depth
at least the minimum depth of the three modules minus two.

For this second assertion, off zero momenta in codimension at
most three the first map is split injective. Indeed the spanning
failure and pair dependence have codimensions greater than three.
Even when a triple is dependent, remove all finitely many double
incidences as before. The support of the complex still starts
in sheaf degree three, since three good rows span on $K$ at
each point of $G$ and generate the normal ideal. The first
kernel is therefore zero on each such fibre. The resulting
depth loss in codimension three is at most one. In codimension
at most two all three-column tests hold, giving local freeness
of the two cokernels.

Along a single zero slot with the other momenta spanning and
every three independent, take that slot separately in each of
the first three modules. The diagonal pieces of the complex are
the other fourteen slots in vector counts $2,3,4$ or $1,2,3$,
tensored by the fixed zero-slot module. Before tensoring, the
first two arrows are split exact at their sources near the
point, by the preceding fibre tests. Here the fourteen nonzero
momenta need not stay balanced in the neighbourhood. The tests
use only the skew restrictions and remain valid. The additional
map converting the selected form to a vector makes the full
complex triangular. Its diagonal split injections and their
split quotients give the same successive splittings for the
whole complex by triangular elimination. More explicitly, cancel
the two diagonal source-to-image isomorphisms for the first
arrow, then those for the second. Off-diagonal terms are removed
by subtracting their composites with the inverses. The second
map on the cancelled first images is zero by the complex identity.
Thus both cokernels have depth at least two there. On the
remaining single-zero-slot locus the codimension is at least
$5+3$, with projective dimension at most three for the modules.
For $k\ge2$ zero slots off the total origin the depth is at
least $5k-3k$, and at the total origin it is at least
$70-45=25$. These estimates suffice even with the depth loss
of two. The depth and local freeness assertions prove reflexivity
over the regular balanced base.

The class of $Y(f)$ modulo the image of the second arrow of (5)
is unique at generic momenta. It is regular in codimension one
by the four-vector fibre test and local linear inversion. It
therefore extends in the reflexive cokernel. Affineness gives a
polynomial representative. The required equality then holds
everywhere by torsion-freeness in the target. The same argument
with one preceding arrow gives the quadratic test at length
fourteen with three or four vectors, and with no preceding arrow
the linear test at length thirteen with at most three vectors.
In each of these shortenings the depth loss is smaller. On a
single zero slot one needs only the two-vector kernel test at
length thirteen. Uniqueness for the linear test uses the kernel
at at most two vectors, also valid at length twelve.

## Positive representatives and the transport equation

Insert a constant in any slot $i$ of $Y(f)$, allowing a vector or
a field strength, with the original slot parity retained. Since
$R(f)$ is differentiated, the restriction is in the quadratic
kernel at length fourteen. Write it as $D^-_f Z_i(f)$ by the
preceding shortening. On a pair of constants $i,j$ the difference
of the restrictions of $Z_i,Z_j$ is in the linear kernel at
length thirteen. Write it as $D^-_f W_{ij}$ with $W_{ij}$
independent of $f$. On a triple the alternating sum of the
restrictions of $W$ is zero by uniqueness at length twelve.
Use labelled restrictions throughout, keeping the spectator
factors in their original order so that they commute with the
differential on the remaining slots.

For clarity, the first two matching conditions lift on these
balanced modules. Take the complex from the positive tensor to
the full tensor, then to the direct sum over one constant, then
two, then three, with alternating restrictions. Off the total
origin eliminate any nonzero slot. The remaining blocks are
independent and the complex is exact through the pair term by
tensoring the individual short exact sequences. At the origin
the positive tensor has depth at least $15-5=10$. The next
three terms have depths at least $25,23,21$, respectively, by
the full tensor resolutions. The first inclusion is injective
by torsion-freeness. Its cokernel has depth at least nine. The
kernel of the induced next map from that cokernel is supported
at the origin and hence zero. Repeat, with depths at least eight
and seven for the successive cokernels. This proves the asserted
matching, including that the simultaneous kernel of single-slot
restrictions is the positive tensor.

First lift $W_{ij}$ to single-slot $W_i$, and replace $Z_i$ by
$Z_i-D^-_f W_i$, using the displayed alternating convention for
the differences. Then lift the matching $Z_i$ to one $Z$.
Subtracting $D^-_f Z$ from $Y$ makes it differentiated in every
slot. Homogeneous projection, permutation projection and taking
special-linear invariants preserve this construction in the
finite graded spaces. This proves (2).

For a $d_0$-closed right side $A$ of (1), $I_4 A=0$ gives
$D^-_f I_3 A=0$ and $I_3 A$ is differentiated in every remaining
slot. Apply (2) to $I_3 A$. Polarize the two explicit copies of
$f$ in a positive density representative of its preimage and
replace them by two $F$ arguments to obtain $B$. Then
$I_2 B=Y(f)$ and $I_3 B=0$. Using
$I_s d_0=d_0 I_s+D^-_f I_{s-1}$ gives $I_3(A-d_0 B)=0$.
The [two-constant calculation](ward-two.md) removes this remainder.
This proves (1). Neither the [free-current projection](../odd/through-eleven.md)
nor the changes of the power-seven generators alone give the
hypothesis $I_3Y_{11}=0$ on their output.
