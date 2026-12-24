# Simultaneous wall lifts through seven vectors

Use the [matched bulk solution](matching.md), the
[full tenth pair](high-ten.md) and the ordinary representatives
of the reduced ninth six-spinor term $Y'$ [through six](six-transport.md)
and [at seven](three-seven.md). Count vectors by $h$. All statements
below use $h\le7$ except where an outgoing equation or a lowering
tree is specified. We keep the seven-vector evaluation-kernel
error of the [constrained comparison](constrained.md).

## The complete source

Let $d_S$ be transport and gauge splitting with abelian spinors,
$\beta$ bracket substitution, and $\beta_D$ its part on old
metric slots. Write $C'(6)$ for the [reduced four-spinor row](six-reduced.md).
On ordinary triple pairings
$$
          d_S Y'=-(\beta-\beta_D)C'(6).
$$
The equation at six uses the free differential of the fifth row.
At seven it uses gauge closure of the ordinary seventh row. A possible transport
of $Y'_7$ enters at eight. Denote by $R_j$ the six-to-four
hexagon adding $j$ vectors. After removal of rows one and three,
the contributions at five, six, seven respectively are
$$
          R_0 Y'_5,\qquad R_1 Y'_5,\qquad R_2 Y'_5+R_0 Y'_7.
$$
In particular the two transport insertions on the five-vector
row cannot be omitted. Every term has an untouched original
pair with two Clifford ends and zero relative order. Its
derivatives use the pair sum. A closed spin component has at
most six actions. Thus with $R$ denoting the sum of the hexagon
placements and $G$ the four-to-two hexagon one has
$$
 d_S RY'=R((\beta-\beta_D)C'(6)),\qquad G RY'=0 .
$$
The first equality uses the adjacent oriented simplex faces
on the cut flags. The second follows by [pair exchange](six-contact.md#the-source-before-evaluation)
before identifying any of the ordinary pairings.

Write $\mathcal P$ for signed principal parts and take
$(B_A,Y_A),V,\Gamma$ from [(1) of the contact comparison](contact-match.md),
using its version with the original right-hand-side poles.
Set $B_Y=\mathcal P RY'$ and take $L_Y$ to extend its negative
Laurent polynomial at infinity, in that frame. Then
$$
 \mathcal A=(B_A+B_Y-\operatorname{pp}L_Y,\,Y_A-d_SL_Y),\qquad
 \mathbb D\mathcal A=0 .
$$
Indeed $\mathbb D(B_Y,0)$ cancels the displayed differential
there with its original poles, and the last change is
$\mathbb D(0,L_Y)$. The principal parts are finite. Closure
forces the rational component to be regular at infinity, and
it has one of the two grades at most six termwise by the
[whole-pair estimate](finite-pair.md#the-two-parallel-roots).
Its evaluated source is the complete one in
$d_SH_{10}^{[4]}=-\operatorname{ev}\mathcal A$. Denote by
$G(\mathcal A)$ the ordered contraction on the affine residue,
with full Dirac trace. The finite-pair calculation gives
$$
            G(\mathcal A)-d_SV=\Gamma,\qquad
                 BV=\operatorname{ev}V=0,
$$
where $B$ contracts the last pair. In this formula
$G_0(A\Delta_8)=-A G_0\Delta_8$ is included once, in $B_A$,
for $A$ the vector-lowering tree on two metric currents.
There is no additional copy of this tree on the error below.

## The two evaluation kernels

Apply the constrained comparison to $H_{10}^{[4]},\mathcal A$.
It gives $\mathcal U$ evaluating to $H_{10}^{[4]}$ and
$$
       \mathbb D\mathcal U=-\mathcal A+D_7,\qquad
       W=G(\mathcal U)-V .
$$
Here $D_7$ is a constrained gauge cocycle of zero evaluation
supported at seven. Anticommutation and exchange give
$$
       d_SW=\Gamma-G_0 D_7,\qquad BW=0,\qquad
                 \operatorname{ev}W=G_{\rm actual}(H_{10}^{[4]}) .
$$
For the last equality use [the physical extension](jacobi.md#an-arbitrary-four-spinor-input)
by zero on mixed chiralities. The statements with two external
spinors use the quotient by Clifford half-degree minus relative
order at least seven.

Write $H$ for the ordinary ninth input through four spinors,
$J=(J_0,J_2)$ for the matched tenth pair, $K_0$ for the pure
eleventh lift, and $K_2,L_0$ for arbitrary formal lifts of the
actual eleventh two-spinor and reflection-even twelfth pure
terms respectively. Use $T,T_2,T_3$ for the successive wall
derivatives. In the [second source](second-source.md) take
$S=\beta K_0+T^{[2]}J+T_2^{[2]}H$. Define
$$
 \begin{aligned}
 E &=d_S K_2+S+W,\\
 R_{\rm err}&=dL_0+T^{[0]}(K_0,K_2)+T_2^{[0]}J+
                      T_3^{[0]}H+\Phi(R_{12}).
 \end{aligned}
$$
Here $d$ is the pure differential and $\Phi(R_{12})$ is the
[full bulk substitution](../../twelve.md#the-actual-identity-and-simultaneous-changes).
Both errors have zero evaluation. For $E$ this is the second
source equation. For $R_{\rm err}$ the scalar traces give
the reflection average by the [first](../spin-contact.md),
[second](../second-contact.md) and [third](third-contact.md)
contact calculations. An omitted odd pure coefficient at ten
or eleven can enter from eight vectors by a lowering operation
only. Such an operation cannot give a second orientation tensor.
All terms on six spinors in the direct pure output are excluded
by internal valence.

By $d_SS=-\Gamma$ and the three derivative identities one gets
$$
           d_S E=-G_0 D_7,\qquad dR_{\rm err}=-B E .              \tag{1}
$$
In detail let $\delta$ act on a pair by
$(dK_0,d_SK_2+\beta K_0)$. The derivative of the pure contacts
is the sum
$$
 \begin{aligned}
 &-T^{[0]}\big(\delta K+T^{[0,2]}J+T_2^{[0,2]}H\big)\\
 &-T_2^{[0]}\big(\delta J+T^{[0,2]}H\big)-T_3^{[0]}\delta H .
 \end{aligned}
$$
In this expression the higher spinor terms of $J,K$ are set
to zero. The first parenthesis has zero pure term through
eight by matching, and its other term is $E-W$. The second
has zero pure term through eight and zero two-spinor term
through seven by the full tenth pair. A two-spinor input to
a pure second contact cannot lower vector count. The final
term vanishes by the ordinary third identity. The bulk term
differentiates to zero by the interior equation. Thus $BW=0$
gives (1).

The [seventh-vector triple](triple.md) now applies with third
entry **$-D_7$**. It removes both errors through six, including
the induced $-BY$ in the pure term on subtracting a two-spinor
boundary $d_SY$. Shifts $G D_6$ of the error are implemented by
the corresponding changes of $\mathcal U$ in the constrained
evaluation kernel. Use the current $D_7$ after these changes.
At seven take the ambient primitive
$d_g^S U=E_7+J_0^{\rm op}D_7$, with $J^{\rm op},Z^{\rm op}$
the universal operators of that calculation. The corrected
quantity is
$$
             \pi_{11}\big((R_{\rm err})_7-B_0U\big)
                                      - Z_0^{\rm op} D_7 .
$$
The [outgoing test](output-eight.md) gives transport closure and
exactness of this corrected projection. This leaves the projection
of the actual contacts to be computed.

For each actual change at nine by the negative full exceptional
differential of a primitive $U$, also subtract $TU,T_2U,T_3U$
at ten, eleven and twelve. At ten and eleven use the corresponding
shorter lists. In particular the six-spinor
changes at nine alter the tenth four-spinor term. The lower
pair at ten, the pair at eleven and the pure term at twelve
receive no contribution from those changes by the
[internal-valence bounds](../../twelve.md#vector-counts-and-internal-spinors).
If lower pairs or bulk terms are changed, use (1) on the
recomputed matched data.
