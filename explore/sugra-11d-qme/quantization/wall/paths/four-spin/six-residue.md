# A lift at six vectors modulo the seven-vector source

At determinant nine take four spinors, twelve positive skew arguments and six positive vector arguments. Let $C(6)$ be closed for the gauge differential $d_g^{\rm spin}$ of the abelian spinor ideal. Suppose the gauge class of $d_X C(6)$ has the crossed representatives specified below. It need not vanish. Then, after a full boundary starting at five vectors, the contact $G(C(6))$ has a formal gauge-closed lift in the [Clifford quotient](../clifford.md#the-filtration-by-symbol-order) with zero second contact. The five-vector primitive is gauge closed, so it does not change the four-spinor coefficient there. The higher changes in the wall equations must be retained.

## Two classes of representatives

Work on the gauge page of the [four-spinor complex](bundle.md), with actual coefficients. Write $r_i$ for the four spinor momenta and use the three independent centered momenta
$$
                r_i-\frac14\sum_{\substack{j=1\\\text{spinor slots}}}^4 r_j.
$$
Here the summation is over the four slots. A positive gauge insertion of momentum $k$ on slot $j$ shifts the $i$th coordinate by $(\delta_{ij}-1/4)k$, with $\delta_{ij}=1$ for equal slots and zero otherwise. Thus the gauge differential and the permutation projection are independent of the vector spectators. Switching to the previous eliminated-momentum coordinates is triangular in relative order. At a fixed vector weight the old skew momenta can still enter this switch.

First include the gauge classes with the following paired representatives. Extend the physical input by simultaneous reflection and zero on mixed chiralities, take the pairing $(12),(34)$ and lift by formal metric contractions. Require the **formal** gauge differential of the lift to be a sum of terms of the following kinds.

* The dependence on spinor momenta is only through the difference of the two pair sums and the total exterior end degree is at least twenty-two.
* Each pair has more than ten exterior ends, with arbitrary spinor derivatives.

A zero differential qualifies. This condition can be imposed separately for each pairing by permuting the alternating actual input. We need only project a given lift onto the two exchanges within the pairs and the exchange of pairs. Those projections preserve the condition, including after imposing momentum conservation.

Contract as in [the paired calculation](jacobi.md#an-arbitrary-four-spinor-input). In the gauge error the first trace requires at most ten ends, because only five skew actions can be inserted. Hence the second kind gives zero before the quotient. In the first kind there are no relative derivatives on the untouched pair. Its skew transpose therefore requires exterior degree $2\bmod 4$, so with at least twelve ends the degree is at least fourteen. The contact of this error vanishes in the quotient. By the oriented identity the contact of the chosen lift is gauge closed there. Pair exchange gives zero second contact. Changing an actual gauge representative by a boundary is allowed: lift its primitive by ordinary pairings and add the **formal gauge differential** of this lift. This leaves the condition unchanged.

Also include the following crossed representatives. Write tensors with their own pairings, then alternate the four chiral slots. In each summand one pair is a spin bracket $Q$, the other an even Clifford matrix with at most six ends. Spinor derivatives may act on pair sums. Require the gauge differential, taken formally in the diagrams, to be a sum of insertions of the metric Jacobi tensor on three spinors paired with a matrix on the fourth, with no derivatives on the spinors. We require the actual tensor to be gauge closed. This condition includes the zero formal differential.

One example is $\beta Z$ for a gauge-closed formal two-spinor $Z$ with no spinor derivatives and at most six ends. Indeed commuting the gauge derivative with the substitution of the spinor bracket gives only the metric Jacobi insertion on the spinors of $Z$. On skew slots the anticommutator is zero by equivariance of the bracket. Equivalently expand the square of the full gauge derivation on the generators. Its only defect is the cubic Jacobi expression on the spinor generator. Variations on metric currents which have already been completed may be removed separately, since they are formal gauge boundaries with the spin-metric completion as primitive.

Use the three contractions of [the bracket calculation](jacobi.md#contraction-of-the-bracket-source). A closed trace involving the bracket pair has at most six skew actions. If the other pair is closed, any omitted chiral volume leaves the bracket pair in the complementary exterior degree fourteen at zero relative order. A crossed contraction gives an ordinary open Clifford product. Thus these contractions lift the actual ones in the quotient. For the gauge error, if both contracted flags belong to the Jacobi tensor, apply [the plane sum](jacobi.md#contraction-with-the-jacobi-tensor) to the hexagon matrix. If one is the fourth flag, apply it to the skew part of the product with that flag's matrix. In the first case the matrix has degree at most ten. The plane sum vanishes in degrees two, six and ten before multiplying by the remaining matrix. In the second case those same three degrees vanish and any higher skew degree is discarded because no spinor derivative remains. This proves formal closure of the first contact. The second contact vanishes by pair exchange, with cyclic transposition for the crossed component.

Let $M$ be the physical gauge cohomology at twelve skew inputs, taking all spatial degrees. Let $M_0$ be the sum of the two subspaces just described. Both constructions commute with the positive transport action on the point complex. In fact a coefficient depending on the momenta of either pair only through their sum remains so under transport by the product rule. In Fourier variables the two shifts on the pair sum agree and the two vector factors add to the pair sum. A total spinor momentum can be put on the spectator momenta by parts. The Lie action on old skew arguments changes only the spatial jet labels. It cannot change the number of Clifford ends, and the gauge and vector differentials anticommute before evaluation. An undifferentiated Jacobi tensor stays undifferentiated after the common transport term is removed by zero divergence. These verifications also apply coefficientwise in the vector jets, since the gauge equation in centered variables does not use these jets. More explicitly write $\rho_i$ for the displayed centered momenta. For a vector with momentum $k$ and polarization $v$ the sum of the spinor variations on a polynomial $F$ is
$$
 \sum_{\substack{j=1\\ \text{spinor slots}}}^4
 \langle v,r_j\rangle
 \left(F\big((\rho_i+(\delta_{ij}-1/4)k)_i\big)-F((\rho_i)_i)\right).
$$
The missing common term is the simultaneous translation, canceled by total conservation and $\langle v,k\rangle=0$. At first order in $k$ the common part of $r_j$ cancels, giving the linear tensor action. At order $d\ge2$ replace the common part by minus a quarter of the total old skew and vector momentum. The old vector momenta in this substitution can raise the Lie weight by one further unit. All terms already raise it by at least $d-1$. Thus the quotient complex at fixed vector count uses the coefficient $M/M_0$ independently on each vector jet. Its Lie-weight-preserving differential is the ordinary bracket differential with only the linear coefficient action. We next bound its passive types.

## Residue at the paired root

Let $\mu$ be a passive spatial type occurring at six vectors. In particular $\mu_1\le15$. Suppose
$$
                         \mu_1\ge7,\qquad \mu_2\ge5 .
$$
By [the six-vector gauge support](seven.md#gauge-support), the cone in degree twelve has no such type. Therefore the shifted derived sections surject onto the indicated gauge cohomology. Take an equivariant lift in the physical component before restricting the chiralities.

Use the [paired frame](paired-roots.md#the-pair-frame). One can take the exterior model of a pair directly on the Clifford algebra with generators $L_v$ and $\mathrm iR_v(-1)^{\rm degree}$, where $L_v,R_v$ are left and right multiplication by $v$. Their creation combination is wedge multiplication, their skew actions are ordinary left and negative right actions, and the vacuum is $1$. Take the graded tensor product on the other pair. Use this model for the actual target of the comparison, with simultaneous orthogonal reflection acting on the exterior labels. In the Clifford representation on matrices this action is conjugation by the same implementing matrix on both pairs. It interchanges the four-positive and four-negative blocks by ordinary simultaneous reflection. To see why the phases of the vacuum in the earlier frame need not be inserted here, on a single pair of graded Dirac factors the change of model sends a matrix $U$ to $U(1-\mathrm i\chi)$ for chirality $\chi$. Indeed
$$
 (1-\mathrm i\chi)^{-1}\gamma_v(1-\mathrm i\chi)
                    =\mathrm i\chi\gamma_v .
$$
It takes $1+\mathrm i\chi$ to $2$ and intertwines both Clifford axes. On the four-positive block this change is just a scalar. Fix this scalar by the spin metric and make the simultaneous reflection extension **in the paired model**. The signed-permutation projector is unchanged on the positive block. In this model the two exterior counts are the two Clifford degrees in ordinary paired evaluation. One may project to even degree on each pair after taking the residue, since the four skew actions preserve these parities.

Write $T$ for multiplication by the empty mixed pair and $C$ here for the mixed contraction, with $[C,T]=16-\text{exterior degree}$. On the first rotation line take frames
$$
 g_0(z)=\begin{pmatrix}1&z\\0&1\end{pmatrix},\qquad
 g_\infty(s)=\begin{pmatrix}0&1\\-1&s\end{pmatrix},
 \qquad s=1/z .
$$
At infinity the second line is one of the two roots of the axis distinguishing the two pairs. The first line there is the opposite eigenline. In fact $g_\infty(s)=g_\infty(0)\exp(-s e)$ with $e$ the elementary upper matrix, so the local parameter of the single-axis formula is $t=-s$. Pure second rotations act trivially on both frames. On the overlap
$$
 g_\infty=g_0
 \begin{pmatrix}1&0\\-1/z&1\end{pmatrix}
 \begin{pmatrix}z&0\\0&z^{-1}\end{pmatrix}.
$$

Represent a lifted class by an overlap coefficient $B(z)$ of gauge degree twelve in frame $g_0$ and local corrections of degree thirteen. Use the formal residue of $\exp(zT)B(z)\,dz$ for its paired lift, with the sign of the canonical trace. This is a finite sum since $B$ is Laurent polynomial. It evaluates to the actual representative by the [Čech evaluation](paired-roots.md#a-simple-pole). The positive gauge actions intertwine with $\exp(zT)$ coefficientwise before evaluation: conjugation by the elementary raising is the finite adjoint string on each skew action. This follows also from the Clifford identities in large dimension since no closed empty-pair loop occurs in this conjugation.

The formal gauge differential of the residue receives nothing from a section regular on the first chart. For a term $s^j Y$ of the other correction with $p$ open paths, the remaining residue uses
$$
                  \exp(zT)\, z^{2p-18-j}\exp(-C/z)Y .
$$
Here the extra $-2$ in the exponent is the canonical twist. If $a$ raisings and $b$ contractions enter the residue, then
$$
 2p-18-j+a-b=-1,\qquad
 2p+2a-2b=2(17-w),\qquad w=p-j .
$$
It suffices to arrange that the correction at infinity uses only the active pair-sum momentum and has $w\le6$. Every term will then have at least twenty-two ends. In fact this arrangement is needed only through $j=19$. For every unmodified term with $j\ge20$, since $p\le13$,
$$
                   a=17-2p+j+b\ge 17-26+20=11 .
$$
Each raising creates one end on each pair **after** the contractions. Hence each pair has more than ten ends and its trace against the hexagon vanishes even with arbitrary spinor derivatives. This argument concerns the formal diagrams before evaluation. A change by a local gauge boundary modulo $s^{20}$ can be made by a polynomial primitive on the second chart, changing the overlap by its Čech differential. Indeed take the first twenty coefficients of a primitive in the completed frame. The local differential has regular entries, so its omitted tail affects only orders at least twenty.

## Excluding the higher local grades

At this root use the [single-axis inclusion](axis-local.md#the-local-subcomplex) followed by the [exterior first-jet projection](lattice.md#from-the-open-calculation-to-principal-parts). The reduced complex has only the pair-sum momentum. On it the integer $w=p-j$ is preserved even before projecting: splitting preserves path count, a one-end operation extends a path, and the creation term adds one path together with one local parameter. The diagonal action preserves path count. Thus projection and lifting can be done in each grade after completion.

For the local [torsion](root-torsion.md#filling-the-empty-factors) the grade is $k+1$ where $k$ perpendicular odd words use at least $3k$ letters besides the singleton. This gives $w\le5$ at thirteen letters. For the torsion-free test fix the positive-derivative current factors in the reduced complex. At the generic point, if there are no such currents, there are only exterior words and constants of size at least two. Their total width is at most six. Hence no type with $\mu_1\ge7$ occurs.

With at least one positive current, at most eleven letters remain for the open words and any constant currents. The torsion-free local classes can be represented at zero momentum order by the order-zero words including the active singleton. Indeed positive momentum order is torsion after the exterior projection. Use the [pure second rotations](lattice-three.md#the-second-rotation) on these representatives. They preserve the frame, and a physical term has an odd number of words in each of the three odd species, since the three counts have the same parity and the total letter number is odd. Thus at least two odd words are perpendicular, of length at least three each. There are at most five active singletons. If $w\ge7$ then $p\ge7$, and the remaining letters number at least
$$
                        2p-5+2\ge11 .
$$
Equality forces the five active singletons, two perpendicular triples and one positive two-form. The five singletons contribute one exterior column, so the width before the current is at most three. Its potential adds one box and its momentum adds one horizontal strip. Interlacing gives $\mu_2\le4$. This excludes the indicated type. Taking the physical component at this root is legitimate since the pure second rotations fix the line; there is no momentum replacement on order-zero words.

Consequently every local grade $w\ge7$ can be removed. At the remaining grades the local single-axis representative suffices through the indicated finite jet order. The finite residue therefore gives a paired lift of the first kind. A difference from the prescribed actual tensor by a gauge boundary is corrected by a lifted primitive as above.

## Transport in the quotient

Every possible passive type of $M/M_0$ at six vectors now satisfies $\mu_1\le6$ or $\mu_2\le4$. In the first case use [six momentum rows](../spin-ten/transport.md#six-rows) with $n=9-\mu_1\ge3$. The largest complementary entry is at most nine, so the active ordinary weights for the triple, double and single tests are at most $11,12,13$, respectively. In the second case the [seven-row calculation](seven.md#seven-momentum-rows) with one passive row applies. The possible linear terms are included in those tests. Thus passive transport cohomology in degree six is zero on this quotient. Filtering by Lie weight, removing the least remaining term first, proves the same for full transport. All coefficient spaces at fixed weight are finite.

If $[d_X C(6)]$ belongs to $M_0$ at seven vectors, the projected six-vector term is a cocycle in this quotient. Subtract the action of a five-cochain primitive, lifted equivariantly through the quotient to actual gauge cocycles. Apply the full boundary, and adjust by an actual gauge boundary at six vectors if needed. The resulting six-vector class belongs to $M_0$, giving the asserted simultaneous formal contact and zero composite. The argument uses neither a homogeneous outgoing equation on $C(6)$ nor a splitting of the Clifford kernel by trace length.

## The prescribed source

Use the [metric completion at five vectors](five-vectors.md). Here the gauge-closed input is $C(6)-P_6^{(2)}$ in that notation. Since $P_6$ is transport closed and transport commutes with the metric replacement,
$$
 d_X P_6^{(2)}=(d_X P_6)^{(2)}=0,\qquad
 d_X[C(6)-P_6^{(2)}]=-[\beta Z_7].
$$
In the [same point reduction](../lower-nine/) there is no pure $P_7$ by parity, hence no metric correction to the two-spinor input at seven vectors. A surviving $Z_7$ has no spinor derivatives. With $b,c$ the numbers of exterior triples and quintuples and $s,r$ the two- and four-form counts,
$$
                      3b+5c+2s+4r=13,\qquad b+c\ \text{odd}.
$$
Thus $b+c\le3$ and the marked Clifford degree is at most six. The gauge differential of each representative is zero formally by positive first-jet splitting and invariance of the currents. This gives precisely the crossed representative above. Removing the metric variation from it by the gauge primitive $Z_7^{(1)}$ gives the same class.
