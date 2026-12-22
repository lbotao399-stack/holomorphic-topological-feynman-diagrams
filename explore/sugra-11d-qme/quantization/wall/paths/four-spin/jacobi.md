# The spinor Jacobi term in the first contact

Use the [ninth pair](../../eleven.md) with $dP=0$, $d_S Z+\beta P=0$ in every Clifford grade. The differential $d_S$ treats spinors as an abelian ideal, and $\beta$ inserts their bracket into one skew argument. Write $T^{[2]}(P,Z)$ for the two-spinor output of the first contact with all higher inputs set to zero, and $V=T^{[0]}(P,Z)$ for the reflection-even pure output. Denote by $G$ the part taking four spinors to two.

In the [formal Clifford algebra](../clifford.md) of contractions at dimension sixteen let $2m$ be the exterior degree and $l$ the relative spinor momentum degree. Then
$$
             d_S T^{[2]}(P,Z)+\beta V+G(\beta Z)=0
                         \pmod{m-l\ge7}.                              \tag{1}
$$
Here $G(\beta Z)$ uses the three pairings below, with closed spin traces given by $128$ times the Clifford scalar.

## The differentiated identity

Use the [first contact proof](../spin-contact.md#why-the-identity-is-formal), in large orthogonal dimensions divisible by eight with the same metric bracket and chiral spinor. Differentiate the [heat identity](../../heat.md#the-two-identities) and retain the two-spinor output at relative order one. The composition of the two first derivatives gives the left side of (1). Indeed the order-zero action on the input has components
$$
                 (dP,d_S Z+\beta P,\beta Z)=(0,0,\beta Z)
$$
at the specialization. Take arbitrary inputs in the differentiated identity before specializing. Independence of pairings and exterior covariants at fixed arity in sufficiently large dimension, followed by separation of the powers of the spin dimension, gives identities of formal contractions. Only then impose the pair equation.

The Hessian against the order-one defect involves the open bracket. It can use only the pure and two-spinor parts of that defect. Both vanish formally at the specialization by the [lower wheel test](../second-contact.md#the-hessian-terms). For the Hessian against the order-zero defect a tree cannot leave just two spinors. That defect is the metric Jacobi tensor on four spinors. In the hexagon it must supply two internal spinors and both external spinors. Every other internal edge is then a spinor edge, so the second mark uses $Z$. The Jacobi vertex has no derivatives. All dependence on the two uncontracted spinors is through the product of their fields at one point. Derivatives of this product can be transferred to the other arguments, giving $l=0$ exactly.

## Contraction with the Jacobi tensor

For the rotation plane labelled $i<j$ in an orthonormal frame let $T_{ij}$ be its spin action, so $2T_{ij}$ is the Clifford product of the two basis vectors with the orientation of the plane. The fixed inverse metric on the skew algebra gives the same scalar on every plane. The following cancellations hold before multiplying by this common factor. Write $\operatorname{Tr}_S$ for the scalar trace with dimension $128$.

The intervening spin kernel can be replaced by its skew part $U$ since the two contracted slots alternate. For one plane the contraction is
$$
                    -\operatorname{Tr}_S(T_{ij}U)T_{ij}
                               +2T_{ij}UT_{ij}.
$$
Indeed the direct pairing of the skew tensors gives the negative trace. The two crossed pairings have opposite alternation signs but interchange the two slots of $U$. Each gives $T_{ij}UT_{ij}$ by skew transposition.

On a Clifford monomial of exterior degree $k=2m$ the transpose sign requires $k=2\bmod4$. In the scalar trace term only $k=2$ contributes. On a plane meeting the monomial in $t$ directions, $4T_{ij}UT_{ij}=(-1)^{t+1}U$. Thus
$$
 \begin{aligned}
    2\sum_{\substack{1\le i<j\le16\\\text{rotation planes}}}
            T_{ij}UT_{ij}
     &=\tfrac12\left[k(16-k)-\binom{k}{2}-\binom{16-k}{2}\right]U\\
     &=\tfrac14\left[16-(16-2k)^2\right]U .
 \end{aligned}
$$
In dimension $N$ this calculation replaces $16$ by $N$ on every fixed exterior degree. The polynomial identity therefore specializes even on formal terms of degree greater than sixteen. The direct sum is $128U/4$ at $k=2$ and zero otherwise. The three values needed are
$$
 \begin{array}{c|rrr}
 k&2&6&10\\\hline
 \text{direct}&32&0&0\\
 \text{crossed}&-32&0&0
 \end{array}
$$
All higher skew degrees have $m\ge7$ at $l=0$. At $k=14$ the formal sum is $-32U$ and the chiral volume term restores $32U$ on the actual representation. Thus dropping the volume term outside the stated quotient would be incorrect. The [word test](jacobi.py) checks both trace parts and both crossings on [all 16256 skew words](jacobi.log). This proves (1).

## Contraction of the bracket source

On $\beta Z$ label the old spinor pair and the new bracket pair separately. Use the Hessian of the alternating coefficient, keeping all choices of the two internal flags with their original signs. Only a hexagon can consume two spinors. All five remaining vertices act on the spinor representation, or by scalar transport.

* If the contracted pair is the new bracket pair, the closed trace uses at most six spin actions. Its volume part is zero.
* If it is the old pair, the two remaining spinors enter through the bracket. Transfer all derivatives off that bracket. Any omitted volume trace gives a reflection-odd adjoint coefficient of order zero, represented by exterior degree fourteen on the remaining spinors.
* If one spinor is contracted from each pair, the two spin matrices are connected by an open chain. Multiply in the ordinary Clifford algebra. Restricting this chain to positive chirality is its actual action, with no separate trace operation.

Thus $G(\beta Z)$ evaluates to its actual value in the quotient, including differentiated $Z$. For $T^{[2]}(P,Z)$ a closed spin cycle would require both internal spinors of $Z$ and no external spinors elsewhere. This cannot give the specified output, so the ordinary open products suffice. A reflection-odd pure output contributes to $\beta V$ only in the discarded grade by the same bracket argument.

## An arbitrary four-spinor input

For the actual coefficient $C$, extend the tensor on four positive spinors by its simultaneous reflection on four negative spinors and zero on mixed chiralities. Regard ordered pairs as endomorphisms with the invariant spin metric. This extension is orthogonally equivariant. Choose a formal metric pairing lift on the skew labels and the two groups of Clifford ends by the orthogonal invariant theorem. Project to antisymmetry within each pair, including momentum exchange, and symmetry under exchange of pairs. These projections commute with evaluation. They require no formal identity for an exchange of just the middle two spinors.

Contract the first pair by the hexagon with its original Hessian multiplicity, taking the **full Dirac trace**. Restriction of the remaining pair to positive chirality selects exactly the desired trace on the first pair. On the second contraction $T^{[0]}(0,-)$ takes half the Dirac trace. Consequently for the resulting formal lift $G(C)$,
$$
                       T^{[0]}(0,G(C))=0 .                            \tag{2}
$$
In fact on each assignment the two hexagons insert the same operation of odd degree, with just the fixed trace ratio two. Exchanging their five unmarked inputs reverses sign. This remains true with differentiated pairs. Before momentum elimination the two sets of flags in $C$ receive their two independent [simplex currents](../oriented.md#the-simplex-identity), since each hexagon's momentum transfer is the negative total of its own unmarked arguments. Only the original total conservation in $C$ is shared. Thus exchanging the two simplex integrations and the pairs leaves the polynomial unchanged and reverses the ghost sign. For the three-pairing rule on $\beta Z$ the same cancellation uses the scalar spin trace on each closed component. A single component meeting both pairs is transposed or cyclically permuted by the exchange.

On paired lifts the hexagon satisfies $d_S G+G d_S=0$ when the four-spinor differential on the right acts on the chosen lift. Indeed polarize the [oriented identity](../oriented.md#the-simplex-identity) on the spin representation by the Hessian in the contracted pair. Its differential is the Hessian of the coefficient differential with the two actions on the contracted flags removed. Those actions are precisely the two adjacent compositions in the simplex identity. The other pair is a spectator with its ordinary differential. The calculation uses only the representation identity and the product rule.

For the actual ninth equation $d_S C=-\beta Z$. To use (1) with $S=T^{[2]}(P,Z)+G(C)$ one still needs the formal identity
$$
                         d_S G(C)=G(\beta Z)                         \tag{3}
$$
in the quotient through six vectors, compatible with (2). Evaluation alone gives (3) only on actual coefficients. In particular the paired lift of a differential need not agree with the differential of a chosen lift. The [lower removal](../lower-nine/) makes the right side zero through four vectors but does not identify the kernel of evaluation there.

Run the [replay](jacobi.py) with Python 3 and compare its output with [the record](jacobi.log).
