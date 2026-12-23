# A simultaneous lift of the four-vector source

Use $C(h)$ for the four-spinor coefficient on $h$ vectors, $Z_h$ for the two-spinor coefficient, and $P_h$ for the pure skew coefficient. Keep the [three-vector removal](three-vectors.md) and [five-vector classification](multi-five.md) at determinant nine. There is a representative $C(4)$ built out of the following terms.

* Products of exterior first-jet words with fixed invariant spin tensors and any jets of the two closed currents $D,C_4$.
* Two of the [marked bilinears](paired-roots.md), with derivatives on either entire product, and arbitrary jets of the old currents.

Its vector differential equals the [bracket source](five-source.md#the-gauge-page-equation) in free coefficients, including derivatives on all fourth traces. This assertion permits a nonzero $C(4)$. A primitive for an individual uncoupled triple is unnecessary.

## The source is closed before colour evaluation

Work temporarily with independent odd three- and five-forms in place of $[Q,F,F,F]_4,[Q,F,F,F,F,F]_6$. Treat the marked tensors $[Q,Q,F,F]_4,[Q,Q,F,F,F,F]_6$ as independent even forms with no differential constraints. Give all four forms their natural vector transport. Keep the closed two-form $D$ and closed fourth trace $C_4$ free. On their jet algebra use the odd variation $\delta$ with the following nonzero values.
$$
\begin{aligned}
  \delta C_4&=4\partial[Q,F,F,F]_4,\\
  \delta[Q,F,F,F]_4&=\tfrac32\partial[Q,Q,F,F]_4,\\
  \delta[Q,F,F,F,F,F]_6&=\tfrac52\partial[Q,Q,F,F,F,F]_6 .
\end{aligned}
$$
These are the explicit variations on the skew letters other than the metric current. In particular $\delta^2 C_4=6\partial^2[Q,Q,F,F]_4=0$. The left derivation commutes with jet differentiation and anticommutes with $d_X$ by naturality of the exterior derivative.

After [singleton removal](../lower-nine/#reduction-to-point-transport) the two-spinor equation at six vectors is
$$
                      d_X Z_5=-\delta P_6 .
$$
In fact the spin metric part of $P_6$ removes its entire metric variation. The remaining equation holds on the free single paths with all current orders. The triple term is the [first descent equation](../oriented.md#the-two-tangent-operators) and the quintuple is closed. This gives
$$
               d_X(-\delta Z_5)=\delta d_X Z_5=-\delta^2 P_6=0 .
$$
In particular integration by parts on two varied fourth traces is already accounted for on free jets.

## The coefficient complex

Use the following vector transport complex, with the same weight and degree as the actual gauge group at fourteen skew letters.

1. Take the [selected open representatives](source-colours.md#keeping-all-currents) through eight open letters and tensor with all jets of old currents, to reach fourteen letters. The open coefficients are independent labels with the linear tensor action. Take the prescribed two even marked forms as the corresponding copies. Use the triple product below for the prescribed alternating pair of triples, omitting that copy here. A representative with no spinor derivatives uses the spinor product at the integration point. Its scalar coefficient therefore transforms by point transport.
2. Allow products of two arbitrary jets of the odd three-form with $(s,r)=(4,0),(2,1),(0,2)$, and one jet each of the odd three- and five-forms with $(s,r)=(3,0)$. Here $s,r$ count the old $D,C_4$. Use the integrated quotient including odd exchange. On two polarized slots this quotient can be taken by eliminating the whole momentum of the second slot. It is unrestricted, so this removes exactly the five total derivatives. Exchange acts by the usual change of eliminated momentum. This quotient includes relative order zero.

Call the evaluation on the actual four-spinor gauge cohomology $\Phi$ in this calculation. Substitute the marked traces in the second group and the chosen actual tensors in the first. The map commutes with $d_X$. Indeed the chosen words have only positive first derivatives, while the marked products use full Lie derivatives on all their jets. After integration by parts the common vector value cancels. The right side $-\delta Z_5$ belongs to this complex: one variation on an intact fourth trace leaves a pair of the indicated odd forms with all derivative placements. A variation on the explicit letters leaves just the corresponding even form.

## Lifting the inhomogeneous equation

On the [two passive lists](source-types.md#which-types-are-needed) the map $\Phi$ is surjective on the first and injective on the second. To see this, compare first to the shifted bundle at fixed Lie weight. On the section quotient the [root calculation](paired-roots.md#the-physical-projection) gives all required classes on the first list and is injective on the products with positive relative order on the second list. There is no additional torsion-free section on the first list. At order zero the product of two triples is the prescribed copy of the exterior square. The triple with quintuple at that order has no multiplicity on either list. The remaining sheaf degree is therefore exactly the [selected first-jet map](source-colours.md#keeping-all-currents) on both lists. Compose with the [evaluation bounds](source-types.md#evaluation).

For detail on the filtrations, take the smallest Lie weight, then the highest open spatial degree on the section quotient. In the exchange of two products any momentum transferred to an old vector uses a smaller Lie weight in the original expression. A transfer to an old current decreases the relative order. The leading term of the exchange therefore has precisely the sign and symmetry of the two words at that order. This proves the section comparison even when the coefficients contain derivatives on vector arguments. The degree-one sheaf comparison uses all jets of the old currents at once and keeps their zero orders.

At the transport level use the cochain mapping cone of $\Phi$ with the actual gauge group unshifted. In degree four a cocycle is an actual four-cochain and a free five-cochain, with the latter closed and evaluating to the differential of the former. On each fixed Lie weight the cone cohomology vanishes in this degree: the cokernel on passive transport degree four and the kernel on passive degree five are both zero by the two lists. The filtration ends at weight at most $45$ since the coefficient has nonnegative spatial degree. Thus the total cone cohomology vanishes in degree four as well. This argument includes the positive linear degrees and the extra weights six and seven. It makes no assertion of a gauge comparison isomorphism on arbitrary higher Taylor types.

Apply this to the actual class $[C(4)]$ and to $-\delta Z_5$. We obtain a free four-cochain and an actual three-cochain on the gauge page such that
$$
           d_X C_{\rm free}(4)=-\delta Z_5,\qquad
           [C(4)]-\Phi C_{\rm free}(4)=d_X[U(3)] .
$$
Here $U(3)$ may be represented by a gauge cocycle. Subtract its full differential and remove the resulting four-vector gauge boundary. Neither operation reintroduces a lower coefficient. We may therefore take $C(4)$ to be the evaluated free representative itself.

## The paired contact

For the unsourced open copies use the [paired extension](jacobi.md#an-arbitrary-four-spinor-input) of the fixed colour tensors. They can be chosen independently of all old jets, after imposing the spatial symmetry of each multiplicity. For the prescribed marked traces and their products keep the explicit two $Q$ entries. Use the three spinor pairings with their Hessian multiplicities as in [the bracket contraction](jacobi.md#contraction-of-the-bracket-source). The latter choice intertwines the free equation with the corresponding contraction of $-\delta Z_5$. Indeed the derivative on an entire $Q$ entry is the derivative on the product, and the prescribed even forms use exactly the two identical $Q$ entries in the variation. In a parallel closure the marked spin action and at most five skew actions have no chiral volume trace. A crossing is an open Clifford product. These representatives are gauge closed already in their respective contractions, by simultaneous skew covariance of the first jets and the product rule on the two marked traces.

Let $G$ be the four-to-two hexagon and $T^{[0]}(0,-)$ the next pure hexagon. Through four output vectors the [two identities](jacobi.md#an-arbitrary-four-spinor-input) now hold. The differential of the hexagon has only the gauge test on $C(4)$ at these counts, and the spinor bracket source there is zero. The pure composite is zero by exchange of the two marked pairs, including all momentum derivatives of the two products. For the prescribed pairings the exchange uses the same scalar trace on closed components, and for the other representatives it uses the fixed Dirac trace ratio. Both arguments hold separately before summing the contributions.

Use the [simultaneous wall changes](../../eleven.md#a-closed-pair-in-all-grades-at-nine) at nine, ten and eleven for each primitive in this proof. The four-spinor equation used here does not remove a possible sixth-vector insertion.
