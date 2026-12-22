# Five vectors and nine field strengths

Use the strict joint solution through [determinant order seven](../full-seven.md) and the [bulk solution at eight](README.md). There are choices at determinant orders eight and nine for which
$$
                   R_8=0,\qquad R_{9,1}=R_{9,3}=R_{9,5}=0.
$$
Here $R_{n,h}$ is the bulk defect at determinant order $n$ and vector count $h$. In particular $R_{9,5}$ has nine arbitrary closed two-form inputs.

## The change of the eighth bulk input

Compute the actual wall defect $H_8$ after cancelling $R_8$. It is closed under vector transport and gauge variation by the [order-zero part of the consistency equation](../heat.md#solving-the-equations-in-the-order-detected-at-the-wall). Its restriction to the skew algebra is a cocycle too. The reflection-even projection has a closed lift to formal skew traces. Indeed any lift has differential in the trace kernel, and its [total degree-twenty-one cohomology vanishes](README.md). Subtract a primitive in that kernel.

In the formal complex use the [translation-linear splitting of each cycle](../../../../type-i/orthogonal/README.md#the-dihedral-trace-complex). Tensor with the other cycles and the positive vectors. The polarized closed two- and four-form currents $D,C_4$ also intertwine transport. The vector filtration thus computes total cohomology by transport on the two free currents. Up to a total boundary we have a transport-closed polynomial, separately closed at each number of factors of each kind.

Remove the part involving just $D$ and vectors by the [closed change of bulk input](../full-seven.md#a-closed-change-of-the-bulk-input). The current substitution after removing $t$ is
$$
                  F\longmapsto D-\tfrac12
                      \operatorname{tr}(\partial JX\wedge\partial JX),
$$
with $JX$ the Jacobian. Invert this substitution on that part and add the resulting bulk vertex with opposite sign. The common power on the wall is $t^{h+2w-3}=t^{17}$ for $h$ vectors and $w$ field strengths. The change is closed for $d_0$, so $R_8$ stays zero. Recompute later defects with this choice. At order eight only the tree substitution changes the wall defect.

## Keeping the internal spinors

The remaining pure even term is a transport-closed polynomial $P$ with at least one $C_4$ in every term, up to a total boundary. Extend the skew primitive to the exceptional algebra by projection of each gauge slot and subtract its **full** order-zero differential from $H_8$. By [anticommutation](../inserted.md#consistency-through-five-vectors) the resulting change in the order-one insertion $T H_8$ is an actual boundary. The relative tests need positivity only on external skew and vector slots. Retain the change in the coefficient quadratic in spinors.

For the restriction to external skew letters the only other coefficient used in $T$ is the one quadratic in spinors. Indeed all five matrices along the open hexagon preserve the skew and spinor subspaces. Let $Z$ be a formal lift of this quadratic coefficient using the [Clifford decomposition](clifford.md). Keep the skew-adjoint transpose condition. Only the pure and quadratic pieces enter their order-zero cocycle identity. The bracket of the spinors substituted in the pure odd term gives $m=7,l=0$ by the volume tensor on the half-spinor, hence is zero modulo $f=m-l\ge7$. Consequently
$$
                        d_S Z+\beta P
$$
is in the evaluation kernel modulo $f\ge7$. Here $d_S$ acts using the skew representation on the spinors and $\beta$ inserts their bracket. The expression is closed by the [formal semidirect identities](spin-contact.md#why-the-identity-is-formal), since $dP=0$. These statements hold through six vector arguments. The [two-spinor lifting calculation](spin-kernel.md) subtracts a kernel primitive from $Z$ so that the displayed expression vanishes formally through five vector arguments modulo $f\ge7$.

The [formal contact identity](spin-contact.md) now gives a closed lift $V=T(P,Z)$ of the even restriction of the modified insertion through five vector arguments. The pure odd coefficient contributes zero to the averaged tree and skew loop. The two-spinor trace in $V$ is the full reflection-even trace, including its dimension factor $128$. Let $\pi_9$ project onto exactly nine cyclic Lie-degree-two factors. The [two filtrations of the insertion](spin-reduction.md) give
$$
                           \pi_9 V=dU
$$
for some formal cochain $U$ in those factors, where $d=d_X+d_g$. Closedness of the entire lift before applying $\pi_9$ is needed below.

## The ninth equation

Remove $R_{9,1},R_{9,3}$ with the [low-vector extension](../inserted.md#consistency-through-five-vectors). Use the ninth-order wall consistency equation modulo terms with at least six vectors. After the change by an actual boundary, restriction and reflection averaging it reads
$$
                    dH+\operatorname{ev}(V)+\Phi(R_{9,5})=0 .
$$
Here $\operatorname{ev}$ evaluates on the sixteen-dimensional skew algebra and $\Phi$ is the initial current substitution. Only the gauge current can occur in the last term since every gravitational replacement adds two vectors.

Lift $H$ freely to formal traces. The error in this equation is a closed cochain in the trace kernel, with $45+h$ derivatives at vector count $h$. The [degree-twenty-three calculation](nine.md) applies on this vector quotient. Subtract a kernel primitive from the lift and denote the result by $\widetilde H$. The nine-factor projection of the resulting formal equation is
$$
                     d(\pi_9\widetilde H+U)=-\Phi(R_{9,5}).
$$
The current has nonzero coefficient fixed by $B=\operatorname{Tr}_{\rm ad}/30$. The [cyclic degree-two comparison](../projection.md#returning-to-the-bulk) identifies the projected complex with transport on nine free closed two-forms, also after integration and modulo the same vector cutoff. Hence the right side is a transport boundary already on free closed forms. The primitive has four vector inputs. Its differential at five vectors is the entire right hand side, independent of the cutoff. Use it with the cancelling sign as the bulk correction. This proves the assertion without solving the full eighth wall equation.
