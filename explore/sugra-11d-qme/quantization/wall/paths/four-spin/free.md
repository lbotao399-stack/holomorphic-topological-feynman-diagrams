# A homogeneous four-spinor coefficient in the two successive hexagons

At determinant nine let a homogeneous four-spinor cocycle of total degree twenty-two be represented, up to a boundary, by the [undifferentiated representatives](README.md#the-formal-comparison). We assume a sum of point transport cocycles in free currents and exterior first-jet words with fixed invariant colour tensors. The problem of lifting an arbitrary finite-rank cocycle to such representatives is separate. We allow the four positive chiral projectors and alternation on the four actual spinors **after** this comparison.

Write $A$ for the part of the order-one contact which takes four spinors to two and $B$ for the part which takes two to zero. These letters denote operators only in this calculation. Let $d_S$ denote the two-spinor differential with abelian spinor ideal and $d$ the pure differential. We calculate the contribution to the equation
$$
                         d_S J=A(C)
$$
and to the projections of $BJ$ on eleven, twelve and thirteen cyclic Lie-degree-two factors. The same assertions hold with the opposite source sign. Here $C$ is the four-spinor coefficient of the ninth defect. An arbitrary additional source in the two-spinor equation is left in that equation.

We construct a formal source lifting the actual $A(C)$ and a formal cochain $J_0$ such that
$$
             A(C)-d_S J_0=Q\pmod{L<17},qquad
             [\pi_j BJ_0]=0\quad(11\le j\le13).
$$
In the first equation we may also work modulo terms having an intact fourth trace. The only possible $Q$ there is a single exterior triple with eight two-forms, at four vector arguments and $L=17$. Its contact has zero projection already as a cochain. The construction uses the full formal two-spinor complex before imposing the high Clifford cutoff. It does not require a primitive of the coefficient of that triple.

## Ordinary paired lifts

Identify the two ordered spinor pairs with endomorphisms by the symmetric spin pairing. Use the full Dirac space $S^+\oplus S^-$ in dimension sixteen. Extend the actual tensor on four positive spinors by its simultaneous reflection on four negative spinors and zero on all mixed chiralities. An orientation-reversing reflection exchanges the two chiralities, so the extension is orthogonally equivariant. On even Clifford endomorphisms the induced reflection is the ordinary action on exterior tensors. The ambiguity in the lift of the reflection to spinors cancels in each pair.

The extension is skew on each pair and symmetric under exchanging the two pairs, since the permutation exchanging them is even. In the Clifford identification an individual skew block has exterior degree $2m$ for $m=1,3,5,7$. Indeed transpose on degree $2m$ has sign $(-1)^m$ and the two chirality blocks give only even degrees. Lift the orthogonal coefficient tensors to ordinary formal metric pairings on the old path ends and the two sets of Clifford ends. This is possible by the orthogonal invariant theorem, treating all old skew inputs by their two vector labels. Project onto the given exterior degrees, the skew part on both pairs and the symmetric part under pair exchange. These projections commute with evaluation. No formal relation equating Hodge-complementary degrees is imposed. In particular trace subtractions from an old symmetric path are retained. All old spectator currents and their derivatives can be left outside this finite tensor calculation.

On an undifferentiated pair the [circle formula](README.md#the-first-spinor-loop) contracts against the same odd endomorphism-valued polynomial in either position. Its summands have five, three or one skew first derivatives in a symmetrized product of spin actions and the complementary even tangent traces of first derivatives of the vector Jacobian. There are no derivatives on the mark or the other spin pair. Denote this endomorphism by $U$. Keep the fixed numerical Hessian multiplicity of the actual input when using the first pair. All placements of that pair on the actual alternating input give the same contraction with the Hessian signs.

For $A$ take the full Dirac trace on the first pair. On restricting the remaining pair to positive chirality only the original positive term contributes. Thus this is the required lift of the chiral contraction. For $B$ take half the full Dirac trace, the reflection-even trace dimension $128$. In particular the two trace functionals differ by a constant factor independent of the Clifford degree. Both use the scalar Clifford component in the formal algebra. For a paired lift with coefficients $C_{ij}=C_{ji}$ in a fixed ordinary endomorphism basis $E_i$, the double contraction is, up to the common scalar and the sign from ordering the spectator fields,
$$
              \sum_{i,j\ \mathrm{basis\ labels}}
              C_{ij}\,\operatorname{Tr}(E_i U)\operatorname{Tr}(E_j U)=0.
$$
Both trace polynomials are odd. Equivalently interchange the two sets of paired ends in each formal contraction diagram. This proves $BA(C)=0$ before any trace projection or use of finite-dimensional identities among the skew inputs. The tree operations cannot decrease the spinor count. For actual inputs represented up to a four-spinor boundary, the change in the first contraction is a two-spinor boundary with primitive given by the first contraction of that boundary's primitive. Its second contraction is zero by the same disjoint-pair cancellation. For a differentiated primitive the two oriented simplex integrations are independent, with the two pairs of momenta substituted in the same four-slot polynomial. Equivalently use the pure four-to-zero part of the [second contact identity](../second-contact.md) on the actual theory. A direct second-order contraction cannot consume the four-spinor mark.

## Separating the transported coefficient

A spectator fourth trace remains intact under both contractions. The subspace with an intact cyclic degree-four factor is stable under $d_S$ and its pure image under $B$ is killed by all three projections. One may work in the quotient by this subspace. Indeed the cyclic splitting is preserved by gauge splitting and transport, and the operation on a differentiated spinor cannot remove a pre-existing cycle. The [two-spinor symbol comparison](../spin-reduction.md#removing-the-spinor-derivatives) in this quotient simply omits the corresponding free generators.

Suppose now there are $h$ vectors, $s$ closed two-forms, and $p$ exterior path factors of lengths $j_1,\ldots,j_p$ between two and five. Put $P=j_1+\cdots+j_p$. Empty links carry no spatial indices. Thus
$$
                       2s+P=18-h .
$$
For $h\le2$ the point class vanishes. When $s>0$ one has $p\le8$ and the [rank-four contraction](../marked-scaling.md#point-assertion) has base weight at least $90-10p>0$. When $s=0$, before adjoining the $h$ horizontal vector strips the width is at most $p+h$ in the closed four-form presentation of the vectors. It must reach $9+h$. The only possibility $h=0$, $p=9$ supplies only eighteen of the forty-five required derivatives. Thus we can remove these homogeneous terms by boundaries. For $h>5$ neither the first contact nor any of the following constructions needs to lower the vector count.

For $3\le h\le5$ replace the coefficient contracting the spatial factors by one **independent transported tensor** $K$ at the point. Use the fixed volume to give this tensor $p$ covariant exterior groups of ranks $5-j_1,\ldots,5-j_p$, with the original symmetry projections. A scalar can be used when $p=0$. The coefficient to be substituted back consists of $s$ free currents and $h$ vectors with all their original derivatives. The transport cocycle condition on that coefficient is exactly the condition that substitution intertwines transport on $K$. Indeed each exterior first-jet word is acted on by the Jacobian alone at the point. If a chosen spatial type is a summand, use its equivariant projection. The parity of $K$ is the parity of the removed coefficient.

Use $v$ for the number of additional vector arguments and $a$ for the number of new closed cycles. The two-spinor count and the required filtration in this auxiliary complex are
$$
        q=P+5-v,\qquad L'=2a+m+l,\qquad
                      L'\ge17-2s=P+h-1 .
$$
Here $q$ counts only the new skew letters including the old exterior words, $2m$ is the remaining Clifford degree and $l$ the spinor symbol order. The first contraction is $d_S$-closed on independent $K$. Every skew jet on the uncontracted words is a first derivative. The gauge degree-zero action cancels by covariance, and the positive splitting on these letters vanishes. The tangent traces transport by the [Jacobian identity](../../initial.md#order-one), and the point Jacobian transformations cancel in the scalar contraction. This argument uses all old path ends before imposing any equality of matrix products in dimension sixteen.

## Removing the two-spinor source

Use the quotient by $L'<P+h-1$. Both the differential and the cutoff are the [two-spinor ones](../spin-reduction.md#the-two-filtrations). The contact cannot produce $11-s$ cycles below that bound, since
$$
                  a+\left\lfloor\frac{m+5}{2}\right\rfloor
                       \le \left\lfloor\frac{L'+5}{2}\right\rfloor .
$$
The two-spinor gauge comparison works with $K$ as spectator. At fixed spinor order use exterior paths and free cycles. The insertion of a singleton and differentiation of the symbol momentum has the reverse Koszul contraction, preserving $L'$. The surviving triples, quintuples and currents have actual representatives with zero spinor order. Their transport is precisely point transport. Consequently we may write the first contraction in this quotient as
$$
                         A(C_K)=d_S J_K+Q_K .
$$
Here $C_K$ denotes the auxiliary four-spinor tensor. In this auxiliary equation we may keep any new fourth traces arising in the comparison.

Let $b,c,r$ count the triples, quintuples and new fourth traces in $Q_K$. At zero spinor order the transpose requires $m=b+c$ odd. Hence
$$
                  2\le 2b+4c+2r=q-L'\le6-h-v .
$$
For $h=5$ there is no term. For $h=3$ the only possible $v$ is zero or one, and $q$ must be odd. Since $P$ is odd this requires $v=1$. For $h=4$ only $v=0$ is possible. In both cases $b=1$, $c=r=0$, $h+v=4$ and $2s+L'=17$. Thus on specialization there is just one exterior triple with eight two-form currents. Its second contact can reach eleven cycles only by pairing that triple to one additional skew matrix and pairing the other four actions into two cycles. The resulting completely symmetric fourth trace is killed by projection. This also excludes twelve and thirteen cycles. In particular the calculation does not assume the primitive $J_K$ has zero vector corrections when the input has three vectors.

## The free point calculation for the secondary operation

For $j=11,12,13$ project $B J_K$ to $j-s$ cyclic degree-two factors. The [formal contact identity](../spin-contact.md), the cancellation $BA(C_K)=0$ and the preceding test give
$$
                        d\,\pi_{j-s} B J_K=0 .
$$
All equations here hold on the unrestricted vector complex. The independent tensor and its derivatives are ordinary transported spectators. The contact on $J_K$ removes two spinors and does not vary the spectator, so the contact identity extends by the product rule. Equivalently polarize an arbitrary coefficient jet in the marked simplex calculation and include its Lie derivative in both differentials.

Pass to the free metric currents by the [cyclic calculation](../../current.md#relative-colour-calculation). In this projection the only gauge degree is $2(j-s)$. Translation produces no higher term since the jet of $K$ is free: integrate off this argument and take the gauge differential first, leaving point transport on $K$, the currents and the additional vector arguments. This also explains why no assumption about translation on a chosen gauge primitive is needed. The additional vector degree on this page is
$$
                        v=27-h-2j .
$$
For eleven cycles this is $5-h\in\{0,1,2\}$. For twelve cycles only $h=3$ gives a nonnegative degree, namely zero. Thirteen cycles give a negative degree.

The spatial count before adding the two loops is $P+(5p-P)=5p$. A loop supplies five further derivatives, and an additional vector contributes one further index. Thus the residual count is $5(p+2)+v$. The free point calculation has $j-s>0$ two-forms, $p$ exterior groups and determinant exponent $p+2$. The [rank-four scaling](../marked-scaling.md#point-assertion) gives base weight
$$
                    10(p+2)+10v_{\rm vert}-10b_{\rm vert}
                       \ge20>0 ,
$$
since at most one vertical covector occurs in each exterior group. The excluded locus has codimension three. This proves vanishing in all the nonnegative degrees just listed. In particular at $h=5$ the scalar invariant itself vanishes on the free gauge page.

Substitute the transported coefficient back for $K$ in these primitives. The $s$ original closed two-forms are specialized by their gauge representatives. This commutes with the two differentials and adds precisely $s$ cyclic degree-two factors. Consequently $J_0$ given by the same substitution into $J_K$ has the claimed projected boundary. The calculation was made before truncating vectors, so the conclusion remains valid through five vector arguments. A degree-five transport boundary obtained this way uses its full degree-four primitive. Any remaining two-spinor equation still has the displayed single-triple source at the last symbol, where the [singleton removal](../spin-seven.md#the-symbol-at-l9) applies.
