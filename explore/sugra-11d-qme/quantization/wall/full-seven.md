# The complete seventh wall equation

Work at $g=1$ with the [initial coefficients](initial.md), and take the joint solution of the bulk and wall equations through [determinant order six](seven.md#completing-determinant-order-six). At order seven there are strict polynomial inputs killing **both** defects in all field counts. Neither the gauge rank nor the form rank is taken to infinity.

First use [the formal trace lift](kernel/transport.md#consequence-for-the-order-seven-bulk-equation) to kill the entire bulk defect $R_7$. Recompute the actual wall defect $H_7$ after these changes. By the [contact identity](heat.md#solving-the-equations-in-the-order-detected-at-the-wall),
$$
                 (d_X+d_g)H_7=0,\qquad h+q=18 .
$$
Here $h$ counts vector arguments and $q$ positive gauge arguments. There are $35+h$ holomorphic derivatives. We only use that the bulk defect has vanished, with no assumption on the actual wall defect beyond this cocycle identity.

## Lifting the actual cocycle

Use the [exceptional comparison model](support/README.md) $M$. It consists of products of the cyclic factors $C_2,C_8,C_{12},C_{14},C_{18}$ and the Schur factors $M_\lambda=(S_\lambda L)_L$ on free Lie words $L$, for
$$
        \lambda=(6,6),(10,4),(5,5,5),(8,4,4),(15,3).
$$
Only one Schur factor can occur at the lengths used here. The evaluation to actual colours commutes with bracket substitution, transport and translation. Let $U$ be the [Lie substitutions of the first relation](descents/), and write $\overline M=M/U$ as a complex. It suffices to divide by this subcomplex, without imposing all products of the relation.

The evaluation of $\overline M$ is an isomorphism through seventeen gauge letters by the [seventeen-letter calculation](seventeen/). Let $T_q$ denote the component of the actual cocycle with $q$ gauge inputs. Lift through seventeen. At eighteen project $T_{18}$ to the colour cokernel. It is strictly transport invariant, since
$$
                     d_X T_{18}=-d_g T_{17}.
$$
The [scalar comparison](support/) shows that this projection is zero. Thus $T_{18}$ also has a lift. These assertions on ordinary colour types apply after restriction to positive jets and integration, by splitting each finite permutation module before the substitution of jets.

Write $Z_q$ for the lifts. Their identities through seventeen hold in $\overline M$ by injectivity there. The discrepancy
$$
                     d_X Z_{18}+d_g Z_{17}
$$
belongs to the evaluation kernel, and is $d_X$-closed by the preceding identity in $\overline M$. By the [one-vector calculation](h1/) subtract a zero-vector element in that kernel from $Z_{18}$ to kill this discrepancy. It follows that $d_g Z_{18}$ is strictly transport invariant at nineteen. It evaluates to zero. The [nineteen-letter injection](support/) on the surviving types forces $d_g Z_{18}=0$ in $\overline M$. The resulting total cocycle lifts to $M$ since [the total degree-nineteen cohomology of $U$ vanishes](descents/#removal-in-total-degree-nineteen).

## Gauge reduction in the model

Take the highest gauge count of each Schur sector in this lifted total cocycle. Gauge boundaries can be removed by total boundaries, introducing terms only at lower gauge count. In the [corrected Lie and translation resolution](sixteen/sixteen.md#a-transport-lift-through-the-relation-complex), a kernel of the diagonal adjoint action on $s$ letters first contributes in gauge degree $s-1$. Thus for the comparison in gauge degree $q$ the outgoing connecting term requires action injectivity through $q+2$ letters, counting also any spectators of positive gauge length.

For $q\le17$ this holds without conditions. Use the [small action theorem](action/) and the [nineteen-letter proof for $(6,6)$](action/marked/). For $q=18$ the action kernel through nineteen still vanishes. At twenty its possible leading coefficient is strictly transport invariant. Indeed $d_X$ of the original zero-vector term is a gauge boundary. The corrected action on the resolution induces ordinary transport on the leading kernel, since the insertion adds a letter, and there is no preceding kernel from which a boundary could enter. Use unrestricted jets of the one test vector in the corrected resolution, since the insertion itself contains an undifferentiated vector. The leading term is strictly invariant there. For terms already on positive jets the [translation bound](current.md#integration-and-gradient-shifts) makes this inclusion injective. The [scalar action ranks](action/#the-transport-test-at-determinant-order-seven) give injectivity on this support at twenty for $(6,6)$ and $(10,4)$. For $(5,5,5)$, $(8,4,4)$ and $(15,3)$ the excesses are $5,4,2$, covered by the unrestricted action theorem. An extra cyclic factor would leave at most eighteen letters on an action kernel.

In resolved gauge cohomology the Schur coefficient is evaluated on the five odd first jets. All first rows exceeding five disappear. For $(5,5,5)$ use the [determinant calculation](sixteen/README.md#integration-and-the-first-extra-class). After eliminating the translation variables one is left with the determinant cube in gauge degree fifteen and the ordinary, unintegrated spectator complex. There are just two cases.

* With no further gauge factors there are three vectors. The remaining width after the determinant is $7$. The number of symmetric derivative indices is $50-15-3\cdot4=23>3\cdot7$.
* One factor $C_2$ leaves one vector. Its gauge cohomology is one closed current in degree two. The remaining width is $5$ and the number of symmetric derivative indices is $40-15-4-2=19>2\cdot5$.

In both cases each spectator contributes at most one horizontal strip in its derivative indices, so the inequality forces zero. The length-three term of $C_2$ gives no extra cohomology. No other positive product fits. Hence all Schur sectors can be removed. The [cyclic comparison](current.md#relative-colour-calculation) kills every cyclic factor above five. In the remaining sector the inclusion of polynomials in the free closed current $D=\partial j$ is a gauge quasi-isomorphism commuting with transport. The translation comparison holds also with differentiated vector spectators since $5(7+h)>5+5h$. Filtering by vector number gives the same comparison for the total complex. Thus $H_7$ is a total boundary plus a transport-closed polynomial in free closed currents and positive vectors.

## A closed change of the bulk input

The bulk substitution sends $F$ to
$$
        t\left(D-\tfrac12\operatorname{tr}(\partial JX\wedge\partial JX)\right)
$$
where $JX$ is the Jacobian of $X$. The gravitational term is closed under the holomorphic exterior derivative and transforms by transport, by the [Jacobian variation](initial.md#order-one). The substitution is therefore invertible as a map from the polynomial bulk complex at this order to the free-current complex, after taking out the common power of $t$. For each monomial the power is $t^{h+w-3}t^w=t^{15}$ since $h+2w=18$. Replace the current by $F$ plus the gravitational term inside the parentheses with its opposite sign, in the coefficient after stripping these powers. This gives a $d_0$-closed lift, including all terms in which a current was replaced by two vectors. No inverse of a field occurs.

Add the lift with the cancelling sign. It leaves $R_7=0$, since the only bulk variation at this determinant order is $d_0$. Remove the remaining total boundary by a length-seventeen wall input. Lower determinant orders are unchanged. The construction is on the strict fields of the wall identity and does not require an independent quantum boundary condition on the full potential theory.
