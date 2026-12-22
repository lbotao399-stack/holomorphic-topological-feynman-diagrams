# A smaller exceptional colour comparison at order eight

Work with the [seventh-order model](../full-seven.md#lifting-the-actual-cocycle) before quotienting. Write $L$ for the free Lie algebra, $M_\lambda=(S_\lambda L)_L$ and $C_r=M_{(r)}$. Adjoin
$$
 C_{20},\quad C_8 C_{12},\quad
 M_{(13,5)},\quad M_{(12,6)},\quad M_{(11,5,2)} .
$$
Use [the two binary pairings](../pairs18/README.md) and the first [tetrahedron](../tetra18/README.md). Add these five summands with their Lie substitutions alone, without multiplying by further factors. This is a subcomplex since the gauge differential substitutes a bracket in one slot.

At eighteen letters the [two-vector bound](../two8.md) also applies with seventeen residual scalars. The label space $W$ can still have dimension at least eighteen, and the derivative count $40+h$ is unchanged. The [check](check.py) excludes $(9,6,3)$ by deletion to $(8,6,3)$ and $(6,4,4,4)$ by deletion to $(6,4,4,3)$. For each deletion the integrated one-vector test and all four point tests give zero. Thus neither generator is required for the two-vector cokernel at eighteen. The other three additions at eighteen occur on the surviving support with one copy each.

## The first tetrahedron alone at nineteen

In the [old comparison](../old18/README.md) the type $(10,6,3)$ has $24297$ old copies in a target of $24298$. Both new tetrahedra together produce a relation. In fact either one alone fills the missing dimension. The second case follows from the earlier test. We prove the first, which allows the smaller model above.

Write $F$ for the first tetrahedron on three arguments $X,Y,Z$ and put $H=e_7-e_8$. For each tuple $(i,j,k,a,b,c)$ in the table take the coefficient of $r^i s^j t^k u^a v^b w^c$ in
$$
 F(X+rH+uY+vZ,\ Y+sH+wZ,\ Z+tH).
$$
Sum these coefficients with the following multipliers.

| $ijk$ | $abc$ and multiplier |
|---|---|
|002| $020:84$, $111:14$, $202:4$ |
|011| $110:77$, $201:22$ |
|020| $200:220$ |
|101| $010:462$, $101:77$ |
|110| $100:770$ |
|200| $000:4620$ |

The result is highest of weight $(9,5,2)$. Indeed on the coefficient $A_{ijk}$ before the last three shifts, the two raising operators $X\cdot\partial_Y,Y\cdot\partial_Z$ act by
$$
 -(j+1)A_{i-1,j+1,k},\qquad -(k+1)A_{i,j-1,k+1},
$$
respectively, with negative subscripts giving zero. Apply the [lowering commutators](../marked19/README.md#projections) at weight $(11-i,5-j,2-k)$ with the factorials of $a,b,c$ in the denominator. The [rational test](project.py) gives zero for both raising operations.

On the first [isotropic sample](../tetra18/README.md#highest-projections) perpendicular to $H$, this polynomial is $240$ modulo $1009$ with doubled roots and the common factor $1/4$ omitted. The calculation expands the two determinants, three two-row minors and six remaining linear entries of $F$ into 73 monomials before summing over the 362880 ordered triples. Removing two entries of the first row of $(11,5,2)$ gives a horizontal pair. The intermediate $(10,5,2)$ leaves a vertical pair to $(10,6,3)$. Thus the [alternating root triple](../tetra18/README.md#the-nineteen-letter-test) detects the first bracket outside the old image. This proves the claim.

## Relation quotients and remaining tests

Divide first by the image of substitutions of the [seventeen-letter relation](../descents/README.md) and then by the image of the [nineteen-letter relation](../marked19/README.md) of type $(12,6,1)$. No metric products of either relation are required. The second relation is available without $(9,6,3)$ since that generator gives no contribution to $(12,6,1)$. The substitutions of the second relation retain their projections to the three added summands after the first quotient. The [substitution ranks](../descend22/README.md) and [nineteen-letter tests](../marked19/README.md#ranks) justify both image counts on the supports below.

Let $T_q$ be the component with $q$ gauge inputs of a total degree-twenty wall cocycle. If the earlier components are lifted, its projection to the evaluation cokernel is transport closed. A transport primitive there lifts to an actual cochain by permutation splitting, so subtracting its full boundary makes $T_q$ liftable. The required cokernel degrees at $q=18,19,20$ are $2,1,0$. The [nineteen-letter](../h119/README.md) and [twenty-letter](../support20/README.md) comparisons give the latter two. The new bare factors at eighteen do not contribute to those types.

For chosen lifts $Z_q$ the discrepancy $d_X Z_q+d_g Z_{q-1}$ takes values in the evaluation kernel and is transport closed if the preceding identities hold. Correcting $Z_q$ by a kernel term requires kernel vanishing on transport cohomology in degrees $3,2,1,0$ at $q=18,19,20,21$. At eighteen one need test the degree-three kernel only in the span of bracket substitutions from seventeen. Indeed split off, in the image at eighteen, a complement to the span of these brackets. Lift that complement by a permutation-equivariant section. Its component of $Z_{18}$ is transport closed, as $d_g Z_{17}$ has zero projection there. Lift the residual component using only bracket substitutions.

The table gives **virtual** source multiplicities, with the [diagonal actions](../action/README.md) subtracted, alongside the actual adjoint multiplicities. The numerical comparison checks feasibility. It does not assert that the remaining evaluation maps are injective. For eighteen letters the table concerns the two-vector cokernel test only.

| Letters | Vector degree | Types | Virtual | Actual | Other positive blocks |
|---:|---:|---:|---:|---:|---:|
|18|2|82|639354|639354|48|
|19|2|137|6184941|6184952|101|
|20|1|72|1213370|1213403|57|
|21|0|42|337296|337393|39|

The last column omits zero source and the tests already covered by the order-seven scalar and one-vector comparisons, the two-row and tetrahedral comparisons including the result above, and the nineteen-letter one-vector and twenty-letter scalar comparisons. In the [receipt](replay.log), each remaining block is listed as its base-36 shape, a slash, the virtual multiplicity and the surplus of actual over virtual. For the last three rows only injectivity is needed. A surplus does not require a new cohomology generator. Run `bash replay.sh | cmp - replay.log` with Python 3 and NumPy.

## Further evaluation

The [two-vector calculation](../two18/) now verifies the remaining 48 positive blocks at eighteen letters on the two-vector support. In particular all three cokernel steps hold. For the kernel calculation at eighteen the required vector degree is three. On the bracket span the [three-vector calculation](../bracket18/) proves it on all 288 types of height at most eight and excludes larger heights by the stabilizer of a single coordinate. On removing the metric multiples of the mixed tetrahedron, the [first brackets at nineteen](../first19/) separate every eighteen-slot contribution on the remaining support. The [joint orthogonal calculation](../spin19/) removes the mixed tetrahedron and double octic modulo relation descendants. The [lower cyclic degrees](../lower19/) finish the two-vector kernel test at nineteen on all 137 types. [Additional action tests](../colour21/) check the subtraction of marked actors at twenty and twenty-one. The [marked singleton tests](../three21/) separate the bare three-row term on both remaining supports. Once both kernel tests hold, the [resolved comparison](../resolved8.md) applies to the resulting cocycle. At twenty-one letters the [twenty-slot first brackets](../first21/) have full test rank.

The [cubic shear](../sixshear/) removes five of the 57 types at twenty independently of colour. On the residual 52 and 39 types the [bare two-row tests](../lower21/) use both lower signatures. The [product argument](../products21/) includes external metrics even when a lower signature creates a second metric block. The [three direct scalar evaluations](../direct21/) use the exceptional algebra without orthogonal restriction.
