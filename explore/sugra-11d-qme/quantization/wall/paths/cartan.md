# Screening the four-form current on Cartan restrictions

Let $H$ be a total degree-twenty cocycle for one $E_8$ in the [wall complex](../current.md), with derivative count $40+h$ at vector degree $h$. Restrict every gauge slot to the eight-dimensional Cartan and take cohomology under vector transport $d_X$. In vector degrees through five the resulting class is represented by a polynomial in the single closed two-form current $D$ and vectors, closed for transport already on the free current. At six the same holds for its orthogonal average in the Cartan. This assertion concerns transport cohomology on the Cartan only.

## Two actions on the coefficient tensors

Fix a basis of Cartan axes given by rotations in eight orthogonal planes of the $\mathfrak{so}_{16}$ subalgebra, all of equal squared length for the gauge form. We keep the scalar in that form throughout. The gauge differential vanishes upon restriction and the vector differential acts only on the jet arguments. Thus at each gauge count $q=20-h$ one may take vector cohomology on the labelled scalar slots and regard their coefficients as an ordinary Cartan tensor. The actual Cartan class is invariant under the exceptional Weyl group, including minus the identity, so odd $q$ give zero.

The reflection-even part has a lift to the formal skew traces by [the kernel calculation](README.md). Indeed the discrepancy at total degree twenty-one vanishes in cohomology. In formal traces [the cyclic comparison](../current.md#relative-colour-calculation) leaves only cyclic degrees two and four. They are the free closed currents $D$ and $C_4$, the latter represented by the polarized fourth vector trace on four differentiated odd letters. Exterior differentiation and transport commute with these substitutions. Taking the gauge page first therefore gives a quasi-isomorphism on the total complex, with no higher differentials on these representatives. Consequently the even Cartan class comes from a polynomial in free $D,C_4$ and vectors, separately transport-closed at each number of the two kinds of currents. On Cartan axes each closed four-form uses a single common colour on its four letters, just as each two-form uses a common colour on its two letters.

The [odd calculation](odd.md) shows that through $h=5$ the class is invariant under individual coordinate reflections as well. These reflections and the exceptional Weyl group generate a dense subgroup of the compact orthogonal group. Indeed use the reflection in the first coordinate and that in a half-sign root. The squared cosine between their normals is $1/8$, so twice the angle has cosine $-3/4$. A root of unity would have twice this cosine an algebraic integer. Thus the rotations generate a dense circle in this plane. Conjugating by signed permutations, the infinitesimal rotations span all coordinate bivectors, proving the statement. At $h=6$ first project to even-row permutation types. This commutes with the colour actions and kills the odd part by (1) of the odd calculation, so the same density argument applies there. By orthogonal invariant theory the other types have zero orthogonal average.

## No vector arguments

In the formal representatives consider $r\ge1$ closed four-forms and $s=10-2r$ copies of the common $D$. Dualize the four-forms by the volume as divergence-free vectors, and replace the first by the divergence of a free skew potential. Integrate by parts off the potential. This test is injective by the translation calculation, and the coefficient is natural under volume-preserving transport, since the potential may be varied arbitrarily. Set $D$ constant by [volume-preserving Darboux coordinates](../darboux.md) on the rank-four locus. When $s=0$ no such choice is needed.

The remaining $r-1$ momenta give at most $r-1$ horizontal strips. Together with the constant two-forms the covectors must supply the rectangle $((8-r)^5)$ before pairing with the upper vector and potential indices. But $\operatorname{Sym}^s(\Lambda^2 E)$ has shapes
$$
                  (s-j,s-j,j,j,0),\qquad 0\le2j\le s ,
$$
where $E$ denotes the five derivative directions. Row $6-r$ must have length at least $8-r$ by Pieri. Its maximum for $r=1,2,3,4,5$ is respectively $0,3,2,2,0$. This excludes every term. The coefficient vanishes on all jets by polynomiality.

## Four and six vector arguments

In the ordinary colour tensor space let $\delta_P$ be the indicator that each block in a set partition $P$ of the labelled slots has a common axis. Distinct blocks may use the same axis. The tensors $\delta_P$ for partitions with at most eight blocks are independent, by triangular inversion on the exact equality pattern of the labels. At $q=16,14$ every partition into pairs and quartets has at most eight blocks. Orthogonal invariants use only the pair tensors by the first fundamental theorem. Thus comparison in this independent family shows that the contribution from quartets is zero, leaving just the polynomial originally using only $D$.

For $q=14$ this comparison is made after projection to even-row types. Projection preserves the span of the partitions with at least one quartet, and all pair tensors already belong to the even-row types. Hence the conclusion is valid for the orthogonal average, as asserted.

## Two vector arguments

At $q=18$ subtract the original two-form-only term. The remaining class is both a linear combination of $\delta_Q$ for partitions with at least one quartet and no larger block, and an orthogonal invariant. Write the latter as a linear combination of matching tensors $\delta_P$ with coefficients $c_P$ in vector cohomology. No choice of a transport primitive is required. For a matching $P$, the condition that its nine pairs have nine distinct colours is identically zero. Möbius inversion therefore gives
$$
   \delta_P=-\sum_{\substack{Q>P\\\mathrm{coarsenings}}}
       \left(\prod_{B\in Q}(-1)^{b_B-1}(b_B-1)!\right)\delta_Q,
       \qquad b_B=|B|/2 .
$$
All the displayed tensors on the right have at most eight blocks. Hence a partition with a six-block and six pairs tests the vanishing of the sum of $c_P$ over its internal pairings. In the coefficient of $k$ quartets and $9-2k$ pairs the corresponding sum is multiplied by $(-1)^{k+1}$.

Use the ordinary matching module with the matchings orthonormal. Let $U_k$ send a coefficient array to its sums over the internal pairings of the $k$ quartets and put $L_k=U_k^*U_k$. All these operators act diagonally on the multiplicity-free matching decomposition $S^{2\lambda}$ for partitions $\lambda$ of nine. This decomposition follows by taking the multilinear part of the symmetric algebra on a symmetric square. Its metric evaluation loses precisely $(2^9)$ in dimension eight.

The six-block test kills every summand with first row at least six. On the remaining shapes
$$
                   (4^j,2^{9-2j}),\qquad 1\le j\le4 ,
$$
$L_k$ is zero for $k>j$ and strictly positive for $k=j$. Here is a direct proof of the three claims.

* If $k>j$, invariance under the $k$ disjoint quartet permutations would require $k$ horizontal strips of length four. In a four-column shape each uses every column and there are only $j$ boxes in the last one.
* Within every row of $2\lambda$ pair columns one and two, three and four, and so on. Alternate the result of row symmetrization down the columns. The coefficient of the initial matching is positive. Indeed a row permutation must first preserve the specified column pairing in each row, since column permutations cannot change that pairing. Then the permutations on paired columns must agree, so their combined sign is positive. Hence the row average has nonzero projection to this shape.
* If the first row has length at least six, this row average is in the span of the six-block pairing sums, by first symmetrizing six positions in that row. Thus the six-block test is injective on that summand. For the four-column shapes the row average itself is the internal pairing sum for the $j$ quartets, up to a positive scalar. This proves positivity.

Choose rational coefficients of $L_1,\ldots,L_4$ by this triangular system so their sum with those coefficients is the identity on all four displayed shapes. The eigenvalues are rational by the rational matching decomposition, and the nonzero diagonal suffices. Thus the metric evaluation of $c$ is recovered from the four arrays $U_k c$ by these constant linear combinations of $U_k^*$, since $(2^9)$ has zero metric evaluation.

Each $U_k c$ is already given up to the displayed sign by the coefficient of the formal polynomial on the marked quartets and single pairs. For each choice of internal pairing, replace the four-form by the exterior product of the two free two-forms on that pairing. This has precisely the required Cartan symbol. In ordered scalar labels, the sign of reordering the four differentiated entries is the alternating sign of the same relabelling of their odd slots, so the three internal pairings contribute with equal coefficient. Equivalently, use labelled polarization and the actual scalar multiplying the fourth trace divided by the square of the scalar multiplying a single pair, retaining the common polarization multiplicities. Sum over the choices of disjoint pair mergers. This realizes $U_k^*$ on the coefficient arrays, using a symmetric free-current polynomial. Exterior multiplication and its differentiated form commute with transport. Thus each lift is closed already on free two-forms. Taking the indicated linear combination proves the result.
