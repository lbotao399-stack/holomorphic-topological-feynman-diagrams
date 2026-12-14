# Four-loop curvature on a single ghost, including every input jet

In [bare holomorphic Chern–Simons theory on the fivefold](../../README.md) the coefficient $(Q^2)_4$ on **one** ghost is nonzero for the defining trace metric on $\mathfrak{sl}_N$ or $\mathfrak{gl}_N$ at every $N\ge7$. The same eleven output waves work for every prescribed word of holomorphic derivatives on that input. The common geometric loop factor is removed throughout.

## A polarized formula

Write $H_i=E_{ii}-I/N$ for $i=1,2,3$, with $E_{ij}$ the matrix units. Choose matrices $B_0,B_1,B_2$ supported on an index block disjoint from $1,2,3$ and $C_0,C_1,C_2$ supported on a further disjoint block. For the special linear algebra use traceless matrices. Use the following ordered list of colours and momenta, with total momentum zero.

| Labels | Colours in order | Momenta |
|---|---|---|
| 1 to 4 | $H_1,H_2,H_3,B_0$ | $p,p,p,p$ |
| 5 to 8 | $H_1,H_2,H_3,C_0$ | $q,q,q,q$ |
| 9 to 12 | $B_1,B_2,C_1,C_2$ | $r_1,r_2,r_3,r_4$ |

Take the first eleven waves with these colours and independent odd parameters in order. The last colour specifies the observable $\operatorname{tr}(C_2 c)$, where $c$ is the ghost. Its balancing momentum $r_4$ records minus the total output momentum. The coefficient at the origin is
$$
 \boxed{\displaystyle
 \left(-\frac{319793767}{5431878144000}
          +\frac{4073}{83825280}\,\zeta(3)\right)
 \det(p,q,r_1,r_2,r_3)^4
 \operatorname{tr}(B_0[B_1,B_2])\,
 \operatorname{tr}(C_0[C_1,C_2]).}
$$
For holomorphic derivatives on that observable also multiply by the corresponding components of $-r_4$, including repetitions. This is the complete coefficient for these inputs.

For instance take $p,q,r_1,r_2,r_3$ the five successive unit covectors. At $N\ge9$ the two directed triples $(E_{45},E_{56},E_{64})$ and $(E_{78},E_{89},E_{97})$ give both trace factors one. At $N\ge7$ use $(E_{45},E_{54},E_{44}-E_{55})$ and $(E_{67},E_{76},E_{66}-E_{77})$. Each trace factor is two. The derivative multiplier is $4^k$ if $k$ positions are in the first two coordinates, with all other coordinates contributing one. The scalar in parentheses is strictly below
$$
 -\frac{1450259}{10863756288000}
$$
by $\zeta(3)<\sum_{j=1}^4 j^{-3}+1/32$.

## From the square to the unrooted sum

Every positive-loop operator requires at least two inputs. Thus only $Q_4 Q_0$ acts on one ghost. In the classical variation $Q_0 c=-[c,c]/2$, both input bindings of the two spokes have the same signed value, cancelling the factorial. Applying a derivative to the observable distributes it by Leibniz over those two letters. Their two current insertions sum to the corresponding component of $-r_4$ by conservation. This works pointwise before integration for every derivative.

The classical vertex is now the bivalent site of the test colour in a graph with 18 vertices and 21 edges. Ground this site last, with flags in order first spoke head, second spoke head, test colour. Relative to the [projective kernel convention](../../../../../code/htk/CONVENTIONS.md), the order-four cotree and coordinate-major forms agree in a positive cycle basis. Removing the head before the tail gives $(-1)^{21}$ relative to the permutation of the ordered cubic flags to tail-head pairs followed by the ordered external slots. The classical minus cancels that sign. Thus the multiplier is precisely the sign $\chi$ of that permutation. Moving the ground and reordering vertices changes the incidence orientation and that of the cubic blocks by the same sign. Edge reversals change both the physical cofactor and the pair sign, and edge permutations preserve their product. These are the same conventions as for the [third-order cochain](../../../10d-order-three/ce/README.md#which-cochain-is-tested).

Sum over every permutation of the twelve external labels with its sign and divide by the unrooted automorphism order. This counts a possible mark at every bivalent position, with the correct stabilizer. The [census](../../../../circuit-general/high-four/census/README.md) has 4,777 unrooted graphs with all valences at most three, giving 53,260 two-spoke root orbits. The argument below contracts the entire sum by first removing the eight labels of momenta $p,q$.

## The two cycle determinants

It suffices to take the five independent momenta to be the coordinate covectors. The degree-twenty current determinant transforms by the fourth power of a common change-of-basis determinant, and the polynomial identity extends to singular lists. Orient every subdivided edge consistently. At a bivalent vertex subtract the incoming segment column from its successor in the current determinant with top row one on $\sum_e t_e=1$. The resulting column has zero top entry and is the cycle column tensored with the momentum there. Use these differences for all eight repeated labels. Expanding the first and second coordinate blocks gives two four-by-four determinants of cycle columns, one for each group in external label order. The residual three-coordinate determinant only sees $r_1,\ldots,r_4$ in the last three coordinates. Their projections are the three unit covectors and $(-1,-1,-1)$. Their permutation has no effect on that determinant, since it acts with the **fourth** power of the permutation sign. The exterior permutation sign is retained.

The parent has thirteen edges, six trivalent vertices and four bivalent sites. Its edge times are the sums of the segment times above them, and the spanning-tree complement polynomial $U$ is unchanged. The [subdivision identity](../../../../circuit-general/high-four/lifts/README.md#removing-four-subdivision-vertices-at-a-time) gives the parent numerator of degree fifteen over the **original** $U^9$. A parent violating three-coordinate sparsity has zero determinant by the cycle-row rank test. Conversely, in a nonzero expansion each of the two groups selects a cotree of the parent. Indeed its four cycle columns must be independent, equivalently the other edges form a spanning tree, and the absolute determinant is then one. A set of cycle rank $h$ has at least $h$ edges from each cotree. Adding the eight labels therefore takes the parent bound $3h+1$ to at least $5h+1$ for any set of whole parent edges. Partial segments do not add cycles. Thus every nonzero lift is admissible.

The [same skeleton enumeration](../../../../circuit-general/high-four/census/enumerate_four.py) at dimension three with six trivalent branch vertices gives exactly 50 parents. It suffices to divide each parent calculation by its own automorphism order. Contracting the eight distinguished vertices commutes with isomorphism, and the stabilizer of their full ordered placements on the parent is exactly the automorphism group of the decorated graph preserving its labels. This recovers the original inverse stabilizers by orbit counting, even when forgetting the decorations adds symmetries.

### Sign of inserting the eight labels

Order the six trivalent vertices first and the four retained bivalent vertices next in chain order. Use the flags in chain-index order at the trivalent vertices and incoming, external, outgoing at the bivalent sites. Compute the parent permutation sign $\chi$ with the four slots in vertex order. Append each new vertex and its outgoing segment in the order of the two groups of four external labels, leaving the predecessor segment in place. This realizes any prescribed final order along each chain by successively splitting the interval containing the new site. Grounding at the last retained site puts eight vertices after the ground, an even permutation back to last place.

A positive cycle basis extends by copying the column of each split edge. To see its sign, include every appended edge in the tree. Its row crosses four cotree edges, and eliminating each new vertex gives a unit pivot of the tree incidence determinant. In the cofactor the difference columns are the eight appended columns. Bringing them next to the eight corresponding rows has even parity. Moving the two groups of four external labels past the four retained slots is even as well. Subdividing one oriented edge changes the flag permutation sign by a minus. In the old pair $a,b$, insert the new incoming flag in place of $b$ and move $b$ to the head of the appended pair. Starting with the new triple at the end and $d$ old external slots, the incoming flag crosses $d+1$ flags modulo two, and the outgoing flag crosses $d+2$ modulo two. This gives eight minus signs in total. Hence the parent sign is unchanged, apart from the permutation assigning the four $r$ labels.

## Colour sum as a product of two determinants

The centre drops out of a bracket, so use $E_{ii}$ instead of $H_i$ and the full matrix trace pairing. Write each cubic as the difference of its two cyclic orders. Contracting along a tree gives one trace. Each of the four remaining edges can increase the trace count by at most one. The three distinct projectors and the two disjoint blocks require five different traces. All five must therefore be occupied. In particular the calculation uses no extra colour factor $N$.

Suppressing bivalent vertices, one obtains the cyclic orders of just the six trivalent vertices. Traverse each edge to the next edge in the cyclic order at its arrival vertex. Keep exactly those assignments with five closed face walks and weight by the sign of the six local choices. Along a chain, a letter inserted on the face following the chain orientation has positive sign in the local order incoming, external, outgoing. Choosing the other face gives a minus. Both choices leave the face walks on the skeleton unchanged.

Assign two distinct faces to the $B,C$ triples, respectively. The other three carry the projector pairs. Their $3!$ assignments have identical combined sign since they permute the two groups of four simultaneously. Each of the two triple faces must receive two of the four retained bivalent sites. Choose them disjointly in face-walk order, with arbitrary fixed starts on the two walks. Multiply by the four local signs and the permutation sign of their concatenated list relative to vertex order. On the $B$ face the first group must supply $B_0$. If it falls between the two chosen sites, their cyclic order starting just after $B_0$ is exchanged. Include a minus on that interval. Use the same rule for $C_0$ in the second group. For the directed triples this fixes the assignment of the remaining two labels uniquely. For general block matrices the opposite assignment changes only the exterior sign and the trace order. Summing them gives the two displayed commutator traces.

Let $C_e$ denote the four-entry cycle column on a parent edge $e$ of time $t_e$. For a face $F$ use the row
$$
 \sum_{e\ \mathrm{traversed\ by}\ F}\epsilon_{Fe}\, t_e C_e^{\mathsf T},
$$
where $\epsilon_{Fe}$ is the orientation sign, also reversed on the indicated interval for each triple. Take the determinant of the three projector rows followed by the $B$ row, and multiply by the determinant of the same three rows followed by the $C$ row. Multilinearity sums every placement of the eight removed labels with its correct cycle determinant. In fact inserting one vertex into an interval of time $t$ integrates its position over length $t$. At most one from each group can occupy that interval by independence of its columns. If both occur, they belong to different faces or to the same two-letter trace. Either way both relative orders have the same weight and $2t^2/2!=t^2$. This verifies the product of the two rows' time factors also at shared edges.

[The colour calculation](colour.py) performs these signed sums. Over the 50 parents it finds 112 five-face orders and 356 choices of triple faces and retained sites before assigning the projectors. The eleven parents with $K_{3,3}$ skeleton admit no such order.

## Exact period evaluation

[The contraction](compute.py) writes the colour factors in the nine chain totals and the four times immediately following a retained site. For each monomial, add the latter four powers to the corresponding exponents of the parent numerator. If the resulting exponents on a chain are $b_e$ and its length is $l$, the simplex integral at fixed total $L$ is
$$
 \frac{\prod_e b_e!}{(l-1+\sum_e b_e)!} L^{l-1+\sum_e b_e}.
$$
The common denominator $(7!)^4$ suffices. At most four chains are split, with $l\le3$, parent chain degree at most three and additional individual-time degree at most two. Multiply the result by the remaining total powers to obtain scalar monomials of degree 27 on nine variables. Every power vector sums to 36 after adding one per variable. Absolute convergence follows termwise from the [subset proof](../README.md#exact-integration-and-general-bounds-for-the-operator-and-square). Each determinant selects cotrees and linear substitutions here mix only segment times in the same chain. Use the [archived prism periods at pole nine](../../../../circuit-general/assembly/tables/prism_q9.json), the tetrahedron wheel formula and rational beta evaluations.

| Parent terminal | Contribution before multiplying the two traces and momentum factor |
|---|---|
| Series-parallel | $1/18662400$ |
| Tetrahedron | $-855433/33949238400+(2741/130977000)\zeta(3)$ |
| Triangular prism | $-6785761/201180672000+(2147/77616000)\zeta(3)$ |
| Complete bipartite $K_{3,3}$ | $0$ |

The $\zeta(5)$ coefficient cancels in the prism sum even though parent zero contributes $1/882$ in that column. The computation evaluates this particular family of the one-input coefficient. It does not imply such cancellation on all one-input data or classical closure of the integrated four-loop term.

[The receipt](result.json) lists all fifty signed contributions. Thirty-two survive and use 1,435,696 scalar terms in total. To replay from this directory with Python, python-flint and the repository graph dependencies, run

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B compute.py | cmp - result.json
~~~
