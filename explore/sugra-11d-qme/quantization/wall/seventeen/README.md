# The exceptional gauge colours through seventeen letters

Start from the [comparison through sixteen](../sixteen/README.md) and adjoin the diagonal adjoint coinvariants of $S_{(8,4,4)}L$, evaluated by the [mixed tetrahedron](mixed.md). Here $L$ is free Lie on the ordinary input letters. The evaluation is an isomorphism through sixteen letters. At seventeen it is onto with one irreducible kernel of type $(7,5,5)$. Its projection onto the $(7,5,5)$ component of the new first brackets is an isomorphism. In particular the kernel may be a relation with previous tensors.

The [character calculation](verify17.py) uses the [action kernels](../sixteen/action.md) and the cyclic PBW character. In the first bracket on $(8,4,4)$ the action of a distinguished letter is injective. Indeed acting in the three symmetric rows gives different locations of the doubleton. Vanishing forces symmetry of the distinguished letter with each row, hence full symmetry, excluded by the shape. Removing one box and adding a vertical pair, then subtracting $s_{(8,4,4)}h_1$, gives nine shapes of multiplicity one. In the [actual character minus the previous model](verify17.log) eight of these occur, each once. Their dimensions sum to
$$
 5409471180024-5409464169020=7011004.
$$
The remaining shape $(7,5,5)$ has dimension $136136$. The mixed tetrahedron separates the eight new copies from every previous term. It remains to prove injectivity on the previous model.

## Order of the cyclic projections

Apply the [orthogonal kernel argument](octics.md). In any actual relation the double octic vanishes in its independent-row quotient, and all other terms then give an equality in the formal reflection-even cyclic algebra. Use the cyclic pieces $C_j=(\operatorname{Sym}^jL)_L$ of the [cyclic comparison](../../../../type-i/exceptional/three.md). Substitution of brackets preserves the cyclic degrees. In a list of degrees, a two denotes one metric factor with Lie inputs.

At total cyclic degree sixteen first take the signatures $(14,2)$ and $(10,4,2)$ of a fourteenth trace and of the two-row factor $(10,4)$, each with a metric. The first-bracket test for the latter is [injective](../../../../type-i/exceptional/pair104.md#a-single-bracket). Next take $(12,2,2)$ and $(6,6,2,2)$, since the first bracket of $(6,6)$ also separates on the pair of sixes. In each case the position of the bracket in a high factor or a metric is distinguished by its length in that factor. The product of $(5,5,5)$ and a metric is detected by $(6,4,4,2)$ from the [three-row calculation](../sixteen/README.md#the-new-three-rows). The first possible even cyclic degree of the fifteen-letter generator is fourteen. Its degree-fourteen projections necessarily have at least three blocks, since a single bracket on a product of two symmetric powers has third row at most one. Thus it contributes to none of the preceding signatures with one other block, or to $(6,6,2,2)$ since a six would then be symmetric on six of the original entries, beyond the five columns. The remaining one-octic and pure metric products separate by the eight-block and two-block projections.

At total degree fourteen take $C_{14}$ first, then the $(10,4)$ tests of the next section. Their first two signatures have no metric, and the two-block argument just given excludes $(5,5,5)$. The sole supplementary test, at $(10,4,1,1,1)$, uses three blocks of lengths in cyclic degrees $(6,4,4)$. This external shape occurs in none of the $(5,5,5)$ second brackets. The [three-row tests](three17.cpp) then separate the latter on the same cyclic degrees.

For a twelfth trace with a metric take $(12,2)$. For $(6,6)$ with a metric take $(6,6,2)$. In the latter the [fifteen-letter tests](../../../../type-i/exceptional/fifth.md) leave at most the copy of $(8,5,1)$ at fourteen letters in the high factor and the copy of $(6,6,1,1,1)$ at fifteen. For the first take $(6,4,2,2)$ with the inner two-block of length four, as in the [sixteen-letter calculation](../sixteen/README.md#products-and-two-row-projections). The outer metric has length three. The second exceptional type has outer metric of length two, so cannot interfere. For that type take $(4,4,4,2)$ from the triple of fours. Again the one-octic products with three metrics and pure metric products separate by their highest signatures.

At degree twelve take the twelfth trace, then the tests for $(6,6)$ below, then one-octic and metric products. The remaining lower degrees separate by the same single-trace coefficients as at sixteen. Cyclic factors of the same degree are multiplied in their symmetric algebra. In particular a product with metrics is injective once the higher factors are detected on blocks distinct from the metric blocks, or on metric blocks distinguished by length as above.

## Three brackets on $(10,4)$

Use the projections of the [gradient pairing](../../../../type-i/exceptional/pair104.md) onto $(10,4)$ and $(8,6)$ as at sixteen. To obtain the latter move two of the ten entries from the longer to the shorter row, summing over choices. The [fixed rank test](pair17.cpp) additionally uses the following projection at $(10,4,1,1,1)$.

Write $t_{m,j}$ for the symmetric vector trace on $m-j$ copies of $X$ and $j$ of $Y$, normalized by averaging. Before the two-row projection, the coefficient of $t_{6,a}t_{4,b}t_{4,c}$ in the reflection-even pairing is given by the following list, with the last two factors interchangeable.

| $(a,b,c)$ | Coefficient |
|---|---:|
| $(3,0,4)$ | $420^2$ |
| $(0,4,3)$ and $(6,0,1)$ | $168\cdot420$ each |
| $(3,2,2)$ | $20160^2/(2\cdot3\cdot4\cdot2\cdot8)$ |

Indeed differentiating the squared fourth trace gives $8(105/2)=420$ times the cubic matrix power with a fourth trace. Differentiating the two-trace in the $t_6t_2$ term gives $2\cdot84=168$ times the first power with a sixth trace. For the odd pairing the partition $(3,2,2)$ in the seventh elementary symmetric polynomial contributes $1/(3\cdot2^2\cdot2!)$. Converting three power sums to vector traces and using the inverse form supplies $1/(8\cdot2)$.

Take the coefficient of $z^3$ after $Y\mapsto Y+zX$ to obtain bidegree $(10,4)$. Keeping $i,j,k$ copies of $Y$ in the respective blocks gives the multiplier
$$
 \binom ai\binom bj\binom ck,\qquad i+j+k=4.
$$
Average over the $10!4!/((6-i)!(4-j)!(4-k)!i!j!k!)$ distributions. Antisymmetrizing four pairs between the two rows keeps only the $(10,4)$ type, which has multiplicity one in the two symmetric powers. This explains the additional test, including its relative coefficients.

## Two brackets on $(5,5,5)$

The initial projection to $C_6 C_4 C_4$ has multiplicity one in the indicated form. The sole bracket is in the six-block, whose hook $(5,1,1)$ has complement $(4,4)$ in $(5,5,5)$. Its coefficient is [nonzero](../sixteen/README.md#the-new-three-rows). For three row arguments $A,B,C$, alternate them independently in five triples, in one triple placing $[A,B],C$ into the six-block and in each of the remaining four placing one entry in each of the three blocks. The distinguished triple sums the three cyclic choices, omitting an overall factor of two. Symmetrize the entries of each block. This map is nonzero already on a decomposable hook and two fourth powers by the determinant test at sixteen, so it is the required projection up to scale.

Polarize the three row arguments **before** substituting the Lie words. The [test](three17.cpp) picks the three distinguished entries, one per row, and groups the four other alternating triples by the coefficients of the fourth power of a $3\times3$ determinant. For an assignment matrix $n$ its row $i$ gives the numbers sent to the six-block and the two four-blocks. Test the latter on four first letters and four second letters, respectively, killing all brackets there. If the remaining row has $a_i$ first and $b_i$ second letters, its assignment multiplier is
$$
 n_{i1}!\,(a_i)_{n_{i2}}(b_i)_{n_{i3}},\qquad
 (a)_r=\frac{a!}{(a-r)!}
$$
with zero for $r>a$. This leaves a cyclic functional on nine letters in the six-block. At $(7,5,5)$ one also uses the hook of the first four-block on five letters. Mark a bracket and a singleton there, evaluating the alternating triple on the first three labels. Use two further first letters. If $d_i$ marked positions belong to row $i$, replace $(a_i)_{n_{i2}}$ by $(n_{i2})_{d_i}(a_i)_{n_{i2}-d_i}$, counting $a_i$ after the marks have been removed. This gives block lengths $(8,5,4)$.

## Five brackets on $(6,6)$

Use the [two Young projections](../../../../type-i/exceptional/fifth.md) to cyclic degrees $(6,6)$ and $(4,4,4)$. Each is nonzero on the initial factor. On six skew pairs the first projection chooses one entry of each pair for each block. For the second distribute two pairs on each edge of the triangle of blocks and put one endpoint in each corresponding block. All choices carry the orientation signs. These maps use only the $(6,6)$ component since the other constituents of $\operatorname{Sym}^6(\Lambda^2 L)$ have at least four rows.

The [tests](rows17.cpp) on two blocks take linear forms on symmetrized cyclic words, retaining terms where one block has one of the six label weights
$$
 (6),\ (5,1,1),\ (6,2),\ (5,2,1),\ (4,2,2),\ (4,1,1,1,1).
$$
On three blocks use a linear form on the first supported on four first letters and on the five-letter hook with two first letters and the alternating triple of the first three labels. Apply cyclic functionals to the remaining two blocks. Only a lower bound is needed, so no assertion of sufficiency for arbitrary weight restrictions enters.

For some tall columns the dual tests alternate the labels occurring only once from the sixth label onward. These form a terminal interval lying entirely in the first column. Within a cyclic word replace all labels in that interval by the same marker and use the sign of their original order at the least cyclic rotation. On a tie with opposite signs give zero. When the two residual blocks can both carry such labels, keep their order and include also the sign of inversions across blocks. These are well-defined cyclic functionals alternating in the designated labels. Hence in the first-column alternation it suffices to retain these labels in increasing order, omitting a common factorial. Elsewhere two alternating positions already antisymmetric in a bracket or a skew pair may similarly be ordered, omitting a factor of two for each disjoint pair.

## Replay

Run `bash replay.sh` with Python 3, NumPy and a C++17 compiler. The column format is that of the [sixteen-letter comparison](../sixteen/README.md#replay), with digit `g` for position sixteen in the permutation. In the three-row test use three consecutive groups of five slots. In the six-pair test the two flags after each multiplicity enable alternation of singleton labels and the triple of fours. All three programs require every listed column to increase rank modulo $1009$.

| Factor | Shapes | Independent copies | Fixed columns |
|---|---:|---:|---|
| $(6,6)$ | 220 | 6416 | [columns](rows17.txt) |
| $(10,4)$ | 82 | 340 | [columns](pair17.txt) |
| $(5,5,5)$ | 22 | 32 | [columns](three17.txt) |
