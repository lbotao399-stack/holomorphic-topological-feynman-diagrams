# Exceptional colours on the order-seven scalar support

Let $L$ be free Lie on the ordinary colour letters, before replacing them by odd jets. In the [seventeen-letter model](../seventeen/README.md) write $C_k=(\operatorname{Sym}^kL)_L$ and $M_\lambda=(S_\lambda L)_L$. Add $C_{18}$ evaluated by a degree-eighteen Chevalley generator and $M_{(15,3)}$ evaluated by the symmetric gradient pairing below. Products have the same meaning as at seventeen, including $\operatorname{Sym}^2 C_8$ for the two independent octics. Triangular changes of the symmetric generators by lower products preserve the comparison.

On the ordinary colour shapes allowed by the [quadratic](../straighten.md) and [cubic](../cubic.md) tests for **strictly invariant scalar integrals** at determinant order seven, the evaluation into the actual $E_8$ invariants is an isomorphism at both lengths eighteen and nineteen, using the action ranks below. In particular it is onto at eighteen and injective at nineteen there. This argument gives no comparison for a coefficient with one vector slot.

## Source and target

The [character calculation](verify19.py) uses all squarefree Möbius divisors through nineteen in the free Lie PBW coefficient. For the target it extracts the trivial coefficient of the Adams characters of the adjoint by the [root recursion](../../../../type-i/exceptional/characters.py). The source uses the cyclic character for $C_k$ and $(1-p_1)s_\lambda[L]$ for $M_\lambda$ where the diagonal letter action is injective. Here $p_1$ denotes a single letter.

At eighteen the eligible shapes all have first row at least fifteen. At nineteen they have first row at least ten. In $s$ additional letters, with metric products allowed, the first row increases by at most $s$. Indeed if $t$ slots contain nonsingleton Lie words, isolate the other slots by branching from the original shape. Each nonsingleton Lie word of length $l$ has first row at most $l-1$ by antisymmetry. Apply the tensor product first-row bound and include the remaining metric letters. Each original row loses at most $t$ boxes.

* The $(7,5,5)$ relation from seventeen gives no descendant here, including its metric product. Its first row is at most eight and nine, respectively.
* The $(5,5,5)$ generator is also absent. For $(8,4,4)$ at nineteen the first row is at most eleven and the third row is positive. Every eligible shape of width at most eleven has two rows.
* For $(10,4)$ and $(6,6)$ use the [diagonal-action tests](../action/) through length nineteen, requiring at nineteen for $(6,6)$ only the cubic shapes. Metric products require the lower counts. The first action on $(15,3)$ is injective by bracketing singletons as at seventeen.

The [receipt](replay.log) contains all seven and eighteen possible shapes, including zero multiplicities. The nonzero counts require $195+3214=3409$ independent copies. A label gives the successive row lengths in base 36, one digit per row.

## The new term

Write $T_k$ for the normalized symmetric average of an ordered adjoint trace of length $k$. Pair last slots by the inverse invariant form. The polynomial
$$
 G(X,Y)=\sum_{j=0}^3(-1)^j\binom 3j
 \big\langle T_8(X^{7-j},Y^j,-),T_{12}(X^{8+j},Y^{3-j},-)\big\rangle
$$
has bidegree $(15,3)$ and is unchanged under $Y\mapsto Y+tX$. The derivative terms from consecutive values of $j$ cancel. This gives the required two-row highest type. Polarize both rows and insert Lie words. In [the polarization](pair.h), choosing $7-j$ entries of the first row and $j$ entries of the second for the first trace has weight $(-1)^j/\binom{15}{7-j}$ per choice. Each symmetric matrix product is computed by choosing its last factor with weight equal to its remaining fraction.

At eighteen alternate the three double columns, placing their first entries in the first row. At nineteen put one bracket in the second row. At $(16,2,1)$ place the whole first column there, bracketing its last two entries. At $(15,3,1)$ put the first entry of that column in the first row and bracket the last two. At $(15,2,1,1)$ put its first entry in the first row, the second in the second row, and bracket the last two. Split the other double columns between the rows and put the singletons in the first row. Alternate each column. These three target shapes each receive one independent copy. The ranks with the column from $G$ last are
$$
 45+1=46,\qquad 91+1=92,\qquad 410+1=411,\qquad 414+1=415 .
$$

For the Lie resolution the first-jet contribution of $M_{(15,3)}$ vanishes. Its coefficient after taking the positive gauge differential is $S_{(15,3)}$ on the five odd first jets, hence the transpose $(2,2,2,1^{12})$ on a five-dimensional space, which has too many rows. In addition to the first action bound, the [relative degree-two calculation](../sixteen/action.md#relative-degree-two-without-a-table) excludes this coefficient type. The new factor thus gives no gauge cohomology at its starting length, using the same translation resolution with spectators as in the lower comparison.

## Lower bounds inside the model

First use ordinary products of ordered traces of adjoint matrices. PBW expands each trace into symmetric invariant forms applied to Lie words. Through degree nineteen the primitive degrees of $E_8$ that can occur are $2,8,12,14,18$. Products of these cyclic factors are in the model.

For a marked pair of words of lengths seven through ten, close each trace with one extra slot and pair the slots by the inverse invariant form. In the PBW expansion each augmented word has length at most eleven. Invariance moves brackets off its marked input, leaving that input in a single factor of degree two or eight. Pairing a degree-two factor just substitutes a Lie word. Pairing two octics gives an invariant on fourteen letters in the old model by the [lower comparison](../sixteen/README.md). All remaining substitutions and products are allowed at the lengths in question.

For the four two-row shapes $(19-b,b)$ with $6\le b\le9$ also take an invariant on seventeen slots. Denote the adjoint matrices by $\rho$, the normalized symmetric product of the first six matrices by $A$, and the ordered product of the other eleven by $B$. For dual bases under the invariant form use
$$
 J(A,B)=\operatorname{Tr}(\Phi(A)B),\qquad
 \Phi(A)=\sum_{\text{basis }i}\rho(e_i) A\rho(e^i).
$$
The [seventeen-letter surjection](../seventeen/README.md) puts this invariant in the source. Either replace two of the eleven ordered inputs by $[X,Y]$, or multiply the seventeen-slot test by the metric on two additional $X$ inputs. The second option supplies the last copy at $(11,8)$. In these cases alternate $b-2$ or $b$ further $X,Y$ pairs, respectively, and fill remaining positions with $X$. The polynomials have the required weight and are invariant under $Y\mapsto Y+tX$.

## Exact realization and replay

Restrict the external labels to $\mathfrak{sl}_9$. Use the adjoint realization
$$
 \mathfrak e_8=\mathfrak{sl}_9\oplus\Lambda^3\mathbb C^9
                         \oplus(\Lambda^3\mathbb C^9)^* .
$$
The form is matrix trace on the first sector and evaluation between the other two. The code adjoins the central scalar matrix so the first block has size $81$. It acts by zero and adds zero to every positive-length trace. The traceless action of a matrix on the exterior cube subtracts one third of its trace from its exterior action. The dual action is negative transpose. Two exterior vectors bracket by the wedge paired with the volume form, and two dual vectors use the negative dual wedge. The mixed bracket is fixed by invariance of the pairing. The [integer checks](rank.cpp) verify skew symmetry, invariance and Jacobi for three times the bracket. The traceless diagonal gives the eight-dimensional Cartan, with $72$ matrix roots and $84+84$ signed triple weights. The exterior powers, their duals and the traceless matrices are distinct irreducibles under $\mathfrak{sl}_9$, and their nonzero brackets connect all three. Thus the noncentral algebra is simple of rank eight with 240 roots.

The trace blocks of sizes $81,84$ determine the dual block by reversal and the length sign. A trace with one marked input and all other inputs in $\mathfrak{sl}_9$ vanishes on the other two degrees of this $\mathbb Z/3$ grading. Therefore two such gradients can be paired by matrix trace after subtracting the scalar projection. The [exchange calculation](exchange.h) uses all three blocks for the internal contraction. Since $A$ is self-adjoint for the invariant form, so is $\Phi(A)$. This permits the same reversal rule on the final eleven-letter trace.

Run `bash replay.sh | cmp - replay.log` with Python 3, NumPy and C++17. The [column file](columns.txt) gives the shape and the counts of ordinary, marked and exchange columns. For ordinary and marked columns the digits before the slash give lengths, with the two marked words first when present. The permutation after the slash orders the positions numbered from zero down successive Young columns. The [trace program](traces.h) starts with the row number in each position and alternates independently in the columns. For exchange columns, a single digit before the slash counts the pairs split between $A,B$. The remaining pairs are adjacent in $B$ before permutation, following the two bracket positions and the split labels. An initial zero in a two-digit prefix instead selects the metric test with no bracket positions. The remaining digit again gives the split count. The eleven positions of $B$ are permuted as recorded. The four $G$ columns are computed directly.

All evaluations and elimination are modulo $1009$. Symmetric averages, the traceless projection and the form denominators are units there. Each pivot supplies a characteristic-zero lower bound. The fixed inputs require no independence assumption on the sample distribution.
