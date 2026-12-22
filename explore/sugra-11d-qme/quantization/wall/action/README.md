# The diagonal adjoint action at the next wall orders

Let $L$ be the free Lie algebra on an ordinary letter space $V$. For a partition $\lambda$ of $r$ write $S_\lambda$ for the Schur functor. The diagonal action is
$$
 \delta\colon V\otimes S_\lambda L\longrightarrow S_\lambda L,
 \qquad z\otimes T\longmapsto \operatorname{ad}_z T .
$$
Here the adjoint acts on each of the $r$ slots in turn. The total letter count $q$ includes $z$. The kernel is the first Lie homology, using the two-term resolution over the tensor algebra. All statements are on ordinary letters and so pass to jet labels with their Koszul signs.

**Injectivity.** For $r\ge6$ the kernel is zero in each of the following ranges.

| Slot shape | $q-r$ |
|---|---|
| Any two- or three-row shape | 1 through 4 |
| Two or three rows, second row at least four | 5 |
| $(6,6)$ | 6 and [7](marked/) |

The second assertion uses at least four columns of height two or more. In particular the full ranges include $(6,6)$ through 19 letters, $(10,4)$ through 19 and $(5,5,5)$ through 20. They also give $(8,4,4)$ through 21.

## Small restrictions

Take multilinear letters, using polarization. An element in the kernel on $L^{\otimes r}$ has components indexed by the ordered word lengths. Keeping a set of slots and applying arbitrary linear functionals on the abelianization to all other slots commutes with the action. This retains exactly singleton words on the evaluated slots. The excess $q-r$ is unchanged. The possible slot types after restriction have no more rows than the original type.

The [source character](check.py) in a slot shape $\mu$ is $p_1 s_\mu[L]$, with $p_1$ marking the distinguished letter and $s_\mu[L]$ the Schur character on free Lie words. The sums of its multiplicities and the lower bounds obtained from [fixed columns](small.txt) and [the eleven-letter test](eleven.txt) are as follows. The combined six-slot rows include every shape with two or three rows.

| Slots | Letters | Source | Rank at least | Only untested letter type |
|---|---:|---:|---:|---|
| Six | 7 | 17 | 17 | |
| Six | 8 | 153 | 153 | |
| Six | 9 | 1027 | 1027 | |
| Six | 10 | 5844 | 5844 | |
| $(2,2,1)$ | 10 | 2883 | 2883 | |
| $(3,1,1)$ | 10 | 3471 | 3470 | $(2,2,1^6)$ |
| $(3,2)$ | 11 | 12985 | 12985 | |
| $(4,1)$ | 11 | 10529 | 10528 | $(2,2,1^7)$ |

For the two-row types on five slots and ten letters use the [earlier ranks](../sixteen/action.md#independent-ten-letter-replay). There the only possible kernel outside the symmetric slot type has shape $(4,1)$ and alternates in all ten letters.

For excess at most four at most three words are nonsingletons. Choose any transposition and retain its two slots and all nonsingletons among six. The restricted tensor is symmetric in its six slots by the table and branching. Therefore the component of the difference under this transposition is zero. This holds for each word-length component, hence the tensor is symmetric. This proves the first assertion.

## An intersection on the letter labels

Suppose that on $N-1$ specified letter positions together with each of several further single positions the tensor has type
$$
                   \alpha=(2,2,1^{N-4}),\qquad N=10,\ 11.
$$
Then it alternates in those further positions. To prove this, project the common positions onto one of the two corner deletions $\beta$ of $\alpha$. Each projection preserves the hypotheses. For a new position $i$, the sum $J_i$ of transpositions between $i$ and the common positions acts by the content $c$ of the deleted corner, its column minus its row. This follows by subtracting the two central transposition sums in the branching rule. Thus $c=0$ or $3-N$.

Symmetrize any two further positions $i,j$. Both eigenvalue equations still hold. In the branching order adding $i$ first, then $j$, the second content must now be the eigenvalue of $J_j+(i,j)$, equal to $c+1$. But the addable contents of $\alpha$ are $2,-1,2-N$. Neither $1$ nor $4-N$ belongs to the list. So the symmetrization is zero. The same conclusion holds for the sign representation on each extended set, by transpositions through a common position.

Apply this observation to a word-length component with the extra positions singletons. Embed Lie words in the tensor algebra. On the singleton positions the letter transpositions act exactly as slot transpositions. A component of an element of slot height at most $a$ cannot alternate in more than $a$ such slots. Indeed fixing the word lengths commutes with permutations on that singleton subset.

## Excess five and six with a word of length at least three

At excess five take a slot shape with at most three rows and second row at least four. Thus $r\ge8$. At excess six use shape $(6,6)$. Let $k$ be the number of nonsingletons. First suppose $k\le3$ and that some word has length at least three.

For a transposition meeting the nonsingletons keep the union of its slots and all nonsingletons, of size at most four. Complete to four slots in any fixed way. Retain one more arbitrary singleton to make five and evaluate all others on the abelianization. The component of the difference under the transposition has no symmetric slot contribution. By the table its letter type is confined to $\alpha$ of the preceding test. At ten letters the extra sign possibility vanishes on such a component. A Lie word of length at least three has zero alternating projection, by Jacobi at length three and by the right-nested spanning set in higher lengths.

The four fixed slots together with $z$ have $N-1$ letters. There are $r-4$ choices of the further singleton. This exceeds the allowed height, forcing the difference to vanish. The transpositions meeting the nonsingletons generate all slot permutations. More explicitly the fixed component projection agrees on $T$ and on each of these transpositions applied to $T$, for every $T$ in the indicated kernel isotype. Iteration proves agreement on its slot average, which is zero. This argument removes every such component.

The remaining long-word case is excess six, $k=4$, with lengths $3,2,2,2$ on the nonsingletons. Alternate in six disjoint pairs of slots, which detects the slot type $(6,6)$ by Young symmetrization. If two nonsingletons are paired together, keep that pair and another pair meeting a nonsingleton along with all four nonsingletons, within five slots. The two pair differences can be applied last. They annihilate both the symmetric and the $(4,1)$ slot types, the only possibilities in the smaller kernel. Indeed the latter is the standard summand of the permutation representation on five objects. Otherwise each nonsingleton is paired with a singleton. Apply the difference on each such pair last, in turn. The component belongs to the specified $\alpha$ on the common ten letters and each of those four singletons. The intersection test forces zero since the height is two. This proves vanishing in every component with a long word.

## Only doubletons and singletons

Here $k=q-r-1$ is four or five. Project the action to the output with one specified doubleton raised to length three and every other length unchanged. The terms raising a singleton to length two would require a source containing a tripleton, already excluded. Hence bracketing $z$ into the specified doubleton gives zero. The kernel of $V\otimes\Lambda^2 V\to L_3$ is $\Lambda^3 V$ by Jacobi. Doing this for all doubletons makes their $2k$ letters and $z$ fully alternating. In particular the component is symmetric on the $k$ slots of length two.

Retain these $k$ slots and one more singleton. All components of the restriction have $k$ doubletons and one singleton. In this restriction a transposition difference has **fully alternating** letter type. Here is a direct proof. There are $m=2k+2$ letters. In each fixed position of the singleton the possible letter types come from $\Lambda^{m-1}V\otimes V$, namely sign and the sign twist of the standard representation. For the latter use the multilinear model of $m$ positions modulo the constant line, after removing the sign twist. With the singleton in a prescribed position the source line is spanned by its basis vector modulo constants. The bracket on that singleton projects it to a nonzero multiple of the sum of the two basis vectors in its new pair. Indeed antisymmetrization in the pair becomes symmetrization after the twist. All other letters were already alternating. For the $k+1$ possible target pairs these pair sums have a unique linear relation modulo constants, their total sum. The map is equivariant for permutations of whole output pairs, which have even letter sign, and every source line has the same scalar in transported bases. Thus its kernel in this letter type is symmetric on the slots. This proves the assertion about differences.

Fix the $k$ doubleton slots. For any $k$ disjoint pairs each joining one of them to a singleton, apply the corresponding pair differences to a kernel tensor. On the fixed component, each difference can be applied last with the corresponding $k+1$ slots retained. Thus the $k$ selected singleton letters alternate by the intersection test for sign. There are more than the slot height, so the component is zero.

To see why this suffices even if some slots are unpaired, take the fixed component as a map on a slot Specht module. It is invariant under permutations of the $k$ doubleton slots. Realize the Specht module by products of leading minors with one variable column per slot and the heights given by the partition. These products span by the Young construction. Average over the doubleton slots, or equivalently substitute a common column there and recover by polarization. A minor containing two such columns vanishes. If a common column occurs as a height-one minor, some minor of height at least two contains none, since there are at least $k$ such minors. Multiply that minor by the first entry of the common column and expand by Cramer's rule. This writes the product with the common column inside the larger minor in each term. Repeat. Every resulting product is alternating in $k$ disjoint pairs of the required kind before averaging. The map annihilates all of them, proving it is zero.

## Replay of the multiplicities and ranks

The [calculation](action.cpp) uses the row lengths of the slot shape padded to three, the length in letters, the ordinary letter shape, the source multiplicity and the required number of pivots. A leading bit chooses the sign twist. Each column gives word lengths, then a slash, then the permutation of eleven positions in digits $0$ through $9$ and $a$. Unused positions are fixed. As in the [earlier test](../sixteen/action.md), take consecutive columns of the letter shape, label them from one downwards and alternate within each. Reserve the first permuted letter as $z$ and bracket the other blocks from the right. Read the resulting slots down successive columns of the slot shape. Alternate each column and pass to symmetric rows. In the ordinary case the evaluation on three associative word functionals is a product of minors. The action is its derivative, summing over all slots receiving the bracket.

For tall letter shapes one can tensor the entire multilinear calculation with the sign representation on **letters**. This transposes the letter shape. It is implemented on odd generating letters by the graded Lie bracket, Koszul permutations of word slots and the odd diagonal derivation. Indeed record the sign of the permutation listing all individual letters in the word order. Interchanging blocks of lengths $a,b$ changes it by $(-1)^{ab}$, producing exactly these rules. The slot shape stays unchanged since the slot symmetry now acts by the graded permutations. Accordingly use the columns of the transposed letter shape for this test. Within each graded symmetric row, multiply the functional values on even words and use a determinant on the odd ones. This defines a linear functional on each homogeneous row summand. Its particular integer values are fixed by the code. A column increasing rank modulo $1009$ increases characteristic-zero rank. The calculation makes no claim that the two untested copies vanish in the small problems.

Run `bash replay.sh | cmp - replay.log` here with Python 3 and a C++17 compiler. The [receipt](replay.log) counts all $644$ multiplicity blocks.


## The transport test at determinant order seven

For a **strictly** transport-invariant scalar coefficient at this order one may restrict the letter type by the [quadratic](../straighten.md) and [cubic](../cubic.md) shear tests. This applies in particular to the leading connecting class in the [corrected translation resolution](../sixteen/sixteen.md#a-transport-lift-through-the-relation-complex) when every preceding action kernel vanishes. It does not require the initial gauge representative to be strictly invariant.

The [character calculation](support.py) intersects $p_1 s_\lambda[L]$ with those tests. The [ordinary action calculation](support.cpp) on the [fixed columns](support.txt) gives the full source rank on that intersection.

| Letter count | Slot type | Letter types | Independent columns |
|---|---|---:|---:|
| 19 | $(6,6)$ | 4 | 160 |
| 20 | $(6,6)$ | 14 | 2750 |
| 20 | $(10,4)$ | 27 | 2596 |

Here each header gives the letter count, the two slot row lengths, the letter shape, the multiplicity and the required rank. The columns use the ordinary convention above, with one base-36 digit per position, starting at zero, without padding. Run `bash support.sh | cmp - support.log` for the [5506 pivots](support.log).
