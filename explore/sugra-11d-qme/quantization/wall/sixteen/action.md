# Two-row action kernels in seventeen letters

Let $L$ be free Lie on the letters $V$. On $r$ coefficient slots use the map
$$
 V\otimes L^{\otimes r}\longrightarrow L^{\otimes r}
$$
given by diagonal adjoint action. Its kernel is $H_1(L,L^{\otimes r})$ by the length-one resolution of the trivial module over the tensor algebra. The slot and letter permutations are separate. The statements below concern ordinary letters before jet substitution.

At total letter length seventeen the kernel vanishes on coefficient-slot types $(6,6),(10,4),(5,5,5)$. For $(5,5,5)$ this follows immediately from [Powell, Theorem 1](https://arxiv.org/abs/2507.03453), since in relative polynomial degree two the slot types are only trivial and sign.

For the two-row types use the following small-arity input. At ten letters and five slots, the only nontrivial two-row type in the kernel is $(4,1)$, and this summand is alternating in all ten letters. At ten letters and seven slots the only type of at most two rows is the trivial one. These are the respective degrees five and seven in [Gadish and Hainaut, Table 10](https://arxiv.org/pdf/2202.12494#page=51). Their table uses odd spheres. In the notation of their $\Phi^1$ both partitions transpose under passage to Lie homology, as explained in [Powell, pp. 2 and 21](https://arxiv.org/pdf/2507.03453#page=2). The Schur label in the table for odd spheres already transposes the slot partition, so the displayed Schur label is the ordinary slot type and the displayed $S_{10}$ label must be transposed. In particular the $(4,1)$ entry occurs only beside the trivial $S_{10}$.

Apply arbitrary linear forms on the abelianization $L\to V$ on seven slots. This operation commutes with the action and selects precisely the components with singleton Lie words in these slots. It reduces the total length to ten and preserves the bound of two on the number of rows by branching. A component is specified by the lengths of its Lie words in all slots. We reason with such components of a kernel element, without asserting that individual components belong to the kernel.

* In type $(10,4)$ there are fourteen coefficient slots with two excess letters, so at most two slots contain more than one letter. Given any transposition of slots, keep these nonsingletons and both slots of the transposition among the seven uncontracted slots. The seven-slot result shows the difference under this transposition vanishes on the chosen component. Hence the original tensor is symmetric and the specified two-row part is zero.
* In type $(6,6)$ there are twelve coefficient slots and four excess letters. If any Lie word has length at least three, at most three slots are nonsingletons. Keep those and any transposed pair in five uncontracted slots. The difference must be alternating in the ten letters. A Lie word of length at least three has no alternating projection, by Jacobi at three and by induction on brackets at higher length. The difference on this component is zero.
* It remains to examine components with four doubletons and eight singletons. Antisymmetrize in six disjoint pairs of slots. Such operators detect the type $(6,6)$ by the Young symmetrizer construction. If a pair contains two doubletons, keep the four doubletons and one singleton. The corresponding pair difference must alternate all ten letters. Swapping the two length-two blocks has positive sign, contradicting antisymmetry in those slots. If all four doubletons are paired with singletons, choose any three of these pairs. For any chosen pair keep the four doubletons and its singleton. The component of the full pair alternation is alternating on the ten letters in these slots and the distinguished letter. Indeed apply the difference for this pair last, as all other pair differences preserve the kernel and slot type. This conclusion holds simultaneously for the three chosen pairs, so the component alternates in the three corresponding singleton letters, by composing transpositions through the common distinguished letter. This is excluded by the two-row slot type. Every component of the full pair alternation is therefore zero, proving the required vanishing.

The same proof works with extra singleton slots for the same relative degree and corresponding Young conditions. The above claims only use the three specified types at seventeen letters.

## Independent ten-letter replay

The argument needs only upper bounds. The [character computation](verify.py) obtains the domain as $p_1 s_{(a,b)}[L]$ from Poincaré–Birkhoff–Witt with one distinguished letter. For each shape [the fixed columns](action.txt) are alternated by columns as in the main test. Reserve the first letter, take $b$ skew pairs and put the remaining $a-b$ words in the first row. Apply the distinguished letter once to each word by the adjoint derivation. On associative word functionals the result is the directional derivative of the product of $b$ two-by-two determinants and $a-b$ single functional values. The [rank test](action.cpp) over the prime 1009 gives the following sums across all shapes.

| Slot type | Shapes | Source copies | Certified independent copies |
|---|---:|---:|---:|
| $(4,1)$ | 41 | 2349 | 2348 |
| $(3,2)$ | 39 | 2876 | 2876 |
| $(6,1)$ | 25 | 114 | 114 |
| $(5,2)$ | 33 | 211 | 211 |
| $(4,3)$ | 30 | 191 | 191 |

Only the completely alternating ten-letter copy of $(4,1)$ is omitted. Thus no external rank table is required.

## Relative degree two without a table

This case applies to $(10,4)$ at sixteen letters and $(5,5,5)$ at seventeen. Only one slot is a doubleton and the others are singletons. On three slots and five distinct letters the image of one minus a cyclic slot rotation has dimension $5\cdot6\cdot2\cdot2=120$. Choose the distinguished letter, the bracket pair and the order of the other two singletons. Place the doubleton first. The three cyclic rotations are distinct basis tensors and taking consecutive differences leaves two. On these 120 explicit columns [the action has rank 120](low_action.py), using associative expansion and elimination modulo 1009. Since the action commutes with cyclic rotation, the three-slot kernel is fixed by every three-cycle.

Fix a component with the doubleton at slot $k$. Retain any three slots containing $k$ and evaluate the other slots on linear forms on the abelianization. Thus each three-cycle meeting the doubleton transports this component to its corresponding component in the rotated positions. The same is true of a three-cycle $(i,j,l)$ avoiding $k$, since
$$
    (i,j,l)=(k,l,i)(k,i,j)
$$
and the first step moves the doubleton to $i$, which is in the support of the next step. Hence the full kernel is fixed by the alternating group on slots. Only the trivial and sign slot types remain, excluding both required types.
