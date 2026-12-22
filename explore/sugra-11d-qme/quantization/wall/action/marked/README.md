# Nineteen letters in the slot type $(6,6)$

Use the [diagonal adjoint action](../README.md) with actor $z$ and twelve Lie words. The map
$$
      V\otimes S_{(6,6)}L\longrightarrow S_{(6,6)}L
$$
is injective in total letter degree nineteen. Work multilinearly throughout. Keep the entire slot isotype inside $L^{\otimes12}$. Let $k$ be the number of slots occupied by words of length at least two, so $1\le k\le6$. Call these the long slots. Evaluating any complementary singleton slots on the abelianization preserves the kernel condition. With $r$ slots retained, there are $r+7$ letters including $z$.

## Choosing one letter before taking the action

Fix one of the $N$ distinct letters, say $x$. Projection of a kernel element onto the terms with actor $x$ is injective, equivariantly for permutations of the remaining $N-1$ labels. Indeed if this projection is zero, fix the slot containing $x$ and take its maximum occupied length. In the output one length higher only the action on this slot can contribute. On words containing $x$ exactly once the other letters act freely by left adjoints. Right-nested words ending in $x$ span by Jacobi, and are independent by taking associative terms ending in $x$. The leading action is therefore injective, a contradiction.

Consider now the output with $x$ in a specified slot. Take coinvariants for the other letters acting simultaneously on all slots. Terms whose actor differs from $x$ disappear. The slot containing $x$ is a free tensor-algebra module based at $x$, by the preceding argument. Thus the quotient identifies with the tensor product of the other slots, moving actions off the marked one by the antipode. Explicitly $[x,u]$ in this slot goes to the sum of the actions of $u$ on all remaining entries. The two minus signs come from $[x,u]=-[u,x]$ and the diagonal relation.

For the slot type $(a,b)$ use two symmetric rows, with highest weight imposed by column alternation. Sum the preceding identity over the removed positions in either row separately. Brackets within a row cancel in pairs. The two resulting maps delete one entry of the first or the second row and bracket it into each entry of the opposite row. Both must vanish on the projected kernel. Their targets are ordinary products of symmetric powers, and any linear combination of test functionals on them is sufficient for a lower rank bound.

A kernel of letter type $\rho$ must now survive **every** corner deletion of $\rho$. Indeed restriction to $S_{N-1}$ contains all such types and the marked projection is injective. This also applies to kernel elements supported on at most a fixed number of singleton slots. That subspace is stable under both sets of permutations.

## Small restrictions

Here is the list after the [branching and rank checks](replay.log). A listed possibility is an upper bound only.

| Slot type | Maximum singletons in source | Possible ordinary letter types |
|---|---:|---|
| $(3,2)$ | 5 | $(4,4,1^4)$ |
| $(3,2)$ | 1 | none |
| $(4,1)$ | 1 | $(3,1^9),(3,2,1^7),(3,2,2,1^5)$ |
| $(4,1)$ | 0 | none |
| $(5,1)$ | 1 | $(2,2,1^9)$ |

For $(3,2)$ with zero singletons the second row of the table suffices. For four long slots and no singletons the symmetric slot type needs one further fact. In
$$
         V\otimes\operatorname{Sym}^4(L_{\ge2})
$$
at total degree eleven, no action kernel has letter width at most two. After twisting by the letter sign these are exactly the shapes of height at most two. All are seen with two odd generators at weight $(6,5)$, each with weight multiplicity one by the two-row character formula. The [character count](check.py) gives $3+4+4+2+1=14$ copies. The [direct action](width.py) on these generators gives fourteen independent columns by expanding the right-nested words in the associative algebra and using graded symmetric products.

## One to three long slots

Use products of six disjoint pair differences, each difference being the identity minus the transposition of a pair of slots. Their images span the $(6,6)$ isotype by Young symmetry. It suffices to annihilate every fixed long-slot component of such products. The projection fixing the set of long slots commutes with permutations among the remaining singleton slots. On these, slot permutations agree with the permutations of the corresponding tensor positions in the letter expansion.

Choose two of the pairs covering as many long slots as possible. Unless there are three long slots in different pairs, the two chosen pairs and all the long slots fit in four positions. Complete to four, then choose any additional singleton. Retain these five slots, taking the two chosen pair differences last. They kill the symmetric and $(4,1)$ types, since the latter is contained in the permutation representation on five objects. Only $(3,2)$ is left. On the eleven common letter positions, including the actor, and each possible additional singleton the component therefore has type $(4,4,1^4)$.

Apply the [intersection of letter restrictions](../README.md#an-intersection-on-the-letter-labels). The removable contents of $(4,4,1^4)$ are $2,-5$, and the addable contents are $4,-1,-6$. Adding one to either removable content does not give an addable one. Thus the additional positions alternate. There are more than two such positions, impossible for slot height two. In the exceptional case of three distinct pairs retain the three long slots and any two of their partners. Fix one partner and vary the second. This proves alternation of the other two for each fixed choice, hence of all three. This again exceeds the height.

## Four long slots

All kernel elements now have at least four long slots. Retaining these four and any one singleton gives a restriction with at most one singleton. By the table it has only the symmetric and $(4,1)$ slot types. We first prove that the component with these four prescribed long slots is symmetric on them. The only other possible type on the four is $(3,1)$. View the component projection as a linear map on the kernel isotype, and compose it with the $(3,1)$ projector on these four slots. For any extra slot $i$ this map factors on the right through the $(4,1)$ projector on the five slots. Indeed projecting the other seven slots to singletons commutes with every operation on those five slots. The sum of transpositions between $i$ and the four prescribed slots therefore acts on the right by the content $3$.

Sum over all eight extra slots. This would give $24$. But in the restriction of $(6,6)$, the complementary type to $(3,1)$ is $(5,3)$ by the rectangle rule. Subtracting the two internal transposition sums from the full one gives
$$
                  c(6,6)-c(3,1)-c(5,3)=24-2-10=12,
$$
where $c$ is the sum of box contents. Hence this projection vanishes. The remaining eight singleton slots have type $(6,2)$, complementary to $(4)$.

Apply again a product of six pair differences. A pair of long slots gives zero by the symmetry just proved. Otherwise the four long slots are paired with four singletons. The other four singletons alternate in two disjoint pairs. Their type must be $(2,2)$, since the other two-row types on four slots are killed by these differences. Consequently the four selected partners are symmetric among themselves. Indeed the first rows of the two four-slot types must add to at least six, and the first contributes only two.

Retaining only the long slots shows that the eleven common letter positions including the actor have width at least three by the four-slot calculation. Retain in addition any of the four partners, applying its pair difference last. The symmetric five-slot type is killed, so the table forces width exactly three on the extended twelve letters. Project to a fixed common type. It must have width three. By Pieri the four symmetric partners add a horizontal strip of length four. Such a strip contains a first-row box, which can be added first. The symmetric vector has nonzero projection on this branching order. Indeed the orders are connected by interchanging adjacent incomparable boxes and the corresponding Young orthogonal matrices have nonzero off-diagonal entries. A zero component in one order forces zero in every order. This contradicts the width-three test on each single extension.

## Five and six long slots

With five long slots remaining, retain just these five. No singleton can occur and both nonsymmetric types are excluded. Thus the fixed component is symmetric in the five long slots. If they are paired with five singletons, apply each of their pair differences last in turn and retain these five slots and that partner. The difference kills the symmetric six-slot part. Averaging on the five long slots preserves the component, so only $(5,1)$ can remain. Its possible letter type $(2,2,1^9)$ forces alternation of the five partners by the content argument, impossible for height two. If two long slots are paired, symmetry already gives zero.

Finally six long slots must all be doubletons. Apply the [doubleton calculation](../README.md#only-doubletons-and-singletons) with $k=6$. Jacobi makes the actor and all doubleton letters alternating. A difference with a singleton then forces the sign type on that restriction. Consequently the six singleton partners alternate, again impossible. This completes the proof.

## Replay

Run `bash replay.sh | cmp - replay.log`. The [multiplicity calculation](check.py) counts singletons by replacing $L$ with $L-V+tV$ in the Schur character, retaining powers of $t$ at most the cut. In each complete symmetric function it uses
$$
       h_s[L-V]=\sum_{j=0}^s(-1)^j e_j[V]h_{s-j}[L] .
$$
At a marked test use the result itself, at a direct test multiply it by $p_1$ for the actor. If one corner deletion has zero source multiplicity it requires no test. A full marked rank without a cut also suffices with a cut.

Each [record](columns.txt) gives the marked bit, singleton cut, letter sign twist bit, two slot lengths, number of tested letters, ordinary letter shape and full source multiplicity. Each column gives the word lengths and a permutation of twelve positions with unused positions fixed, using digits from zero to `b`. The direct tests reserve the first permuted letter as actor. The [program](marked.cpp) uses the [letter and slot column conventions](../README.md#replay-of-the-multiplicities-and-ranks). In a marked test the associative expansion of one Lie word acts by successive adjoints on the other. With odd generators, moving the deleted word across intervening slots gives their Koszul sign. For a deletion from the second row, reversing the bracket also gives a minus sign, with the two mutual Koszul factors cancelling. The two row outputs are evaluated separately and added. Each of the 8589 columns increases the rank modulo $1009$.
