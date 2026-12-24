# Splitting the two quotient arguments

The [six-letter bound](mixed-six-bound.md) improves, in the same order of frame degrees, to
$$
\begin{array}{c|ccc}
 h&0&12&16\\\hline
 k&\ge23&\ge20&\ge19 .
\end{array}
$$
The [positive shears](mixed-six-shear.md) lower the first threshold further to $17$. This concerns the image of all global classes. We prove vanishing on $I$ in degree six through frequency degree $16-b$ whenever $m\ge22$ and $m+b\ge24$. Here $m$ is the total ideal index and $b$ the number of $B$ fields. The lower degrees are already covered at $m\ge22$. The [induction on $b$](mixed-unary.md#the-remaining-four-slots) thus proves the statement on $I^+$ for all $m\ge24$. The two-translation reduction gives the displayed bounds since $m\ge k+(1+c)/2$ for $c=1+h/2$.

## Two bounds on the powers

By [translation and the position calculation](mixed-six-bound.md#positive-witt-calculation) use frequency degree $D=16-b$ in degree six. The remaining cases have
$$
               b\in\{0,1,2\},\qquad 24\le m+b\le29.
$$
Write $A_j$ for the chains with at most $j$ quotient arguments, namely $B$ fields and $E$ fields of $z$ power at least two. All degree-six cohomology is detected on $A_2$. Work in the chain grading of total power $D+\ell-6$ on $\ell$ arguments. It suffices to show that every degree-six cycle of $A_2$ becomes a boundary in $I$.

In $A_2/A_1$ order the two quotient arguments, first the $E$ fields, then the $B$ fields. If they have the same species, lift to the ordered complex by alternating averaging. The boundary keeps the two positions. Their mutual bracket drops out, as does a term lowering an $E$ in either position below power two. The other arguments are $E$ fields of power zero or one.

For the first position take the upper bound $u=\lfloor(D-1)/2\rfloor$ on its power, and for the second $v=\lfloor D/2\rfloor$. Each bound defines a subcomplex, since the permitted brackets never increase either power. Their sum contains all degree-six words, because $u+v=D-1$. Thus an ordered cycle is a sum of chains in these two subcomplexes. Their boundaries are opposite cycles of degree five in the intersection.

The [overlap calculation](mixed-six-split.cpp) gives zero homology in that degree for all eighteen cases. In the two ordered positions the minimum indices for types $E,B$ are $1,0$. For a position of index $i$, power $p$ and species indicated by $\epsilon=0,1$ respectively, the bracket with an ordinary $E$ of index $j$ and power $q$ has doubled coefficient
$$
                    (2i+2-\epsilon)q-(2j+2)p .
$$
Only the other positions are alternating. For instance at $m=29,b=0$ the two ranks modulo $251$ give $60710=16576+44134$. As in [the one-mark ranks](mixed-six-bound.md#marking-the-one-quotient-argument), these lower bounds suffice over the rationals. Subtract a common primitive with opposite signs in the two pieces. We now have cycles in each piece.

## A common lift with one mark

Mark the **other** quotient argument in each piece, leaving the argument with bounded power unmarked. Use the same marked differential as [before](mixed-six-bound.md#marking-the-one-quotient-argument), keeping the mark after fusion with any field, including a change of marked species from $E$ to $B$. The forgetful map takes exterior product, with signs according to the location of the mark.

Lift the two cycles by this prescription to marked chains. Together they agree with the original cycle modulo $A_1$ after forgetting marks. Lift the difference in $A_1$ with its unique quotient field marked. This whole lift is closed. Indeed in each of the two pieces the boundary vanishes modulo terms with at most one quotient field, already in ordered positions. The remaining boundary terms have their sole quotient field marked. The mark itself cannot become a low $E$ since its power in each initial piece is at least $D-4-\lfloor D/2\rfloor\ge3$. A bracket with a constant decreases it by at most one. When the unmarked quotient drops below power two, the remaining high field still has the mark. After fusion of the two fields the output also carries the mark. The remaining boundary therefore vanishes because forgetting marks on this subspace is injective. For $b=2$ the subspace is empty.

## Reduction of the marked chains

Write $U$ for the unmarked arguments with powers $p_i$, $b_U$ for their number of $B$ fields, and $C(U)=\sum_{i\in U}(1-p_i)$. Here $b_U=0,1$. Write $P$ for the sum of the positive parts of $p_i-1$ over these arguments. If $b_U=0$ subtract the largest such positive part from $P$ to get $R$, taking it to be zero in an empty list. If $b_U=1$ let $R$ be the sum of the positive parts on just the $E$ arguments. Enlarge the lifts to all marked chains satisfying
$$
       P\le 9-b_U,\qquad
       R\le \begin{cases}2&m+b\le25,\\1&m+b\ge26.\end{cases}
$$
The original lifts satisfy these bounds since only one unmarked argument can contribute positively. Both bounds are preserved under brackets. For two unmarked $E$ arguments the shifted powers add, and their positive parts sum to at least the new positive part. If the largest positive part decreases, the total drops by at least as much. For a bracket into an unmarked $B$, the $E$ contribution is simply removed from $R$. Fusing into the mark deletes an argument. When that argument was the only unmarked $B$, the new $R$ is at most the old sum on $E$ fields.

The marked power is $D-5+C(U)$, at least one by these bounds. Remove the unmarked $E_1(1)$ by the same [triangular reduction](mixed-six-bound.md#marking-the-one-quotient-argument). The preimage required there always exists because inserting this constant alters neither positive-part bound. The reduced mark has index one for $E$ or zero for $B$. Filter first by marked species with $B$ a subcomplex, then by $C(U)$ as before. Indeed fusion of the marked $E$ with an unmarked $B$ of index $i$ and power $p$ increases $C(U)$ by $p-1+(1+i)=p+i$ after returning the marked index to zero. All nonzero mark fusions preserving species strictly increase $C(U)$.

The initial pieces have $C(U)\ge-7+b_U$ by the bounds on the two powers. The lift in $A_1$ has $C(U)\ge0$. Projection preserves these inequalities since terms from the triangular reduction increase $C(U)$, and switching the mark from $E$ to $B$ decreases $b_U$. Thus work in this subcomplex of the reduced complex. The preserving boundary on the unmarked fields has five slots in the middle, total power $5-C(U)$ from zero to $12-b_U$, and total index $m'$ equal to $m-1$ or $m$ for a mark of type $E$ or $B$. It excludes $E_1(1)$ and retains the bounds on $P,R$. The [ranks](mixed-six-split.log) exhaust the middle dimension in every case.
$$
\begin{array}{c|c|c|c|c}
 b_U&m'&\text{maximum power sum}&\text{maximum }R&\text{tests}\\\hline
 0&23,24&12&2&26\\
 0&25,26,27,28&12&1&52\\
 1&22,23&11&2&24\\
 1&24,25,26,27&11&1&48
\end{array}
$$
For example $(b_U,m',5-C(U))=(1,23,9)$ gives $24505=7763+16742$. The finite filtrations prove that the lift is a boundary. Taking its exterior product proves the desired vanishing on $A_2$.

Run `sh mixed-six-split.sh | cmp - mixed-six-split.log` with a C++20 compiler.
