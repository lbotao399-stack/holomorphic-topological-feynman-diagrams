# A one-flavour quantum lift at the rank-two threshold

In the [gauged quantum meson complex](../README.md), the rank-two threshold $\mathcal O_0$ has a one-flavour cycle to every order. The proof constructs it from a small corrected primitive, two marked products and the common-root homotopy. A [second calculation](prescribed.md) adjusts the resulting cycle to any prescribed centered physical completion, including the four archived coefficients.

Together with the [classical charge-sector ranks](../../threshold/README.md#cohomology-and-surjectivity-in-the-charge-sector), the construction gives **1,757 independent quantum lifts with leading charges $(4,4,4;0,0)$ at every auxiliary flavour number $k\ge1$**. Here independence means independence of cohomology classes including after taking the Berezin image. There is no assertion of injectivity for the one-flavour complex at this level.

The [full rank-two result](levels.md) extends this lift to **every physical quantum cocycle through level 24**. At level 24 there are 35,076 classes for traceless matrices and 1,814,578 for full matrices. The [five threshold charges](family.md) contribute 1,333 and 75,531 respectively. The proof uses [all-jet quadratic generators](quadratic.md) and classical special linear actions. An [independent Pauli tensor calculation](../../../../../notes/reviews/2026-12-13-one-flavour.md) checks the primitive, ranks and dimensions.

## The part of the marked product needed here

Write $Q$ for the absolute boundary differential, $q$ for its part independent of the bare ghost and its derivative, $D=q+\Delta+J_A F^A$ for the relative differential and $\star$ for the marked product in the same normalization. We use the [one-insertion identity](../../../../../sources/LLC_main.tex#L2744), the [marked Leibniz rule](../../../../../sources/LLC_main.tex#L2849) and the [common-root homotopy](../../../../../sources/LLC_main.tex#L2979). The inserted operators below can have free color indices before contraction. These identities apply before imposing physical trace relations, by the same polarization and polynomial-in-rank argument as for [the differential](../README.md#descent-before-imposing-physical-trace-identities). The marked edges use their own decoupled auxiliary fields, distinct from the meson endpoints.

First restrict to letters of the Taylor superfield $C$ that do not contain the top odd-coordinate monomial $\theta^1\theta^2\theta^3$, even after taking holomorphic jets. The undifferentiated ghost $c$ is excluded. The surviving coefficients are the three scalar letters, three two-index letters, their jets and positive ghost jets. On this space $F^A$ vanishes since its remaining spokes require top-index letters. Both $q$ and the following marked operations preserve this restriction.

* Each graph component on the cubic interaction vertices, ignoring the insertions, is a tree or gives zero. The product of the odd-coordinate deltas along a cycle is zero. Each cubic vertex has valence at least two in the full graph by the Laman inequality. A tree of $r$ such vertices thus has at least $2r-2(r-1)=2$ spokes to the insertions. Its internal odd deltas leave one common odd triple. Each input spoke supplies at least one odd coordinate, so every new surviving field at these vertices has at most one odd coordinate. A direct physical contraction between insertions creates no new field.
* The only cubic vertices with a surviving field have valence two. If its surviving momentum is zero, the two adjacent currents agree up to their orientation. Both currents and all the other currents depend on these two resistances only through their sum. The differential of the current map then loses a direction on the projective simplex and its top exterior form vanishes. Polynomial insertions from derivatives on contracted lines do not restore this form. Thus the momentum polynomial vanishes at zero for this vertex, and its surviving field always carries a derivative. This argument also excludes production of a bare ghost when the inputs include top-index letters. The quadratic classical differential has the stated closure directly after omitting $c$.
* A spoke consuming a bare ghost already uses the entire odd volume. In the restricted space another input on the same tree is impossible, and a direct contraction would require a top-index letter.

Let $A$ be an invariant trace operator without endpoints and $B$ a joint-invariant meson cochain, both in the restriction. Place $B$ at the grounded root. Apply the absolute Leibniz rule coefficientwise, keeping the meson endpoints as spectators. On $B$ the extra term of the absolute differential is $c^AL_A B$ where $L_A$ acts only on the physical letters. In the product with $A$ the bare ghost cannot be contracted by the preceding count. Nor does it acquire a derivative as an untouched spectator at the grounded root, where there is no displacement. Hence this extra term contributes nothing to the coefficient independent of $c$. The endpoint differential passes through the left insertion with its graded sign, so
$$
 D(A\star B)=(qA)\star B+(-1)^{|A|}A\star DB.
$$
Multiplication by a removed empty meson and its empty action also commute in the graded sense through this operation, because neither acts on the physical letters. It descends to the actual relative quotient.

On closed free traces $A,D',B$ in this restriction, the common-root identity reads
$$
 A\star(D'\star B)-(-1)^{|A||D'|}D'\star(A\star B)
 = q\,H(A,D';B).
$$
Here $H$ includes the sign $(-1)^{|D'|}$ of the cited two-mark formula. It starts at order $\hbar$ and obeys the preceding field restrictions. A strict unit allows $B=1$. We will only swap adjacent **odd** left factors. Every such swap with its sign is therefore the differential of an explicit marked expression, and left multiplication by the preceding factors transports this identity by Leibniz.

## Correcting the three-fermion primitive

Use the [threshold conventions](../../threshold/README.md#the-three-fermion-calculation). In increasing index order the scalar letters are $X_1,X_2,X_3$. The two-index letters $\beta_1,\beta_2,\beta_3$ are the coefficients at $23,31,12$ respectively, so the $13$ coefficient has a minus sign in $\beta_2$. Set
$$
 G_{ij}=\operatorname{tr}(\beta_i X_j)
      -\tfrac12\operatorname{tr}(\beta_i)\operatorname{tr}(X_j).
$$
For cyclic triples $(i,j,k)$ of $(1,2,3)$ write
$$
 A_i=G_{ii}-G_{jj},\qquad B_i=G_{ki},\qquad E_i=G_{ik}.
$$
These are quantum closed as free trace expressions. At tree level this follows by cyclicity. The one-loop fan can pair a scalar and a two-index letter only if their indices are complementary, so the only possible terms on the nine $G$'s are equal diagonal terms. The centered subtractions contribute zero by a central commutator. Higher fans require more inputs.

Write $m=\bar\psi\psi$ for the empty meson of the single flavour, and $C_0,\ldots,C_3$ for the four columns of the [original small primitive](../../threshold/primitive.json), with index counting antifields. The target for the first cyclic triple now is
$$
 R=-2(E_1\star A_1+B_2\star B_3).
$$
It has only orders zero and one. Indeed the total odd-coordinate charges are $(1,2,3)$, and every order $n$ of the marked product lowers all three charges by $n$. This follows by counting $n$ cubic vertices contributing one of each coordinate and $2n$ physical contractions consuming one of each.

For $\partial_1,\partial_2$ the first jets in the two holomorphic directions, define
$$
 T_1=2\operatorname{tr}\big(
    \partial_1X_3\,\partial_2\beta_1-\partial_2X_3\,\partial_1\beta_1
 \big).
$$
The explicit free-trace result for the coefficient of $\hbar$ is
$$
 [\hbar]R=Q_0 T_1,\qquad
 q_1\operatorname{tr}(\beta_2\beta_1^2)=0 .
$$
Here $q_1$ is the first positive fan in the normalization with rational weights $(-2)^{n-1}$. In the second equality the two equal-index spokes vanish, and a mixed pair is symmetric in the two color indices against the antisymmetric color tensor of the cubic.

For clarity, the first equality uses the [one-loop triangle](../../../../../sources/LLC_main.tex#L3078). For two derivative-free quadratic inputs, remove a letter from each in all four ways. In its original position replace the removed letter at ordered subset $S$ by the complementary odd monomial times
$$
 \epsilon(S,S^c)(-1)^{(1+|S|)(3-|S|)},
$$
where $\epsilon$ sorts the two concatenated subsets. Insert one output superfield to the left with color given by the trace of the commutator of the two trace-dual spoke generators against the output. Differentiate this output and the remaining letter of the first input with the ordered pairs of derivatives $(1,2),(2,1)$ and signs $-,+$, then take the coefficient of the ordered odd volume. These signs include the triangle area $1/2$ and the rescaling fixing $q_1$. For example, the sign is detected by $Q_0[\hbar]\,(G_{12}\star G_{21})=-q_1(G_{12}G_{21})$ with 72 nonzero traceless matrix monomials. The centered subtractions do not change the triangle, since the derivative at either single-letter trace gives a central generator.

The [free calculation](solve.py) matches all 14 cyclic coefficients of $Q_0T_1$. The [independent component calculation](primitive.py) gives 42 matrix-entry monomials at rank two and checks all 36 ordered off-diagonal pairs, including 24 with a nonzero one-loop variation. Independently, at the shifted charges $(0,1,2;1,1)$ the traceless cochain dimensions at lengths $2,3,4$ are $4,9,15$ with outgoing ranks $3,6,3$. The only potential physical obstruction here is at length three, and $9-3-6=0$.

### Original relative equations

The corrected primitive in the free meson complex is
$$
 \mathcal C=\sum_{a=0}^3 C_a+\hbar\bigl(m^2 T_1+K_2+K_3\bigr).
$$
The two terms $K_2,K_3$ in the [certificate](primitive.json) have respectively 42 and 138 nonzero rational terms. With $D_r$ the action of the empty two-antifield meson and $U$ the 217-term preimage in the same file, their equations are
$$
 \Delta K_2=-q_1 C_1,\qquad
 Q_0 K_2+\Delta K_3+D_rU=-q_1 C_2,\qquad Q_0K_3=0 .
$$
The replay uses complete polynomials before taking the last relative relation.

| Antifield count in the equation | Classical physical variation of the correction | First fan on the old column | Auxiliary differential of next correction | Empty action | Residual after subtracting the target |
|---:|---:|---:|---:|---:|---:|
| 0 | 14 | 0 | 0 | 0 | 0 |
| 1 | 0 | 206 | 206 | 0 | 0 |
| 2 | 60 | 347 | 505 | 427 | 0 |
| 3 | 0 | 0 | 0 | 0 | 0 |

For each ordered pair of spokes the script inserts the two output letters by the matrix-unit completeness identity. If the spoke generators in the trace-dual basis are $a,b$ and the outputs are $U',V'$, the four color words come from $\operatorname{tr}([b,[a,U']]V')$. Each commutator retains its signs. Splicing a spoke into its dual interchanges the two successors in the directed color lines, with a factor of two for each empty closed color line. Sorting the actual odd tokens, including odd endpoints, supplies the remaining sign. Empty antifield mesons are dropped. The zero-input-jet fan moment is $1/2$ before summing the two assignments and the two derivative orders. The code also compares the free and component operators on all 25 quadratic cyclic words and the 36 products used above.

All corrections have shifted charge $(0,1,2;1,1)$ and no top-index letter. Hence there are no higher terms in the equation. Together with the original order-zero certificate this proves
$$
 D\mathcal C=m^2R.
$$
Cyclic rotation in the three odd directions gives $\mathcal C_i$ and $R_i$ with $\mathcal C_1=\mathcal C$ and $R_1=R$ in this cyclic notation.

## Closing the complete operator

The first part of the cycle is the right-associated expression
$$
 Z=\sum_{(i,j,k)\ {\rm cyclic}} A_i\star(B_i\star\mathcal C_i).
$$
Its differential is $-2m^2$ times
$$
 \sum_{(i,j,k)\ {\rm cyclic}}
 \left[
 A_i\star(B_i\star(E_i\star A_i))+
 A_i\star(B_i\star(B_j\star B_k))
 \right].
$$
This last sum is $qK$ for a finite expression $K$ given by the following swap prescription. Regard the rightmost factor as acting on the unit. For each word of the first type move the first $A_i$ to the right through $B_i$ and $E_i$. The resulting word ends with two identical $A_i$'s. Let $H_1,H_2$ be the homotopies for those two swaps, and $H_3$ the homotopy interchanging the equal pair. For a swap at position $s$ counted from one, insert $H$ on that pair and its suffix, apply the preceding left factors, and multiply by $(-1)^{s-1}$ for the Leibniz sign. If the original word and its two successors are $W_0,W_1,W_2$, then
$$
 q H_1=W_0+W_1,\qquad q H_2=W_1+W_2,\qquad q H_3=2W_2.
$$
Use $H_1-H_2+H_3/2$ for this word. Its differential is exactly $W_0$.

For the second type, reorder the last three factors into $B_1,B_2,B_3$. Each nonidentity cyclic ordering takes two adjacent swaps. The final three words sum to zero by $A_1+A_2+A_3=0$. Use the first swap homotopy minus the second for each of the two nonidentity cyclic orderings. Thus $K$ uses thirteen adjacent-swap homotopies and has zero order-zero term. The completed meson cycle is
$$
 \boxed{Z+2m^2K}.
$$
All terms are in the field restriction above. The differential of $m^2K$ is $m^2 qK$. This verifies closure in the original relative quotient. An order-$n$ common-root homotopy has $n-1$ cubic vertices and $2n-1$ physical contractions. It too lowers every odd-coordinate count by $n$. Since the leading counts are $(4,4,4)$ the whole formula terminates at order four.

At order zero this is exactly the [8,610-term classical lift](../../threshold/README.md#closure-berezin-image-and-flavour-number). The Berezin image has leading term $-2!\,\mathcal O_0/16$. A positive fan cannot hit this leading term since it would require negative input jet degrees. Non-exactness follows from the classical boundary calculation. Stabilizing by the [relative chain map](../README.md#descent-before-imposing-physical-trace-identities) gives the factor $-(2!)^k/16$ at every $k\ge1$. The common-root argument supplies a formula for the cycle. If only rational coefficients are desired, the same lifting equations with this rational leading term are finite linear equations over $\mathbb Q$ by the Taylor moments, so solvability over the complex numbers also gives a rational choice.

## The other 1,756 classes

For the original derivative-free charge sector the [boundary calculation](../../threshold/boundary.py) spans all but the single threshold dimension by products of the 17 closed quadratic trace combinations and central letters. The free fan replay detects nonzero individual variations on 13 quadratic words and zero variations on all 17 cycles. A higher fan has too many spokes to act on a quadratic, and central letters have zero differential. Centering a quadratic only adds central products. Hence all the indicated products have free quantum cocycles by taking iterated marked products. They may involve the top-index letter. The degree-two vertex argument still excludes a bare ghost output.

For any such free trace cocycle $V$, the one-flavour chain $m^2V$ is closed in the relative quotient. The possible extra term $m^2J_A F^A V$ is the empty action on $m^2(\bar\psi t_A\psi)F^A V$ modulo the removed empty products, by the same calculation as stabilization. This is why arbitrary top-index terms in these products are allowed. The 1,756 independent leading images and the threshold image stay independent by their derivative-free component. This concerns lifts of the classical charge sector, with no count asserted for quantum classes supported entirely in other jet sectors.

## Reproduction

Run `python -B solve.py` here to check the original columns, the free triangles and fans, the independent component calculation and every coefficient of the corrected primitive. Use `python -B solve.py --write` to reconstruct its certificate by rational elimination in each letter multiset. The encoding uses the Taylor labels of [the existing alphabet](../../../../../code/holography/bg_words.py), types $0,1,2,3,4$ in trace, ordinary meson, right antifield, left antifield and double antifield order. The independent component check also runs directly with `python -B primitive.py`.
