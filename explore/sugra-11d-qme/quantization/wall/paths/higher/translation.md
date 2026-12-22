# Translation on the determinantal resolution

For the [no-cycle term in the integrated comparison](cycles.md) we can remove the trace column of the four commuting mixed singletons **before** computing the open-path cohomology. This uses a translation operator containing an extra open path. The statement holds at effective gauge degree at most twenty-seven, including the scalar terms of determinant orders ten and eleven.

## A chain action

Work in the first linear strand of the [resolution of the orthogonal trace kernel](../README.md#the-open-paths). Let $q$ count gauge letters and $t$ be the resolution degree. Use the positive gauge splitting $d_g$ with sign $d_g A=A^2$ and the resolution differential $\delta$. Before the total sign, these two operators commute. The degree and differential are
$$
                  q-t,\qquad d_g+(-1)^q\delta .
$$
Write $S$ for the formal symmetric Gram matrix on the ordinary label space, and $A_I$ for the skew tensor of Taylor derivatives of the odd gauge field, where $I$ is a nonempty list of coordinate directions. Matrix products contract through $S$. Thus
$$
 d_g A_I=\sum_{\substack{J\sqcup K=I\\
                     \text{ordered nonempty subsets of positions}}}
                         A_J S A_K .
$$
The notation uses labelled positions, retaining all multiplicities. It can be implemented by taking the multilinear part in an ambient space larger than twice the total derivative weight. A fresh matrix supplies two fresh ordinary labels, with alternation on that pair.

The ordinary derivative $P_i$ appends the spatial direction $i$ to each jet in turn. It commutes with $\delta$. Its commutator with $d_g$ on one letter is
$$
                    [d_g,P_i] A_I=A_i S A_I+A_I S A_i .
$$
Order the new odd letter $A_i$ first. After this reordering the two terms are the ordinary infinitesimal action of $A_iS$ on the two free labels of $A_I$. Indeed the second term acquires a minus sign and $(A_iS)^{\mathsf T}=-SA_i$. On products, moving the fresh letter to the front cancels the preceding Leibniz sign. On every label pair contracted by a Gram entry the two actions cancel since $(A_iS)^{\mathsf T}S+S(A_iS)=0$. What remains is the action $\rho(A_iS)$ on the resolution generator.

Use the [common normalization of the two odd operators](../pair.md). Let $h_i$ apply $h_{A_i}$ on the free generator, placing the additional gauge letter first. It increases both $q$ and $t$ by one. In the convention where $\delta$ acts on the label space separately from the ordered gauge letters,
$$
 \delta h_i+h_i\delta=-\rho(A_iS),\qquad
 d_g h_i+h_i d_g=0 .
$$
The second equality uses $d_g A_i=0$. All actions are taken multilinearly, so that the fresh skew tensor in the two expressions has exactly the same orientation. Therefore
$$
          \widetilde P_i=P_i-(-1)^q h_i,\qquad
          [d_g+(-1)^q\delta,\widetilde P_i]=0 .
$$
The $\widetilde P_i$ commute. Two insertions reverse both the order of the odd letters and the order of the anticommuting label operations. The two cross commutators cancel by $A_{ij}=A_{ji}$. On augmentation to the kernel $K$ the insertion term is zero. Multiplying by a closed cycle intertwines this action with the diagonal action using ordinary translations on that cycle. For the insertion, the sign from placing the new letter in front of the cycle cancels the change in $(-1)^q$.

## Range of the comparison

The strand just used is a subcomplex of the full resolution. In its quotient every term has $q-t\ge33$, since the next generator of type $s=4$ requires at least $t+8s+1$ letters even before taking gauge cohomology. Thus augmentation from the first strand to $K$ is an isomorphism in cohomology through degree 32. No action of $\widetilde P_i$ on the higher strands is needed.

Resolve the no-cycle quotient by adjoining the exterior copy of the single cycles, with the [Koszul multiplication differential](../nine.md#including-all-products-of-traces). Each cycle in this copy has effective degree at least one. The first strand is free on the ordinary cycles, so this resolution augments to the quotient. It also maps to $G$ of the [two-copy comparison](cycles.md) by the first-strand augmentation on each term. Both maps commute with translations. Filtering by the number of exterior cycles gives the same isomorphism range for the map to $G$.

For integration we only need a surjection. Every class of $H(G)$ through degree 32 admits a lift to the first-strand resolution with exterior cycles, at the same weight. Regard that lift as a cocycle of translation exterior degree zero in the five-translation Koszul complex, where the differential lowers the exterior degree $p$. Its image for $G$ represents the desired class modulo translations since $H(G)$ is free over translations by [the projective calculation](cycles.md#a-resolution-with-two-copies-of-the-cycles). Augmenting to the first-strand no-cycle quotient still gives a quasi-isomorphism after the translation Koszul construction, by its finite $p$ filtration. Thus it suffices to kill the translated cohomology of the first-strand no-cycle quotient. This argument lifts representatives at $p=0$. It does not require an isomorphism in all degrees that occur at $p=5$.

## Removing one column

On this quotient use the filtration by $t+2p$. Splitting preserves it, the resolution differential and the insertion followed by exterior contraction lower it by one, and ordinary translation followed by exterior contraction lowers it by two. Take the splitting cohomology first. The [open cobar comparison](../README.md#the-open-paths) leaves exterior words with first derivatives only. At derivative weight $M$ including the translation exterior slots this gives
$$
                     q=M-p,\qquad q-t-p=M-(t+2p).
$$
Consequently the page differential lowering the filtration by one suffices. By the [cap and insertion formula](../pair.md#the-exterior-algebra-and-its-signs) it consists of the mixed joining and multiplication by the five trace entries $2s_i$ of the mixed singleton columns, contracted with the exterior slots. In the endpoint quotient the latter are ordinary multiplication. In particular a term with one new free pair is a new one-letter word. The factor common to all five insertions is nonzero. One may choose the usual total signs for these two operations by changing signs in each bidegree. The two parts commute before those signs since their commutator is zero on splitting cohomology, or directly by the two opposite orders for joining a trace singleton to a path.

Use the [endpoint exact sequences](../endpoint.md#taking-a-quotient-before-the-joining-map). Both operations preserve these sequences with the usual change of total sign on the skew raising. Write $e$ for the sum of path lengths minus the number of paths. At $\ell=17$ the cohomological index is $17+e-p$. To prove vanishing at $Q$ it suffices, successively for $\ell=17,18,\ldots$, to kill
$$
                 e-p=Q-\ell
$$
in the translated complex on $C_\ell$. The recursion is finite since the number of endpoints is bounded at fixed $M$. The passage to larger $\ell$ lowers the tested $e-p$ by one.

Rather than assume that trace multiplication is free after quotienting by the three symmetric lowerings, resolve those lowerings first. Call their three-dimensional space $Z=\operatorname{Sym}^2 U^*$, for the two-dimensional even colour space $U$. Adjoin commuting variables $z$ in $Z$ of resolution degree $k$, with differential sending each variable to the corresponding lowering $L$ acting on the coefficient. In a basis this operator is $L_\alpha\partial/\partial z_\alpha$ with the action paired with the dual derivative. The lowerings anticommute, and the [two odd operators](../pair.md) preserve this resolution with the total signs. At $z$-degree $k$ select the diagonal determinant character $\ell$ on the whole tensor. The coefficient before $z$ therefore has endpoint excess $\ell+k$.

Here is exactness in positive $k$. Decompose the signed endpoint tensor powers by their permutation summands. A colour diagram $\nu$ contributing to the character has $\nu_2\ge\ell$. In fact the even part is a subdiagram of $\nu$ and the odd part and $z$ factors are polynomial in $U^*$. Pairing to $(\det U)^\ell$ requires both rows of the even part to have length at least $\ell$. Thus the diagram contains the two-by-two square. In each such Schur module the simultaneous highest space for the four odd raisings generates under the four lowerings, by the [matrix-unit argument](../determinant.md#the-two-colour-spaces). The module is free over their exterior algebra. To see the dimension, the hook Schur character on two even variables $x_i$ and two odd variables $y_j$ is
$$
 s_{(\nu_1-2,\nu_2-2)}(x)\,
 s_{(\nu_3,\nu_4,\ldots)^\top}(y)
          \prod_{\substack{1\le i,j\le2\\\text{colour labels}}}(x_i+y_j).
$$
Indeed setting an even variable equal to the negative of an odd one cancels those variables in the complete symmetric generating series. The diagram then lies outside the remaining one-by-one hook, giving zero. The four linear factors divide the character. Its even degree ranges from $\nu_1+\nu_2-4$ to $\nu_1+\nu_2$ since there can be at most two odd entries in each of the first two rows. The remaining factor is therefore homogeneous in even degree and is fixed by the top even filling. Setting all variables to one gives sixteen times the dimension of the highest space. This proves freeness, in particular over the three symmetric lowerings. The polynomial resolution is now the ordinary de Rham contraction on those three exterior generators. Character selection is exact. This proof includes large exterior degrees.

At this stage take the translation differential first, before either the joining or the lowering differential. The singleton coordinates $2s_i$ are independent polynomial variables on the underlying path algebra. Multiplication on $C_\ell$ was lifted to actual multiplication and the diagonal character can be taken after Koszul homology. Only $p=0$ survives, with all five $s_i$ set to zero. Equivalently the projection to this quotient, zero at $p>0$, is a quasi-isomorphism by the finite filtration. All resolutions used here are finite in the prescribed weight and character. In particular $k$ is bounded by the excess of the endpoints before adjoining $z$.

We obtain a calculation on three traceless mixed columns with the full joining and lowering differential at $s=0$. The test is now $e-k=Q-\ell$. Even after eliminating the trace column one must retain the terms of positive $z$ degree. The [integrated scalar calculation](integrated.md) uses them as the last block of a skew eight-by-eight tensor.
