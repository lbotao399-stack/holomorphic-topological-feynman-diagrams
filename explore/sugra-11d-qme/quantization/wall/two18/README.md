# Eighteen gauge letters and two vector slots

At determinant order eight let $d_X$ denote transport by divergence-free vector fields on integrated positive jets, with $40+h$ derivatives in vector degree $h$. For the colour evaluation $e$ from the [smaller model](../minimal/README.md) into actual adjoint $E_8$ tensors,
$$
 H^2(\ker e_{18},d_X)=H^2(\operatorname{coker}e_{18},d_X)=0.
$$
Indeed evaluation is an isomorphism on all 82 ordinary colour types allowed by the [two-vector bound](../two8.md) with seventeen residual scalars. Equivariant splitting on ordinary letters commutes with jet substitution, integration and transport. This supplies the eighteen-letter cokernel step in the [lifting argument](../minimal/README.md#relation-quotients-and-remaining-tests). The degree-three kernel has a different support.

The [counts](bounds.py) give 639354 copies in both source and target. The [earlier comparisons](../minimal/README.md) leave 48 positive blocks with 608184 copies. On these types none of the extra generators or relation substitutions enters. Write $L$ for the free Lie algebra, $M_\lambda=(S_\lambda L)_L$ for diagonal adjoint coinvariants and $C_r=M_{(r)}$. The [action bounds](../action/README.md) and the [cyclic cut](../../../../type-i/exceptional/three.md) give the source counts. It suffices to prove injectivity.

## Initial slots and the orthogonal relations

Evaluate a putative relation on commuting Cartan inputs. Lie brackets vanish, leaving only products of eighteen initial slots. The [Cartan test](init.py) gives 51 independent columns on 19 types, their full multiplicity. The [records](first.txt) use the [earlier families](../old18/README.md#first-restrictions) at zero $H$ entries. In particular $66$ uses the two sixth powers with the squared tensor Casimir and $77$ contracts the marked entries of two octics. Their unprojected polarizations are available by the comparison through fourteen letters. Permute the consecutive Young-column positions as indicated, alternating the row labels within each column. Fill the two symmetric rows and then consecutive metric pairs. This forces all coefficients with eighteen initial slots to vanish.

Use the [orthogonal kernel argument](../old18/README.md#removing-the-orthogonal-kernel) on the remainder. Restrict to rotations in sixteen dimensions, average over reflection and expand in formal skew traces. For the pair of octics without metrics lift the coefficient to
$$
 D=(\operatorname{Sym}^2(\operatorname{Sym}^8L))_L,\qquad
 P=\ker(D\longrightarrow\operatorname{Sym}^2 C_8).
$$
The formal relation has total cyclic degree at most sixteen and lies in the [orthogonal trace kernel](../kernel/README.md#the-comparison-complex) $K$. Its 38 copies split as 21 from $P$, 13 from the seventeen-letter odd-row relations and four detected on doubled rotations at cyclic degree eighteen. The **top** rows in the [spin tests](spin.txt) detect those four. Each annihilates all terms of cyclic degree at most sixteen. Remove the component from $P$ by changing the lift in $D$.

The odd-row descendants have neither signature $(8,8)$ nor $(10,6)$ since a first bracket on two symmetric blocks has third row at most one. The mixed tetrahedron $M_{(8,4,4)}$ cannot enter either signature by the number of rows. Every other degree-sixteen source has an external metric. Test $D$ first on [these two signatures](../h1/README.md#the-formal-cyclic-projections).

### A third signature for the two octics

For $(9,7,1,1)$ the cumulative ranks on $(8,8)$ and $(10,6)$ are two and three, with four required. Here $K=P$ and the tetrahedron is absent. Use $(6,6,4)$, which also has no metric block. In the [Cartan expansion](../sixteen/README.md#products-and-two-row-projections) the even factors cannot create this signature since no subset of the block lengths sums to eight. The Pfaffian square gives $20160^2 e_8(x_1y_1,\ldots,x_8y_8)$, where $e_8$ is the elementary symmetric polynomial and $x_i,y_i$ are the two Cartan coordinates on the same rotation axis. The coefficient of the product of power sums $p_3^2p_2$ is
$$
 \frac{(-1)^{8-3}}{3^2\,2!\,2}=-\frac1{36}.
$$
A power sum $p_j$ is half the vector trace on $j$ entries from each row. Hence the coefficient of the product of the corresponding three averaged symmetric traces is $-20160^2/288$. Polarize separately before substituting Lie words. In each row choose two first labels for the four-block and split the remaining six slots three and three. Restrict the four-block to four first labels. The [test](diag.cpp) on the [fixed columns](diag.txt) gives rank four. In all, the projections separate all 72 copies of $D$ on 26 types. Thus the adjusted lift vanishes.

The remaining orthogonal terms and the mixed tetrahedron separate on $(8,4,4)$ by the **joint** rows of the [spin calculation](spin.cpp). As in the [original spin tests](../old18/README.md#the-spin-tests), these rows attain the full combined ranks on $K$ and the tetrahedron, using also degree eighteen and the two signatures already eliminated. Those additional signatures vanish on both remaining spaces. For five labels, project ordinary labels four and five to zero in the three-coordinate tetrahedron after the bracket merges. The skew labels formed in the merges retain their own coordinates. In this way the same tests cover the six tetrahedron copies and the thirteen remaining odd-row copies. The formal relation is now zero.

## Lower cyclic degrees

Use the [descending projections](../h1/README.md#the-formal-cyclic-projections) with each external metric retained. The [grid tests](grid.cpp) cover all subshapes obtained by deleting at least two boxes for the high factors with metrics. On these internal types only signatures without a metric are required. Multiplying by the separate symmetric algebra of metric blocks preserves injectivity.

| Source | Internal types | Internal copies | Types at eighteen | Copies at eighteen |
|---|---:|---:|---:|---:|
| $M_{(10,4)}$ | 35 | 51 | 48 | 1118 |
| $M_{(6,6)}$ | 85 | 420 | 47 | 3861 |

The single fourteenth trace separates first at degree fourteen. Take $M_{(10,4)}$ on $(10,4)$ and $(8,6)$, supplementing them when needed by the [second derivative of the conjugation identity](../h119/README.md#the-lower-projection-of-the-octic-gradient-pairing) on $(10,2)$. The last projection is needed only without external metrics. For instance it detects the single copy on $(11,1^7)$. Before this lower test remove the single twelfth trace. The multiplicities of $(10,4)$ in $C_{12}$ at fourteen and $(6,6)$ in $C_{10}$ at twelve are both zero. Hence the twelfth trace and the lower projection separate as in that calculation. The additional factor $M_{(5,5,5)}$ does not interfere. On fifteen initial inputs the degree-fourteen signatures have one bracket and the degree-twelve signatures have three excess letters. An eight-block in the former or a ten-block in the latter has at least seven symmetric singleton slots, exceeding five columns. No external metric product of this factor or of the mixed tetrahedron occurs on the tested types.

For the four copies of $M_{(5,5,5)}$ take $(6,4,4)$ by the [distinguished alternating triple](../seventeen/README.md#two-brackets-on-555). The [columns](three.txt) are three rows of five Lie words with three excess letters. Put four first and four second labels on the two four-blocks. Evaluate the six-block on the remaining ten letters by a cyclic functional on associative words. The [test](three.cpp) gives ranks $1,1,2$ on $(8,8,2),(8,7,2,1),(7,7,2,1,1)$.

Finally the two sixes and the [three fours](../../../../type-i/exceptional/fifth.md#the-three-projections-of-the-two-row-tensor) detect $M_{(6,6)}$ at degree twelve. On $(8,6,2,1,1)$, for example, the two sixes give 472, the three fours increase this to 495 and the one-bracket functional on one four-block completes the rank 498. The remaining single high traces and pure metric products separate by their nonzero highest signatures.

## Replay

Run `bash replay.sh | cmp - replay.log` with Python 3, NumPy and C++17. All pivots are computed modulo 1009 and give characteristic-zero lower bounds. The [receipt](replay.log) gives cumulative ranks. The [grid rows](grid.txt) use the [ordinary column format](../cyclic19/README.md#columns-and-functionals) with seven additional integers between multiplicity and columns.

* The first two integers are the letter masks for the primary pair of blocks. Bit $i-1$ enables label $i$. Disabled labels act by zero. The two blocks use independent four-by-four matrix assignments over a Cartesian grid of side the least integer whose square is at least the multiplicity plus six.
* The next two integers give the sizes of the supplementary tests, with zero omitting that test. For fourteen slots use a square grid on $(8,6)$ and then the stated number of rows on $(10,2)$, printed as 1002. For twelve slots use square grids on $(4,4,4)$, first with a third matrix assignment and then with a one-bracket functional on the third block, printed as 444 and 4441.
* The final three integers give the additional masks in third, first, second block order. For $(8,6)$ only the last two matter. The one-bracket test uses unrestricted first and second blocks. Its last block takes $[i,j],k,1,1$ to the sign of the permutation $(i,j,k)$ of $1,2,3$, summing over all choices of the marked singleton $k$. Other triples give zero. It kills the diagonal action on four singleton slots by cancellation on exchanging the acted slot and the marked singleton.

For $(8,6)$ move two entries from the ten-row to the four-row. Moving a member of a skew pair puts both in the same symmetric block and cancels. For the three fours distribute the six skew pairs with two between each pair of blocks. A cyclic trace sums over all orders with the last entry fixed. The omitted factor is common to each signature.
