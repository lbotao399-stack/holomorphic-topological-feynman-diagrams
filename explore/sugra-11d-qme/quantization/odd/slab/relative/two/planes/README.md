# Exactness on the common three-plane at relative degree two

Restrict the [degree-two symbols](../) to vector polarizations in $W=\ker k\cap\ker u$. Here $k,u$ are the two covectors of the common decomposable form and the vector momenta are unrestricted. Let $b_h$ be the strict bracket out of $h$ vector slots. The restriction is a complex since each bracket polarization is a linear combination of its two input polarizations. At eight slots,
$$
 \begin{aligned}
 \dim &=155542,\\
 \operatorname{rank} b_7 &\ge 6407+19328+6431=32166,\\
 \operatorname{rank} b_8 &\ge 13127+61945+48259+45=123376,\\
 155542-32166-123376&=0.
 \end{aligned}
$$
The dimension is the [independent character calculation](../threechar.md). Since $b_8 b_7=0$, the ranks are exact. In particular all closed eight-slot restrictions are boundaries. The [sixteen determinant columns](../#outgoing-bracket) are included in this calculation of the cohomology and give no additional rank credit.

For a closed full degree-two symbol, solve the restricted equation on the rational image of $b_7$ by independent columns. Each column comes from an unrestricted polynomial, so lift the resulting primitive by the same combination. Subtract its full bracket. The remainder vanishes on every $W$ as above and retains all terms involving polarizations outside $W$. No division by a momentum minor occurs in this lift. In the [two-form formula](../../four/lift.md) the denominator is $3\cdot2=6$ and the transport correction (3) is zero. This operation applies to the physical leading coefficient once it has been reduced to relative degree at most two.

## Trial polynomials and their order

Use the basis in the [three-plane test](../#detection-on-a-three-plane) with $k=e^4,u=e^5$. Write $D_j$ for the determinant of $j$ momentum rows restricted to the first $j$ coordinate columns. In a profile of excesses $a_i$ the momentum at slot $i$ occurs $a_i+1$ times. The sum of the excesses is sixteen. Alternate the slots of equal excess, with a fixed sign on restoring their order.

The [trial columns](basis.hpp) use the following contractions.

* Use two $D_5$ and two $D_3$. Each fixed $D_3$ is the contraction of three momentum covectors with the three-vector dual to $k\wedge u$ by the volume. Equivalently append $k,u$ to the three rows. Together these four determinants have the required determinant power four.
* Choose $p=0,1,2$ disjoint triples of vector slots. For each triple contract their exterior product with three further momentum covectors. On $W$ this gives $D_3$ times the determinant of the three vector columns in $W$. On the full space use the determinant of all nine evaluations of the three momentum rows on the three vectors.
* Pair each remaining vector with one momentum. Take the specified excess in each slot before the alternation.

Call a polarization with nonzero third component a mark. The sector labelled $10p$ requires at least $p$ marks. A test with exactly $p$ marks uses one per triple. Store the two smaller excesses in each triple as the horizontal entries and the largest as the marked entry. In a nonzero evaluation the actual marked excess in the triple is no larger. Equality of the total marked excess requires equality for each triple and fixes the entire sorted list of marked excesses. A bracket with a horizontal vector can only decrease the marked excess from the fused source to the test. A bracket of two marks loses a mark on fusion.

Thus one may introduce columns in order of increasing $p$, then decreasing total marked excess. At equal total only matching lists interact. Within a list [the calculation](stream.hpp) may delay a column until its first possible fusion. The [schedule](branch.table) gives trial sizes and sample allocations. It asserts no dimension for an individual list. In particular the code samples extra columns on three lists at $p=2$.

## Bracket evaluations

For a momentum $l$ choose horizontal polarization $(-l_2,l_1,0,0,0)$. Use samples with $(l_1,l_2)\ne(0,0)$. At a mark set the third component to one, and solve transversality by changing one horizontal component. For slots $i<j$, numbered from zero, take the sign $(-1)^{i+j}$, put the fused slot first and then restore the profile order with its sign. The fused momentum and polarization are
$$
 z l_i+l_j,\qquad l_j(X_i)X_j-zl_i(X_j)X_i.
$$
Extract the coefficient of $z^{a_i+1}$ by averaging with $z^{-a_i-1}$ on a subgroup of the units modulo seventeen. Choose its order to be the smallest power of two greater than both $a_i+1$ and $a_j+1$. This is at most sixteen. The degree bound $a_i+a_j+2$ excludes any second exponent in that residue class.

On the [first possible tests](maps.hpp), two horizontal inputs give $D_2(l_i,l_j)$ times the horizontal vector at the fused momentum. With one mark the same factor multiplies its third component. In a vector triple only the two horizontal entries and the third component of the mark remain. Sum over the assignments of momenta with the original excesses inside the triple. Their internal permutation signs cancel between the vector determinant and alternation. Keep the sign for the assignment of the vector roles, ordering the two horizontal entries by position.

On [later tests](crossing.hpp), keep the full bracket polarization. With one source triple choose each possible marked entry in turn in the expansion along its third row. The other mark, if present, can enter a usual pairing or the horizontal part of the determinant. In the latter case, with this vector $X$ first and the horizontal vector at $l$ second, the two by two minor is $X^1l_1+X^2l_2$. This also covers fusion of the two marked inputs. At zero source triples all marks enter usual pairings. The [last tests](generic.hpp) use all permutations preserving the excesses, the full three-vector determinants and transverse polarizations with three marks. The [direct expansion](literal.hpp) uses all sixteen units for extraction. The [crossing tests](trial.log) agree in 424 comparisons, including 378 nonzero values. The [full evaluations](gencheck.log) agree in 232 comparisons, including 175 nonzero values.

## Joint ranks

For old probes on old columns write $M$ for the matrix of bracket values. Retain any rows $K$ with $MK^{\mathsf T}=0$. If the new columns vanish on the old probes, then
$$
 \operatorname{rank}
 \begin{pmatrix}M&0\\ B&C\end{pmatrix}
 \ \ge\ \operatorname{rank}M+\operatorname{rank}(BK^{\mathsf T}\mid C).
$$
A kernel row $(P,R)$ in the last test gives $(PK,R)$ for the next one. [Keeping only some rows](chain.hpp) is sufficient. The [incoming](incoming.log) and [outgoing](outgoing.log) calculations use independent tests. Incoming ranks guide how many outgoing kernel rows to retain. This changes no entries of the differential. The cumulative gains of the final three-mark probes on the retained outgoing kernel are $24,39,39,44,44,44,45$. Only the last value enters the total.

Determinant products and their coefficient use at most thirteen logarithms bounded by fifteen. The sum is below the zero sentinel $255$. Each batch sums at most $4095\cdot16$ before reduction. The [matrix elimination](null.hpp) bounds inner lengths by $60000$, and [products of earlier kernel rows](product.hpp) use blocks of length $4096$. In both cases $60000\cdot16^2<2^{24}$ gives exact integer products and sums in binary32. The bracket tests are reductions of rational evaluations with denominators prime to seventeen. Indeed lift the momentum components and the free polarization components as integers, solving the last transverse condition with a horizontal unit. Thus every tested rank lifts by a minor of the original polynomial evaluation matrix. No characteristic-zero kernel vector is inferred from a modular one.

Run `python3 -IB replay.py` with C++20 and Accelerate or CBLAS. The [replay](replay.py) builds in a temporary directory. Use `--check` for both literal comparisons and transcript arithmetic, `--incoming` or `--outgoing` for a single rank calculation. The default rebuilds both matrices.
