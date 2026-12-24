# Cross-source Jacobi compression of q19 shift generators

This is an exact rational induction between neighboring lower sources, in addition to within-source leaf/stabilizer compression. It does not assert that the remaining generators are independent or that the q19 positive sector closes.

Use the gap-variable tree polynomial \(\Psi=\det L_{\rm red}\) of the complete graph. The lower source \(c\) contributes the projected rows of monomial multiples of \(\Psi\) and of \(G_e=y_e\partial_e\Psi\). Here \(G_e\) is the included-tree row, equal to the ordinary \(U\) minus the old cotree-marked row \(M_e\). These generators span the old row space since \(\sum_e G_e=4U\), equivalently \(\sum_e M_e=6U\). Keep included-tree rows directly by accumulating indexed trees containing the edge, so replacing a generator by \(G_e\) need not materialize two rows.

Fix a root \(r\), and for nonroot \(i\) write \(D_i=\partial_{y_{ri}}\Psi\); for internal edges \(i,j\) write \(D_{ij}=\partial_{y_{ij}}\Psi\). The reduced-Laplacian adjugate satisfies \(A_{ii}=D_i\) and \(2A_{ij}=D_i+D_j-D_{ij}\). Since \((L_{\rm red}A)_{ii}=\Psi\), the following identity holds coefficientwise:
\[
2\Psi =
2G_{ri}+\sum_{j\ne i,r}
 \left(G_{ij}+
       \frac{y_{ij}}{y_{ri}}G_{ri}-
       \frac{y_{ij}}{y_{rj}}G_{rj}\right).
\]
The two displayed quotients of variables leave polynomials, because \(G_{ri}\) and \(G_{rj}\) already include the corresponding spokes. The replay checks all twenty root/vertex cases directly against the indexed tree monomial counters.

## Safe lower-source substitution and exact acyclic orientation

For a valid lower gap source \(c\), choose \(r\) attaining the minimum gap-star sum (first in vertex order on ties). Multiply the identity by \(y^c\). For a nonroot vertex \(i\), call the identity safe if the six translated lower sources \(c+e_{ij}-e_{ri}\), \(c+e_{ij}-e_{rj}\) for \(j\ne i,r\) are all strictly admissible at the lower pole. In the original lower Schwinger indices this translation subtracts one from the internal edge and adds one to the indicated spoke. This admissibility test is necessary: do not import a divergent or zero-power lower source merely because the polynomial identity exists.

Every translated source decreases the chosen root-star sum by one, thus strictly decreases the minimum gap-star sum even after canonical permutation. Consequently translated rows are already available in ascending minimum-star order. If a translated legal lower source has a negative conformal deficit, its projection onto the positive upper columns is zero, by the exact tree support criterion; no input from its individual value is required. All identities commute with upper canonical merging and projection.

Suppose the safe set \(S\) of root indices has size \(k\le3\). Substitution \(U=(\sum G_e)/4\) gives the simultaneous system with coefficient \(4I_k-J_k\) on the safe spoke rows, and all other terms are same-source nonsafe generators or earlier translated generators. The block is invertible over the rationals (eigenvalues 4 and \(4-k\)). One may therefore delete those \(k\) spoke generators. If all four identities are safe, keep the ordinary row and the six internal included-tree marks, and recover all four spoke rows directly from the four identities; this deletes three relative to the ten-mark representation. This is genuine acyclic rational row-space compression, not a support-rank assumption or a modular coincidence.

For a conservative q19 count, apply this compression only to nonsymmetric sources with all lower deficits positive, whose earlier source-stabilizer incidence count is exactly ten. Leave all other sources under the earlier 10/9/7 plus stabilizer reduction. The source-rank decrement for a qualifying source is \(\min(3,k)\), and the lower-source induction recovers every original row. This conservative count does not add any separate savings from actual canonical alias collisions on the same source.

The checker additionally verifies the entire projected coefficient identity after canonicalization, with exact cotree/tree multiplicities, on thirty sampled legal lower orbits at each tested pole.

## Cold quantitative result

At q19 there are 49,892 nonsymmetric lower q17 sources with all lower deficits positive. Their safe-equation count histogram is 35,432 sources with none, 377 with one, 4,144 with two, and 9,939 with all four. This removes exactly 38,482 generator tags from the previously justified 926,585-tag conservative stabilizer-incidence model. The new conservative cap is 888,103 (208,179 fewer than 1,096,282 raw occurrences). The sorted source/root/safe-vertex manifest SHA256 is 4ecfdfa6d770b1c7827e0d58ec239c66d1e751ab6955e109951e0420b30ec31d. At q15 the same test removes 1,470 tags. All twenty formal identities and thirty canonical projected controls at each pole passed. Both counts are exact generator reductions, not ranks.
