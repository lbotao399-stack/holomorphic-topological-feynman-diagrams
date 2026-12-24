# Rational anchor-separated forest Hölder upper bound

For S of doubled Schwinger label 2244343341, use anchors A=(0,3,5), indexed 0,1,2 in this note's cell codes; the first two are antipodal, and the third is perpendicular to both. Moving vertices are (1,2,4), in that order. Doubled weights to the anchors are rows (3,1,2),(3,2,2),(1,4,2), and moving edge weights in order 12,14,24 are (2,2,1). The fixed anchor factors have product \(1/8\).

Partition by the nearest anchor of each moving vertex, choosing a deterministic tie convention. In a cell \(L\in\{0,1,2\}^3\), retain the three nearest-anchor factors. If A is nearest, an antipodal other-anchor chord is at least \(\sqrt2>7/5\); a perpendicular other-anchor chord is at least \(\sqrt{2-\sqrt 2}>3/4\). Indeed nearest means \(y\cdot A\ge y\cdot B\); the maximum of \(y\cdot B\) on this spherical half-space is zero when B is antipodal, and \(1/\sqrt2\) when B is perpendicular. Bound the omitted factors by 5/7 or 4/3 respectively raised to their doubled exponents. Denote the resulting rational cell coefficient, including the fixed factor 1/8, by \(f_L\).

## Fractional forest Hölder bound

For any retained graph contract the three anchors into a single root and let \(w_e\ge0\) be its weights (three possible root edges plus the moving triangle). Let \(s\ge4\) satisfy \(\sum_{e\in F}w_e\le s\,\mathrm{rank}(F)\) for every edge subset, where rank is the size of a maximal forest. Then \((w_e/s)_e\) is a convex combination of forest indicators. For completeness, rank inequalities prove this by convex separation: for a linear functional, discard edges of negative objective coefficient, sort remaining coefficients decreasingly, and sum the prefix rank bounds by telescoping. The greedy accepted forest attains these prefix ranks and hence the linear upper bound, contradicting any separation from the convex hull. To check the rank inequalities here, it suffices to test all induced edge sets on any two, three or four contracted vertices, since arbitrary edge sets split into connected components with nonnegative weights.

Each abstract forest lifts to a forest with at most one anchor per component (any path between two anchors would give a cycle after contraction). On the independently uniform moving directions, products of chord factors \(d^{-s}\) along such a forest have expectation \(Z_s^{\#F}\) by integrating leaves, or by first picking a root for each anchor-free tree. Hölder with the convex weights therefore gives
\[
  \int \prod_e d_e^{-w_e}\le Z_s^{\sum_e w_e/s},\qquad
  Z_s=\frac8{3\pi}\int_0^2 r^{4-s}(1-r^2/4)^{3/2}\,dr .
\]
The same upper bound controls any cell below the full integration domain. At \(s=4\), \(Z_4=1\) by Beta evaluation. At \(s=13/3\), dropping \((1-r^2/4)^{3/2}\le1\) yields \(Z_s\le(4/\pi)2^{2/3}<21/10\), so use \(Z_s^3<(21/10)^3\).

## Path splits and final arithmetic

If movers i,j have different nearest anchors, the anchor-to-anchor path through them has three edges (their two retained anchor edges and ij). Prescribe positive thresholds for these three edges whose sum is no greater than their two-anchor distance. At least one of the three edge lengths is then no smaller than its threshold. Use at most three cells (overlap harmless for an upper bound), drop such an edge and multiply by threshold to minus its doubled power. The following explicit choices leave only terminal graphs with \(\sum_F w_e\le4\,\mathrm{rank}(F)\). Threshold order is (anchor of i to i, anchor of j to j, ij).

- \(L=001\): for movers i=1,j=4 split at (6,7,7)/10. If the ij edge was dropped, split again for i=2,j=4 at (8,9,3)/10.
- \(L=011,021\): for i=1,j=4 split at (7,8,5)/10.
- \(L=101\): for i=1,j=2 split at (4,9,7)/10.
- \(L=201\): for i=1,j=2 split at (4,6,4)/10; the sum is 7/5, below the perpendicular chord.

In every other cell, let T be the sum of retained doubled weights. For T≤12, the induced tests hold with s=4. When T=13 they hold with s=13/3; no larger T remains among these unsplit cells. Multiply the terminal Hölder constants by the threshold factors along each branch, sum branches, multiply each cell by \(f_L\), and sum over the 27 cells. Explicit rational arithmetic gives
\[
      S \le \frac{2259335758010199094}{33776758980857025}<67.
\]
This improves the previous \(4^{30}\)-scale upper by more than sixteen orders; it remains coarse compared to the rigorous Jensen lower about \(2.606\cdot10^{-4}\). It bounds the entire positive spherical integral, not the central core by itself, and does not presume arithmetic properties of any signed mixed descendant. Physical normalization is \(I=(2^{10}/3)\pi^4 S\).

A separate rational implementation rechecked the stated shifted cut margins or cell sums, respectively.
