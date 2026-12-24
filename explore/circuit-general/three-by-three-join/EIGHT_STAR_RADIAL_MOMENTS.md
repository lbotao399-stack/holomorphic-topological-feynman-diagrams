# Eight independent stars: radial reduction of all three new universal slots

Let \(d\mu_m=-\tfrac12F^m s^{-2}d^2z/\pi\) for even \(m\ge4\), \(X=\log|z|^2,Y=\log|z-1|^2\). The new slots of the qualified independent-star reduction at \(N=8\) are
\(\mathcal B_{1,2,0}\), \(\mathcal B_{2,1,0}\), and \(\mathcal B_{3,0,0}\). All are radial:
\[
 \mathcal B_{1,2,0}=\frac32\int X^4\,d\mu_4,\qquad
 \mathcal B_{2,1,0}=\frac32\int X^2\,d\mu_6,\qquad
 \mathcal B_{3,0,0}=\int d\mu_8.
\]
The second equality uses the same reflection and inversion as the earlier quadratic invariant. For the first set \(A=\int X^4\,d\mu_4=\int Y^4\,d\mu_4\), \(B=\int X^3Y\,d\mu_4=\int XY^3\,d\mu_4\), and \(C=\int X^2Y^2\,d\mu_4\). Invariance under \((X,Y)\mapsto(-X,Y-X)\) gives \(B=A-B\) and \(A=2A-8B+6C\). Thus \(B=C=A/2\) and \(\int (X^2-XY+Y^2)^2\,d\mu_4=2A-4B+3C=3A/2\).

These are exact disk-doubling identities because the surviving radial powers are even. In the established bare common-phase-contour formula, a factor \((-\log r)^p\) on the doubled unit disk replaces \(2^{-j}L^j\) by \(2^{-j-p}L^{j+p}\); for the two radial powers above additionally multiply by \(3\cdot2^{p-1}\). This gives the same double integration, the same square-denominator integration by parts and the same outer letters \(0,\pm1\), with homogeneous formal level-two weights 12, 14 and 16, respectively. The method applies before summing signs and preserves the averaged contact contributions. Extra log powers only improve corner convergence or add integrable logarithms away from it.

## First slot: explicit ordinary weight-twelve evaluation

In strict descending convention,
\[
\begin{aligned}
\mathcal B_{1,2,0}={}&
 \frac{8740548864}{691}\zeta(12)-4423680\zeta(2)\zeta(3)\zeta(7)
 -1548288\zeta(2)\zeta(5)^2-1327104\zeta(2)\zeta(7,3)\\
 &+221184\zeta(4)\zeta(3)\zeta(5)-663552\zeta(4)\zeta(5,3)
 +995328\zeta(6)\zeta(3)^2\\
 &+1224096\zeta(3)\zeta(9)-140544\zeta(3)^4-3818448\zeta(5)\zeta(7)
 +442368\zeta(6,4,1,1)+1511424\zeta(9,3).
\end{aligned}
\]
The generic radial Euler-word replay with arguments `4 4` yields 705 product terms, digest `769d2da252b723db538b41ee240b8db629674a5f5354081eb18ae3b9255cad09`. Tangential shuffle regularization leaves 407 distinct finite words: 2 at depth 1, 22 at depth 2, 109 at depth 3, and 274 at depth 4. This permits the small [published rational Euler weight-twelve depth-four table](https://www.nikhef.nl/~form/datamine/alternating/rational/depth4/alt12r4.prc.bz2) (734,741 bzip2 bytes, 2,724 finite rows, SHA-256 `891f4df3744d9cb6469ddcc9c10bafd0bb06bbb65e411294c1f870bfc503504a`). All basis products in the displayed result have shuffle depth at most four. The proof independently expresses both the target and the twelve ordinary candidate values in that authenticated table and verifies that every residual coordinate is zero. It needs neither the 341-MB all-depth table nor numerical fitting. The replay files are `period_even_dilog_radial_euler_word_replay.py` and `period_eight_star_quartic_ordinary_replay.py`, which use the same logged Euler and ordinary descent support modules as the lower moments.

Independent direct quadrature `period_eight_star_radial_moments_quadrature.py` gives \(1396.800355222666\) from the invariant fourth-degree expression and \(1396.8003552215916\) from the radial marginal, at the finest shown window and node count. The other two moments have direct controls \(-1089.5200388080825\) and \(8299.151678851593\), but **no ordinary basis evaluation is established here for the weight-fourteen and weight-sixteen slots**. The level-two alphabet/weight bounds and qualitative ordinary-MZV membership (the separate generalized single-valued theorem) do not by themselves supply ordinary coordinate vectors or prove any irrationality statement.


## All three new slots occur in one convergent scalar graph

For the bare \(K_{3,8}\) at \(q=4\), give every leaf ordered position powers \((2,2,1)\) relative to the three hubs and take complementary scalar indices \(4-b_e\). Every proper induced-face inequality is strict. In the original scalar normalization, the respective universal coordinates are
\[
 [\mathcal B_{1,2,0}]=\frac{808997221}{1544690347200000},\qquad
 [\mathcal B_{2,1,0}]=-\frac{190764757}{1771943803344000},\qquad
 [\mathcal B_{3,0,0}]=\frac{19721}{11901391722000}.
\]
The [exact replay](period_eight_star_actual_graph_replay.py) isolates maximal factor degree and gives the same answer at all six ordered anchors; a second cold execution reproduced all six. This establishes the occurrence of each formal slot without evaluating the separate graph-specific ordinary residues or asserting numerical independence.

The [ordinary quartic replay](period_eight_star_quartic_ordinary_replay.py) also independently succeeded on the authenticated depth-four table. Direct high-precision evaluation of the ordinary quartic expression gives \(1396.80035522159231221910596713649\ldots\), consistent with both direct radial and invariant quadratures. This numerical value is not used to fit the exact reduction.
