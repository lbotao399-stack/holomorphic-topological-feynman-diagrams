# Certified zero-power boundary of the polynomial moment reduction

This is an extension of [the polynomial-moment reduction](POLYNOMIAL_MOMENTS.md) for the scalar periods of \(K_{3,3}+e\). Write \(b_e=q-\alpha_e\), \(d=\alpha_{01}\), and \(\delta=\delta_0+\delta_1\). The deficits are assumed nonnegative integers. The original scalar projective form is assumed absolutely convergent. Its nonempty proper subgraph inequalities are \(\alpha(S)>q h(S)\), in the same conventions as the earlier packets.

## An all-order analytic screen

Choose the inverted vertex \(k\) in the right partition \(\{3,4,5\}\), with the other two right vertices called \(i,j\). If
\[
 b_{vi}\ge\delta_v\quad\hbox{and}\quad b_{vj}\ge\delta_v
 \qquad(v=0,1),
\]
the full angular polynomial reduction converges termwise after deleting edges whose position power becomes zero. No further term-by-term screening is needed on this subfamily. In particular it suffices that at most one right vertex fails either endpoint inequality.

To prove this, \(\delta<b_{01}\) follows by applying the original subgraph test to the complete pair of left endpoints joined to the three right vertices, including edge \(01\): its cycle rank is 3 and its index sum is \(4q-d-\delta\). For each right vertex \(k\), the triangle \(01k\) and the complementary five-edge graph consisting of \(01\) and the four arms to \(i,j\), of cycle ranks 1 and 2 respectively, give
\[
 0< \alpha(01k)-q\le \alpha(01k)-q+\delta < q.
\]
Abbreviate \(h=\alpha(01k)-q+\delta\), following the previous packet.

Each angular-polynomial monomial of displacement bidegree \(r^a t^b\) has \(a+b\le\delta\) by counting the two angular Wick factors. Its total degree in the inner position variables is \(|\nu|\le\delta\), and its degree in the three-variable group consisting of \(C=|Z_0-Z_1|^2\) and the two squared distances incident to vertex \(v\) is at most \(\delta_v\). Indeed a factor \(D_v\) contributes degree at most one in that group, each transverse self-pair at \(v\) at most two, and each transverse pair between the vertices at most one in each group. Thus the five inner shifts preserve positivity of power on edge \(01\) since \(\nu_C\le\delta<b_{01}\); on each arm the stated endpoint bounds leave nonnegative powers; on the dummy edge the shifted power \(q-h+|\nu|\) is strictly between zero and \(q\) by the inequalities above.

Each of the two inner triangles containing edge \(01\) has position sum less than \(2q\), because its position powers only decrease from those of an original triangle. For each other inner triangle, the position sum is \(q-\delta_{\bar v}+b_{\bar v k}+\nu_{\mathrm{non}\,v}\), where \(\bar v\) is the opposite left endpoint and the last group counts \(C\) and both distances for \(\bar v\). The bound \(\nu_{\mathrm{non}\,v}\le\delta_{\bar v}\) gives strict inequality \(<2q\). Therefore the inner output, with all powers in \([0,q)\), survives every proper subgraph test after deleting zero-weight lines. For clarity, it remains connected since the positive powers sum to \(3q\), forcing at least four retained edges on four vertices. Proper triangle subgraphs already obey the criterion. A proper retained four-cycle has a complement with at least one positive position weight, so its Schwinger-index sum exceeds \(q\); a proper retained five-edge set has a complementary edge with positive position weight, so its index sum exceeds \(2q\). Other cycle-rank-one sets contain a triangle or a square. No lower-rank subgraph can obstruct strict integrability with positive indices.

For the outer output \(B\), each triangle power \(\beta'_{ij}\) is between \(\alpha(01k)-q\) and \(\alpha(01k)-q+\delta\). All are therefore strictly between 0 and \(q\), as are the unchanged powers. The right triangle has total position weight \(2q-b_{01}+\delta<2q\). The triangle \(2ij\) likewise has position weight \(<2q\): its upper bound is \(2q-\alpha_{2i}-\alpha_{2j}+\alpha(01k)-q+\delta\), and the seven-edge subgraph consisting of all six arms from the left partition to \(i,j\) plus edge \(01\) has \(h=3\). Its index sum \(4q-\delta-\alpha(01k)+\alpha_{2i}+\alpha_{2j}\), exceeds \(3q\). This is the required inequality. The remaining cycle subgraphs of a tetrahedron are controlled as above. The angular proof thus applies without any analytic continuation in all the stated cases.

## Deleted powers and exact examples

A zero position power means omission of that edge **before** using the position-projective gamma normalization. There is no factor \(\Gamma(0)\) and no regulated finite part. A surviving tetrahedron with a deleted line is a proper connected subgraph of \(K_4\); it has a bivalent node and reduces by successive series steps to a banana. For two series Schwinger indices the factor is \(\mathrm B(\alpha_1,\alpha_2)\), and the resulting index is \(\alpha_1+\alpha_2\). A banana integrates to \(\prod_f\Gamma(q-\alpha_f)/\Gamma(q)\), by conductance inversion and the unit-sum Dirichlet integral. All factors in the position normalization are rational here. Each inner and outer scalar contribution is therefore still in the previously established tetrahedron or rational class.

| Pole order | Convergent labelled inputs with nonnegative endpoint deficits | Certified by the analytic arm condition |
| ---: | ---: | ---: |
| 3 | 48 | 48 |
| 4 | 814 | 814 |
| 5 | 7222 | 7222 |
| 6 | 42280 | 42100 |

This census uses exact integer subset inequalities. It does not establish the arm condition for all \(q\). An explicit valid \(q=6\) tuple \((1,5,1,1,1,3,5,3,5,5)\), in the team's fixed edge order, has deficits \((2,2)\), and none of the six right-labelled permutations passes even the direct angular-polynomial tests allowing zero powers. The tuple is a limitation of this route, not a statement about the arithmetic of that period.

Two new \(q=4\) values that require zero-edge deletions in the indicated ordering are
\[
\begin{aligned}
 I_4(1,1,3,1,2,2,2,2,3,3)&=\frac{37}{525}\zeta(3)^2-\frac{493}{3150}\zeta(3)+\frac{29383}{302400},\\
 I_4(1,1,3,1,2,3,2,1,3,3)&=\frac3{70}\zeta(3)^2-\frac{29}{420}\zeta(3)+\frac{1861}{40320}.
\end{aligned}
\]
The exact rational angular contraction has 36 and 60 nonzero pairs respectively, of which 6 and 18 contain a zero line before its deletion. Run python3 verify_zero_edge.py with SymPy and the previous verify_weighted.py and verify_moments.py.
