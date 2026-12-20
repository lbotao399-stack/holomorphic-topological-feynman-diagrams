# Three inverted interaction vertices on a two-triple join

**Theorem.** Let \(L=\{0,1,2\}\), \(R=\{3,4,5\}\), and let \(G\) contain all nine cross edges, and arbitrary subsets of the edges internal to \(L\) and \(R\). Write \(h_G=|E|-5\). For positive integral indices \(\sum\alpha_e=q h_G\), suppose the scalar cotree form is absolutely convergent. Set \(b_e=q-\alpha_e\), assigning weight zero to absent edges, and define
\[
 \delta_v=\sum_{e\ni v} b_e-2q,\quad v\in L.
\]
If each \(\delta_v\ge0\), inversion at **any** vertex of \(R\) and a finite angular average reduce the scalar integral to a finite rational sum of convergent signed five-position \(K_5\) integrals (with zero or negative weights allowed), multiplied by rational triangle integrals. In particular the original form belongs to \(\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)\), using the repository's existing signed-numerator first-deletion/cut and three-constant theorem for five-position graphs. This statement is about a specified slice of **larger** graphs, not priority for that existing five-position theorem, and not a claim about the opposite-sign slice, whole graph kernels, or numerical independence of the three constants.

The first possible new graph is the six-loop \(K_{3,3}\) with the two additional left edges \(01,02\); the graph with the full left triangle has seven loops. The theorem also applies to slices of graphs with right internal edges, including a nonempty slice in complete \(K_6\) (ten loops).

## Normalization and inversion

Use \(J_H(b)\) for the anchored position integral with two specified vertices at unit distance, and measure \(d^{2q}x/\pi^q\) at each free vertex. For positive original weights,
\[
 I_q(G;\alpha)=\frac{\prod_e\Gamma(b_e)}{\Gamma(q)}J_G(b).
\]
This is the projective Schwinger/position conversion with total \(b(E)=q(|V|-1)\). Inserting a squared-radius delta for the second anchor contributes \(1/\Gamma(q)\) after radial integration. The factor \(\prod\Gamma(b_e)\) comes from the positive line parametrization; no nonpositive powers are ever passed to this normalization. Anchoring can be chosen arbitrarily: in the integral over \(n-1\) relative vectors the degree is \(-2q(n-1)\), so the radial shell where any nonzero pair-distance lies between 1 and \(\exp(1)\) contributes the same factor \(\int d\rho/\rho=1\) directionwise. Rotation of that pair then gives the chosen anchored position integral with a common angular factor. The argument uses positive densities also for signed powers and is valid before proving convergence.

Let \(B_L,B_R\) be the respective total internal weights, \(w_k=\sum_{v\in L}b_{vk}\), \(W_k=w_k+\sum_{j\in R\setminus k} b_{kj}\), and \(\delta=\sum_{v\in L}\delta_v\). Then
\[
 B_L+B_R+\sum_{k\in R}w_k=5q,\qquad
 \delta=B_L-B_R-q.
\]
The latter shows why fewer than two left extra edges cannot realize this slice: every existing weight lies strictly below \(q\).

Choose right inversion vertex 5 and two outside anchors 3,4. For fixed exterior positions, invert the three left integrations using \(y_i=(x_i-x_5)/|x_i-x_5|^2\), \(i\ne5\). The transformed three-variable position factors retain the six arms to 3,4 and the internal left edges. Their total weight is \(5q-B_R-w_5\); denote \(h=2q-B_R-w_5\), so the common scale from these factors and the three integration measures is \(d^{-h}\) for \(d=|y_4-y_3|^2\). The left numerator is \(\prod_{v\in L}|y_v|^{2\delta_v}\) and contributes \(d^\delta\) times its dimensionless version. There are outside prefactors \(|x_i-x_5|^{-2w_i}\) for \(i=3,4\); keep the original right propagators.

## Angular support

Put \(U=(y_4-y_3)/\sqrt d\), \(W=y_3/\sqrt d\), and \(Z_v=(y_v-y_3)/\sqrt d\). Introduce \(r=|W|^2,t=|W+U|^2,p=(t-r-1)/2\), \(X_v=|Z_v|^2,Y_v=|Z_v-U|^2,L_v=(X_v+1-Y_v)/2\), and \(C_{uv}=|Z_u-Z_v|^2\) for all three left pairs (including an originally absent edge). The rotational average, fixing \(U\), of the dimensionless numerator is made from
\[
 D_v=X_v+r+2pL_v,\quad
 G_{vv}=X_v-L_v^2,\quad
 G_{uv}=(X_u+X_v-C_{uv})/2-L_uL_v\quad(u\ne v).
\]
Expand \(\prod_v(D_v+2W^\perp\cdot R Z_v^\perp)^{\delta_v}\). A selection of \(2m\) transverse slots gives the sum of products of \(m\) pairwise covariances \(G_{uv}\), multiplied by \((r-p^2)^m/\prod_{a=0}^{m-1}(2q-1+2a)\); an odd number gives zero. The factor is the even radial moment in transverse dimension \(2q-1\) after applying Gaussian Wick.

For a monomial \(c r^i t^j \prod_e \xi_e^{\nu_e}\), use \(\xi_{v3}=X_v\), \(\xi_{v4}=Y_v\), and \(\xi_{uv}=C_{uv}\). Each arm degree charges one slot at its left endpoint; each left internal degree charges one slot at **both** endpoints, including across originally absent edges. Every monomial in \(D_v\) has grades at most one external and one at \(v\); \(G_{vv}\) at most two at \(v\), \(G_{uv}\) at most one at each endpoint, and \(r-p^2\) at most two external. Hence
\[
 i+j\le\delta,\qquad \sum_{e\ni v}\nu_e\le\delta_v,\qquad |\nu|\le\delta .
\]
In particular a mixed covariance can create a **numerator** on an originally absent edge, never a new denominator.

## Factorization and output weights

Fix the dimensionless inner anchors 3,4 at unit distance. Give the inner graph on \(L\cup\{3,4\}\) weights \(b'_e=b_e-\nu_e\) on the nine possible non-anchor pairs and dummy weight
\[
 b'_{34}=q-h+|\nu|=w_5+B_R-q+|\nu|.
\]
Its total weight is \(4q\). The dummy line is identically one at unit distance and is used only to define the homogeneous projective position family. At the external triangle, write \(u_{ij}=|x_i-x_j|^2\); \(d=u_{34}/(u_{35}u_{45})\), \(r=(u_{35}d)^{-1}\), \(t=(u_{45}d)^{-1}\). Returning the scale \(d^{-h+\delta}r^it^j\) and the prefactors, then adding the original right weights, gives
\[
 \beta_{34}=t_5+i+j,\quad \beta_{35}=t_4+\delta-j,\quad
 \beta_{45}=t_3+\delta-i,\qquad t_k=2q-W_k-\delta .
\]
The sum of the new triangle weights is \(2q\). Therefore this monomial yields \(c J_{\mathrm{inner}}J_{\mathrm{triangle}}\), and the original gamma prefactor normalizes the sum.

## Absolute convergence term by term

The proper original tests imply \(b(S)<q\operatorname{rank}(S)\). Every individual weight lies in \((0,q)\). For every right vertex \(k\), the face \(L\cup\{k\}\) gives \(B_L+w_k<3q\), hence \(w_k+B_R+\delta<2q\). Its complement-vertex face (remove \(k\) from the original six vertices) gives \(W_k>q\). As \(W_k\le w_k+B_R\), these imply \(0<t_k\le t_k+\delta<q\) and \(0<b'_{34}<q\). Thus the outer triangle has three positive powers below \(q\) summing to \(2q\). With \(34\) as anchor line its scalar is the rational chain
\[
 J_{\rm triangle}=
 \frac{\Gamma(q-\beta_{35})\Gamma(q-\beta_{45})\Gamma(\beta_{35}+\beta_{45}-q)}
 {\Gamma(\beta_{35})\Gamma(\beta_{45})\Gamma(2q-\beta_{35}-\beta_{45})}.
\]

For a proper induced inner face of vertex count at least two missing at least one anchor, all of its weights only decreased from an original face. For a face containing both anchors, let \(T\subseteq L\) be the nonempty complement among left vertices; write \(b_L(T)\) for the total induced left-internal weight on \(T\), and \(w_5(T)\) for its arms to 5. The inner weight incident to \(T\), counted once per line, is at least
\[
 2q|T| - b_L(T)-w_5(T).
\]
Indeed, summing the original left stars gives \(\sum_{v\in T}(2q+\delta_v)\); subtract the removed arms to 5 and undo double counts on the left graph induced by \(T\). The weight loss from angular degrees on lines touching \(T\) is at most \(\sum_{v\in T}\delta_v\) by the support bound. The original induced set \(T\cup\{5\}\) gives \(b_L(T)+w_5(T)<q|T|\). Subtracting the complement weight from the inner total \(4q\) gives the required strict bound \(q(|\mathrm{face}|-1)\) for every proper induced face.

For completeness these face bounds suffice even when weights have signs. Partition the relative configuration into finitely many choices of Euclidean minimum spanning tree with ordered edge lengths \(0<r_1\le\cdots\le r_{n-1}\) (ties can be arbitrarily assigned). Each pair distance is between the maximum of its tree path lengths and \(n-1\) times that maximum; the lower bound is the tree replacement property. Hence, irrespective of signed weights, the integrand is bounded by a fixed constant times the product of powers of these maxima. The tree-edge vectors form relative coordinates with absolute Jacobian 1. Use a radial shell keeping largest tree length between 1 and \(\exp(1)\); passing between these and pair-distance shells is harmless by the homogeneous radial argument. The sum of the powers assigned to the first \(j\) tree-edge radii is precisely the sum of all induced weights in the components made by those \(j\) edges. For \(j<n-1\) each component is proper and the sum is strictly below \(qj\). The ratio variables \(r_j/r_{j+1}\) therefore have positive radial convergence exponents \(2(qj-\sum b_{\mathrm{component}})\); angle volumes are bounded. This proves absolute convergence of all signed inner terms. Tonelli first justifies the angular averaging of the original positive numerator and the finite expansion then uses the termwise result.

## Arithmetic input and limitation

If all non-anchor powers are positive, use the known all-\(q\) \(K_5\) first-deletion theorem. If a non-anchor weight is zero or negative, retain its numerator if needed and delete that denominator. The remaining five-position graph is a subgraph of the triangular bipyramid; its unit-distance representation is an ordinary massless three-loop prism cut with a scalar polynomial numerator. This is exactly the signed-numerator deletion case already used in the existing proof [Lower-dimensional cut and three-constant argument](../k5-boundary/four_dimensions.md). Gram lowering is regular at the physical finite limit, and the prior ordinary cut argument gives \(1,\zeta(3),\zeta(5)\) with cancellation of the residue-linked \(\zeta(4)\). This imported evaluator may use regulated intermediate cuts; the new inversion decomposition itself consists only of absolutely convergent real geometric integrals. There is no claim of a new three-loop master computation.

## Exact witnesses

Use edge order \((01,02,03,04,05,13,14,15,23,24,25)\) for the six-loop graph with left internal edges \(01,02\). At \(q=3\) the balanced input displayed below gives \(5(\zeta(3)-\zeta(5))/3\). One representative is \((1,2,2,2,2,1,2,2,2,1,1)\). Its positive dual-prism leaf follows from the positive star–triangle chart and an exact wheel residue, rather than a fitted coefficient relation.

At \(q=4\), explicit unbalanced values are:

| Schwinger index tuple | Deficits | Exact value |
| --- | --- | --- |
| \((1,2,2,3,3,2,2,3,3,2,1)\) | \((1,0,0)\) | \(11/480+13\zeta(3)/240-\zeta(5)/12\) |
| \((1,2,2,3,3,3,1,3,2,3,1)\) | \((1,0,0)\) | \(19/720+73\zeta(3)/720-5\zeta(5)/36\) |
| \((1,2,3,3,3,1,2,3,3,2,1)\) | \((0,1,0)\) | \(1/288-17\zeta(3)/720+\zeta(5)/36\) |

The first witness agrees in all six right permutations, using strictly positive star–triangle and exact wheel reductions on the leaves. The coefficient matrix in \((1,\zeta(3),\zeta(5))\) has determinant \(1/207360\), so the slice attains the entire stated span at \(q=4\) without an independence assumption. Five times the first period minus three times the second is \(17/480-\zeta(3)/30\), irrational by Apéry. No new irrationality theorem for a zeta value is claimed.

For complete \(K_6\), use the lexicographic order on the fifteen unordered pairs. At \(q=5\) the convergent balanced input \((2,2,4,4,3,3,4,4,2,3,3,4,4,4,4)\) gives
\[
 -223/6531840-31\zeta(3)/272160+\zeta(5)/6048 .
\]
The convergent nonzero-defect input \((2,2,4,4,2,2,4,3,4,3,4,4,4,4,4)\) with \(\delta=(1,0,0)\) gives
\[
 7/82944+523\zeta(3)/2177280-13\zeta(5)/36288 .
\]
Both agree in all six right permutations. The complete \(K_5\) leaves are exact stored q5 scalar rows; zero-line leaves use the explicit prism star/wheel evaluation. This is cross-anchor validation by different leaf decompositions, not independent reevaluation of the four K5 table constants.

## More vertices on the integrated side

The signed geometric proof only needs three exterior vertices and is unchanged for \(K_{m,3}\) with arbitrary internal edges on both sides. Integrate \(m\) left vertices and replace \(5q\) by \((m+2)q\), \(4q\) by \((m+1)q\) for the inner total, and the deficit identity by \(\delta=B_L-B_R+(2-m)q\). The common dropped scale is still \(h=2q-B_R-w_5\) and the output is an \((m+2)\)-vertex signed core times a rational triangle. The face \(L\cup\{k\}\) now gives \(B_L+w_k<mq\), again equivalent to \(w_k+B_R+\delta<2q\). The proof for all inner induced faces is identical. For \(m>3\) this is an exact one-vertex descent, **not** an assertion that the resulting signed core has the same zeta basis.

## Replay and pinned inputs

Run `python3 explore/circuit-general/three-by-three-join/verify_join.py`. It recomputes the exact anchor comparisons and the six-loop span determinant. The four positive K5 leaves in the replay were compared byte for byte with the coefficient objects of [the q=5 table at the starting revision](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/a2a2f09724735498075b8050a9ec0b02d33f87c7/explore/circuit-general/k5/tables/K5_q5.json), blob `7a03bc5f6c4c1ed1484718a74b7c63a96547b2b4`. The other leaves used here have direct Star–Triangle and wheel reductions. See [the replay receipt](join_checks.log).

## Complete ten-loop K6 table at q=5 on the stated slice

The exhaustive positive-index census finds **1,071 labelled inputs**, representing **42** orbits under permutations preserving each of the two triples. Of these orbits, 28 have zero total deficit and 14 have unit total deficit. Every row in the [coefficient bank](k6_q5_slice.json) is exact. For 39 rows all three inversion vertices give the same result; the other three have one evaluated anchor each, and the unavailable routes require other prism values rather than giving disagreements. The three-channel rational coefficient matrix has rank three on the unit-deficit rows alone. Thus the scalar period span at this pole in this slice is exactly the rational span of \(1,\zeta(3),\zeta(5)\), without claiming the three numbers are linearly independent.

Run `python3 explore/circuit-general/three-by-three-join/verify_k6_q5_slice.py`. In the [cold replay](k6_q5_slice.log), the program recomputed the labelled census, the anchor comparisons and the full coefficient bank. All 73 imported positive K5 leaf coefficient objects were also verified against the pinned q=5 table cited above. This subsection concerns q=5 only.

## Complete ten-loop K6 table at q=6 on the same slice

There are **31,159 labelled inputs** and **976** orbits: 460 with zero total deficit, 388 with one, and 128 with two. All periods have exact coefficient vectors in the [first](k6_q6_slice_part1.json), [second](k6_q6_slice_part2.json) and [third](k6_q6_slice_part3.json) bank files. Direct inversion and stored smaller-core values cover 955 orbits. For the other 21, complete the signed five-position weights with an infinity vertex so each completed star sums to \(2q\). Moving a suitable vertex to infinity by inversion is an equality of the normalized unit-distance integrals and gives a frame using the available K5 or prism values. Every one of these 21 rows agrees across all three distinct outer inversion vertices; in the whole table the cold replay completes 862 rows at three vertices, 36 at two, and 78 at one. Unavailable comparisons do not signal disagreements.

Run from the repository root, using the baseline commit named above for the K5 and prism data:

```sh
python3 explore/circuit-general/three-by-three-join/verify_k6_q6_slice.py \
  explore/circuit-general/k5/tables/K5_q6.json \
  explore/nonSP/verify/prism_forcer/periods.json \
  explore/circuit-general/three-by-three-join/k6_q6_slice_part{1,2,3}.json
```

The input blobs are `e93d6a7f655d0f6541d8a112b0eb891855da89f9` and `1deb9de3e84350254d7b0264ecb79e6d748162cf`. The [cold receipt](k6_q6_slice.log) verifies the entire sorted rational bank, SHA-256 `9522c7a1834f3d272d4cc28543b3c09555189a6b31f5927ac5ce6544be4c0578`. Coverage means the three-nonnegative-deficit slice only; it is not a complete table of all K6 integrals.
