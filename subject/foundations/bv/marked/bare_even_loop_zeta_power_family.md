# Explicit bare even-loop family with increasing powers of \(\pi^2\)

This construction uses only connected simple Laman graphs in the flat \(H=T=1\) bare geometric contact. The scalar normals below arise by exact internal integration; no decoration is inserted in the input. It proves a lower bound on the rational arithmetic span, not an upper bound for other graphs and not a result on odd zeta values.

## Graphs and source tests

Start with physical edge \(ab\) marked, root \(a\), and \(k+j\) independent ears \(v_i\) each attached to \(a,b\). Replace the \(a v_i\) edge on \(k\) ears by a tight diamond with terminals \(a,v_i\) and two fresh interior vertices \(x_i,y_i\). This diamond has no direct edge \(a v_i\) and has edges \(x_iy_i,x_ia,x_iv_i,y_ia,y_iv_i\). Every substitution adds two vertices and four net edges, hence two loops. Replacing an edge of a simple Laman graph by this tight missing-edge diamond preserves Laman sparsity: for an induced vertex subset containing both terminals subtract the replaced skeleton edge and apply the separate skeleton and diamond bounds; subsets sharing at most one terminal are bounded by summing the two sparse counts (singleton/block-identical cases immediate). The resulting simple graph has \(2+3k+j\) vertices, \(1+6k+2j\) edges, loop \(L=3k+j\).

Use the ordered bare edge list: first \(ab\), then each ear's two attachments in center order \(a,b\), replacing each decorated first slot by the five ordered edges \(xy,xa,xv,ya,yv\) (with subscripts understood). This fixes the amplitude sign independently of any canonical lex ordering. D=2 edge reversal itself contributes no extra sign. The source test is
\[
 \prod_{i=1}^{k+j}(z_{v_i}-z_a)
   \prod_{i\ {\rm diamond}}(z_{x_i}-z_a)(z_{y_i}-z_a),
\]
of holomorphic degree \(L\), with all variables distinct relative to the common root; no factorial division is needed for this selected monomial.

## Exact contraction and formula

At each diamond use its [exact tight two-terminal replacement](tight_diamond_effective_propagator.md), which inserts \(C(t_{av}^2-1/3)\) into the physical \(a v\) slot, \(C=-3/2+3\pi^2/28\), with the two-loop normalization stored in the total contact. The uniform tight-block Gaussian scale estimate permits eliminating the finitely many disjoint internal pairs at fixed outside cutoffs, before removing remaining cutoffs. There is no block move sign since the diamond was placed in its replacement edge slot. The remaining adjacent ear slots have even total form degree, so moving an ear pair for fiber integration causes no sign.

The ordinary \(F_0,F_0\) ear with source \(z_v-z_a\) has raw vertical moment \(8\pi t\) with \(t=(u_a-u_b)/r_{ab}\). The asymmetric \(F_2,F_0\) ear (normal square at the first center) has raw moment \((8\pi/3)t^3\) with the same source. Both follow from the two-center Stokes/Beta formula. Their normalized fiber multiplier is \(-1/(8\pi)\); therefore an ordinary ear contributes \(-t\), and a decorated one contributes \((C/3)t(1-t^2)\). These ear moments are ordinary absolutely convergent on the fiber; the marked remainder is the single physical \(ab\) edge. Its normalized bare pairing is \(2\), and the radial Gaussian integral leaves \(t\) uniform on \([-1,1]\). The result is zero for odd \(L\), while for even \(L\) (the same parity as \(k+j\)) it is exactly
\[
 2(-1)^j (C/3)^k\,\frac12 B\!\left(\frac{k+j+1}{2},k+1\right)
 =
 \frac{(-1)^j\,2^{k+1}k!}{\prod_{i=0}^{k}(k+j+1+2i)}
       \left(-\frac12+\frac{\pi^2}{28}\right)^k .
\]
For example \(L=6,k=2,j=0\) gives \(\frac{16}{105}(-1/2+\pi^2/28)^2\), with nonzero \(\pi^4\) coefficient \(1/5145\). This is a further explicit graph, separate from the 50 selected-master computation and the prism ear family.

For each prescribed even \(L\), choose every \(0\le k\le\lfloor L/3\rfloor\) and put \(j=L-3k\). The resulting normalized bare contacts are polynomials in \(\pi^2\) of distinct exact degrees \(k\), each with a nonzero rational leading coefficient, since all displayed beta factors are positive rationals. By triangular elimination their rational span equals the span of \(1,\pi^2,\ldots,\pi^{2\lfloor L/3\rfloor}\) within this family; these powers are rationally independent because \(\pi\) is transcendental. The span of *all* even-loop contacts is at least that big, not asserted to be equal. Rewriting \(\pi^2=6\zeta(2)\) expresses the entire construction in powers of the known even zeta value and gives no information on odd-zeta irrationality.
