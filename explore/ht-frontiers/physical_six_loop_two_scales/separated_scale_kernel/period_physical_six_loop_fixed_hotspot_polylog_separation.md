# Fixed-hotspot, polylog-condition separated approximation of the six-loop scale kernel

This improves the previous \(O(\kappa\log^2\kappa)\) sufficient finite rank to \(O((1+\log\kappa)\log^2(1/\varepsilon))\) on a triangle-shape condition block. The nodes and weights are positive and common to all shapes and all 25 scale moments in the block. The numerical constants are deliberately conservative; the old polynomial rule can be cheaper for low condition numbers. No full-period quadrature or sign is asserted.

## Three fixed hotspots, not moving eigenvectors

Ground one shared port in the terminal triangle. The grounded Laplacian is \(L(z)=\sum_i z_i b_i b_i^T\), \(\sum_i z_i=1\), with the three incidence columns \(b_i=(1,0),(0,1),(1,-1)\) in some fixed order. For \(Z=L^{-1}\), the two-dimensional adjugate is linear, and \(\operatorname{adj}(b_i b_i^T)=v_i v_i^T\) with \(v_i\) perpendicular to \(b_i\), of the same length. Thus in disk coordinates
\[
 H=\tfrac12\begin{pmatrix}1+u&v\\v&1-u\end{pmatrix},\qquad u^2+v^2<1,
 \quad \mathrm{tr}(HZ)=\frac{\sum_i z_i c_i f_i(u,v)}{\det L(z)},
\]
where \(c_i=|v_i|^2/2\in\{1/2,1\}\) and \(f_i\) are precisely \(1-u,1+u,1+v\). Hence the only small-denominator hotspots are three fixed disk boundary points, not orientation-dependent eigenvectors. The separated master weight (irrelevant common constant suppressed) is \((1-u^2-v^2)^{14}(1-u)^{-5}du\,dv\).

For every shape with \(\operatorname{cond} Z=\operatorname{cond} L\le\kappa\), the Rayleigh denominator transverse to \(b_i\) gives \(\lambda_{\min}(L)\le2(1-z_i)\), while trace gives \(\lambda_{\max}(L)\ge1/2\). Therefore \(1-z_i\ge1/(4\kappa)\), and the other two conductance weights satisfy \(\beta_i=\sum_{j\ne i}c_jz_j\ge1/(8\kappa)\). No individual angular conductance lower bound is required.

## Positive panel coordinates

Take the three disjoint caps \(t=f_i\le1/8\). The opposite/orthogonal coordinates make disjointness immediate: if two orthogonal hotspots are in a cap, both corresponding Cartesian absolute coordinates would be ≥7/8, impossible in the unit disk. In a cap let \(v_\mathrm{tan}=\sqrt{t(2-t)}r\), \(r\in[-1,1]\). The other f's are either \(2-t\) or \(1\pm v_\mathrm{tan}\). If the cap is at \(1-u=0\), put \(k=5\); otherwise put \(k=0\). The cap weight is
\[
 t^{p}(2-t)^{29/2}(1-r^2)^{14}(1-u)^{-(5-k)}\,dt\,dr,\qquad p=29/2-k .
\]
Let \(D=\lceil\log_2(32\kappa)\rceil\). Split the cap into D dyadic panels \([h,2h]\) with \(t=h(1+x)\), \(0\le x\le1\), and one bottom panel \(0\le t\le h_0\) with \(h_0=(1/8)2^{-D}\le1/(256\kappa)\) and \(t=h_0 x^2\). Use positive Jacobi weight \((1-r^2)^{14}\), times \(x^{2p+1}\) on the bottom panel; include fixed powers of h in the panel weight. The residual scalar prefactor is analytic.

The complement is partitioned into three strips in the global u coordinate. Put \(c=7/8,\ d=\sqrt{15}/8,\ g(u)=\sqrt{1-u^2}\). For \(u\) in \([-c,-d]\) or \([d,c]\), use \(v=g(u)r,\ r\in[-1,1]\), with Jacobi weight \((1-r^2)^{14}\) and residual \(g^{29}(1-u)^{-5}\). For \(u\in[-d,d]\), use \(v=-c+(g+c)r,\ 0\le r\le1\), with Jacobi weight \((1-r)^{14}\) and residual
\[
 (g+c)^{15}\,[g-c+(g+c)r]^{14}(1-u)^{-5}.
\]
Indeed the removed lower cap is \(v<-c\), while the first two removed caps are \(u>c,u<-c\). These charts give exactly 3D+6 positive rectangular panels.

## Uniform analytic comparison and relative error

Use the product Bernstein ellipse parameter \(\varrho=9/8\) in the standardized coordinates of every panel. Its semiaxes are \(145/144,17/144\). For cap dyadic charts \(\mathrm{Re}\,t\ge h/2\), \(|t|\le(2+1/64)h\le(2+1/64)/16\). On bottom charts use the analytic \(\sqrt{t(2-t)}=\sqrt{h_0}x\sqrt{2-h_0x^2}\) and \(|t|\le4h_0\). In either case \(|\sqrt{t(2-t)}r|<3/4\), so the other f factors have real part ≥1/4. Write the l numerator as \(\alpha_i t+\sum_{j\ne i}c_jz_jf_j\), \(\alpha_i=c_i z_i\le1\). On dyadic panels its complex modulus lower bound is \(\alpha_i h/2+\beta_i/4\) and its real upper bound is \(2\alpha_i h+2\beta_i\). On the bottom the complex lower bound is \(\beta_i/4-4h_0\ge\beta_i/8\), while its real upper bound is ≤\(3\beta_i\). These bounds hold for both branches, with the shape-only determinant factors canceled in the ratios.

In the two side strips, complex \(|u|<9/10\), \(|\mathrm{Re}\,u|\ge15/32\), \(|\mathrm{Im}\,u|\le1/32\); therefore
\[
 |g|^2\le1-(15/32)^2+(1/32)^2+9/160<(11/12)^2.
\]
Then \(|v|\le(11/12)(145/144)<15/16\). In the middle strip \(|u|<3/5\), \(|\mathrm{Im}\,u|<1/16\), so \(\mathrm{Re}\,g\ge4/5\), \(|\mathrm{Im}\,g|\le3/64\), and \(|g|\le2\). For its affine r ellipse \(\mathrm{Re}\,r\ge-1/288,\ |\mathrm{Im}\,r|\le1/16\), implying \(\mathrm{Re}\,v\ge-7/8-(23/8)/288-(3/64)/16>-15/16\). Thus in all three central strips the f factors have real parts at least 1/16 and real upper bounds ≤2. In **all** panels, the ratio between the real upper bound for l and its complex modulus lower bound is therefore ≤32, uniformly in the conditioning block.

The residual scalar prefactors also admit uniform comparisons to their real Jacobi-weighted average: cap complex maximum ≤\(2^{68}\) and real minimum ≥\(2^{-5}\); side-strip maximum ≤\(2^{49}\) and real minimum ≥\(2^{-63}\); middle-strip maximum ≤\(2^{106}\), while its real residual is ≥\(2^{-5}r^{14}\), giving weighted average ≥\(2^{-49}\) by restricting r to [1/4,1/2]. These intentionally round crude powers upward. The two scale denominator powers sum to 26, so their product comparison costs at most \(32^{26}=2^{130}\). Consequently the complex supremum of each panel's analytic factor is at most \(2^{300}\) times its actual positive weighted real average. This comparison to the panel's own average is why the tiny cap widths and conditioning-dependent normalizations do not amplify the required quadrature order.

The bivariate Chebyshev rectangular approximation exact through degree \(2n-1\) in each coordinate has sup error ≤\(8 M\varrho^{-2n}/(1-\varrho^{-1})^2\), by Cauchy coefficient bounds and the union of index tails. Positive n-point tensor Gauss–Jacobi per panel thus has relative error bounded by
\[
 16\,2^{300}\varrho^{-2n}/(1-\varrho^{-1})^2
\]
on every panel; summing preserves this relative bound. All nodes are shape-independent within the chosen condition block. In the separated-kernel factorization each 2D quadrature node is one feature, hence the total rank is at most \(R=(3D+6)n^2=O((1+\log\kappa)(1+\log(1/\varepsilon))^2)\). At relative error \(10^{-6}\), n=972 suffices by exact rational arithmetic. The stated rank is 59,521,392 for \(\kappa=10^4\) and 133,214,544 for \(\kappa=10^{12}\). Compare with, and use the smaller of, the prior low-κ single-panel polynomial rule and this cap rule. This is an analytic bound, not an evaluation of all nodes.

The approximation uses only positive weights and the same signed contraction as before. Its signed error remains bounded by \(\varepsilon/(1-\varepsilon)\) times the same separated discrete sum formed with absolute coefficient matrices \(|C_k|\). No relative accuracy of a near-zero signed result is claimed. Per conditioning class pair the scale compression costs \(O(RSd+R\,\mathrm{nnz}(C))\) arithmetic up to the fixed exponent count, where S is the number of distinct single-branch triangle nodes and d the branch basis size, rather than a pairwise conic table. If the class is too small for feature compression, use direct conic recurrence per pair instead.

Exact sample inequality checks (Python):
Standalone [exact replay](period_physical_six_loop_fixed_hotspot_polylog_separation_replay.py).

## Cheaper anisotropic orders using two ellipse constants

The cap panels can safely use \(\varrho=5/4\) (ellipse semimajor 41/40), while the three central patches retain 9/8. In a cap standardized x mapped to [0,1], the ellipse gives \(\mathrm{Re}\,x\ge-1/80, |x|\le81/80\). Thus in ordinary dyadic panels \(\mathrm{Re}\,t\ge79h/80, |t|\le161h/80\), and \(|r|\le41/40\) still gives \(|\sqrt{t(2-t)}r|<3/4\); bottom bounds are unchanged. The cap comparison constant can be used as \(2^{73+130}=2^{203}\) and central as \(2^{155+130}=2^{285}\). Exact rational error checks then permit n_cap=360 and n_center=928 for 10⁻⁶. The rank becomes \((3D+3)360^2+3\cdot928^2\), specifically **10,359,552** at κ=10⁴ and **20,468,352** at κ=10¹². Each panel individually meets the relative tolerance, so summing still gives the same error. This is the cheaper bound to use in practice.
