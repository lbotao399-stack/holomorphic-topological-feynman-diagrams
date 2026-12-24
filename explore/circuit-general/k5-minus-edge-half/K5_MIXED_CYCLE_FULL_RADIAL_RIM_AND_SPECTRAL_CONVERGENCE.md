# Complete positive full-norm rim and spectral convergence theorem

This supplies the missing **global radial endpoint control** for the exact joint-angular spectral representation. It uses the actual original spherical norm, not an analytically simpler proxy, and establishes finite full-integral convergence without interchanging an unregulated signed spectral series with uncontrolled radius integration. The constants are intentionally coarse; no improved numerical full bracket is claimed.

## Full collision graph: a quantified integrability certificate

Work directly with the three moving points on \(S^5\) and the three fixed anchors at mutual chord distances at least \(\sqrt2\). Let \(\mathcal K\) denote the product of all actual moving--moving and moving--anchor negative chord powers, before the fixed-anchor constant \(1/8\). The moving weights are \(2,2,1\). At the three anchors the three incident weight lists, in site order, are \((3,3,1),(1,2,4),(2,2,2)\). Their sum over all edges is 25. Let \(\mathcal K^{[e]}\) be the same positive kernel with **one moving edge** increased by \(1/4\); this notation denotes a modified weight, not a power of the original integral.

For exponent \(p=6/5\), power counting in every possible collision subset is strict, uniformly also for the augmented kernel:
* A free cluster of two moving points has internal weight at most \(2+1/4\), and a free cluster of three at most \(5+1/4\), compared to capacities \(5\) and \(10\) after fixing a root.
* A cluster at one anchor with \(k=1,2,3\) moving points has original total weight at most \(4,8,12\) respectively, including all internal moving edges. The \(1/4\) augmentation does not affect the singleton and raises either larger threshold by at most \(1/4\). Capacities are \(5k\).
After multiplying weights by \(p\), the anchored augmented gaps are at least \(1/5,1/10,3/10\), respectively. Without augmentation they are at least \(k/5\). The free gaps are larger.

Here is a direct elementary proof with constants, including overlapping collisions and simultaneous approach to a fixed anchor. For each six-point configuration take a minimum spanning tree of **all six vertices** with chord lengths, and order its five edges by nondecreasing length (resolve ties arbitrarily). Every original chord is at least the longest tree edge in its tree path; otherwise exchanging that edge decreases the tree weight. Assign each original weight times \(p\) to the last tree edge of that path. This pointwise majorizes the kernel by a product of weighted tree lengths. For any prefix of the ordered tree, the assigned weights summed over that prefix are exactly the original modified weights of edges whose endpoints lie in one prefix component.

Call the first \(h\) tree lengths smaller than \(1/4\) small. Their prefix components cannot contain two fixed anchors: a path of at most five such lengths is \(\le5/4<\sqrt2\). In particular \(h\le3\). Orient each small forest component from its fixed anchor if present, or from a free moving root otherwise. Its child vertices are moving. If each small edge length is bounded above by \(2^{-n_j}/4\), integrating tree leaves with normalized uniform sphere measure bounds the configuration mass by \(\prod_j(2^{-n_j}/4)^5\). The normalized spherical cap inequality used here is
\[
 \Pr(|Y-Y_0|\le r)\le r^5\quad(0<r\le1/4):
\]
cap geodesic angle \(2\arcsin(r/2)\le(9/8)r\), and normalized cap mass is \((8/(3\pi))\int_0^\theta\sin^4 t\,dt\). Removing all other geometric restrictions only enlarges the positive volume.

Using dyadic annuli for the small edge lengths, \(n_1\ge\cdots\ge n_h\ge0\), the geometric summation is bounded by
\[
 \prod_{j=1}^h (1-2^{-\gamma j})^{-1}
\]
with \(\gamma=1/5\) original, \(\gamma=1/20\) augmented: use differences \(n_j-n_{j+1}\), and the sum of the power-counting gaps for each prefix forest, now at least \(\gamma j\). The lower factors of the dyadic annuli and the large edges contribute at most \(2^{90}\) original or \(2^{93}\) augmented, using total exponents 30 or \(30.3<31\). The geometric factor is at most \(8^3\) or \(32^3\), since \(7^5\cdot2>8^5\) and \(31^{20}\cdot2>32^{20}\). Finally there are at most \(6^4\cdot5!\cdot4<2^{20}\) choices of tree, ordering, and small-prefix size. Consequently
\[
 \int\mathcal K^{6/5}\le2^{119},\qquad
 \int(\mathcal K^{[e]})^{6/5}\le2^{128},\qquad
 \|\mathcal K\|_{6/5}<2^{100},\quad \|\mathcal K^{[e]}\|_{6/5}<2^{107}.
\]
These huge constants are safe, explicit and do not use unknown period values.

## Actual radial rim, including both endpoints and coincident sites

For a uniform \(S^5\) direction with two planar coordinates, \(r^2=|p|^2\sim\mathrm{Beta}(1,2)\), \(R^2=1-r^2\). Thus \(\Pr(r<\kappa)=2\kappa^2-\kappa^4,\ \Pr(R<\kappa)=\kappa^4\). For the three moving sites, the union of either rim condition has raw product-measure probability at most \(6\kappa^2\). Hölder with conjugate exponent six gives the actual spherical norm rim contribution
\[
 0\le S_{\rm rim}\le \tfrac18\|\mathcal K\|_{6/5}(6\kappa^2)^{1/6}
       <2^{98}\kappa^{1/3}.
\]
Separately the transverse-only rim \(R<\kappa\) has bound \(2^{98}\kappa^{2/3}\), using raw probability \(\le3\kappa^4\). This proof permits simultaneous approaches to the same anchor and pair/triple moving coincidences. It neither extends a compact-slice computation to the rim nor replaces the rim by its unweighted mass. The corresponding contribution to the \(P+Q=4\sqrt\pi(1+\pi^2/6)+256\pi^{3/2}S\) representation is \(256\pi^{3/2}S_{\rm rim}\); the explicit additive constant is separate.

## Fully global spectral convergence through positive damping

For moving edge exponent \(a=b/2\in\{1/2,1\}\) and \(0<\zeta<1\), replace \((1-z)^{-a}\) by \((1-\zeta z)^{-a}\) **only in a sequence of positive approximants**. For \(z\in[0,1)\),
\[
 0\le(1-z)^{-a}-(1-\zeta z)^{-a}
 \le(1-\zeta)^{1/8}(1-z)^{-a-1/8},
\]
by \(1-(1+t)^{-a}\le\min(1,t)\le t^{1/8}\). Telescoping over the three factors bounds the global damping error by the sum of the three augmented kernels: raising \(a\) by \(1/8\) raises the actual chord weight by \(1/4\), with normalization factor \(2^{1/4}\). The integrability certificate therefore gives
\[
 0\le S-S_\zeta
 \le \tfrac38 2^{1/4}2^{107}(1-\zeta)^{1/8}
 < 2^{107}(1-\zeta)^{1/8}.
\]
This is **uniform on the full radial domain** and needs no annular cutoff.

At fixed damping, truncate each nonnegative binomial expansion at degree \(K\), then perform the exact finite joint Fourier--Chebyshev charge contraction previously derived. Put \(S_{\zeta,K}\) for the resulting radial integral, not yet approximated. Since binomial coefficients here are at most one, pointwise product truncation is bounded by \(3\zeta^{K+1}/(1-\zeta)^3\). The original planar site masses \(Z_i\) are finite; with the actual original normalization,
\[
 0\le S-S_{\zeta,K}
 \le 2^{107}(1-\zeta)^{1/8}
   +\frac{3 Z_1Z_2Z_3}{256}\frac{\zeta^{K+1}}{(1-\zeta)^3}.
\]
A finite contraction involves only finitely many site Fourier coefficients, each bounded in absolute value by the corresponding positive zeroth coefficient. After radial integration those zeroth masses are finite. Consequently **every** required finite contraction is integrable over the whole radial rim; no unproved absolute convergence of the signed **undamped** radial series is used. The limit comes from the positive original kernels and the explicit global error. One may choose \(\zeta=1-K^{-1/2}\) for a concrete converging sequence as \(K\to\infty\).

The estimates are a rigorous complete-domain convergence theorem, not a useful practical numerical error cap at modest \(K\): the prefactors arise from worst-case tree/shell bounds and are deliberately large. They cleanly identify what needs sharpening (quantitative local anchor collision bounds), without assigning any physical radial rim zero or using the compact-radius Parseval approximation outside its validity. The existing full numerical bracket is unchanged.
