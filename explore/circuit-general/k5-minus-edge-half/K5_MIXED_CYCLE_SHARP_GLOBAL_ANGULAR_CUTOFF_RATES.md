# Sharp global convergence rates without a radial cutoff

The full original mixed spherical norm admits an **undamped** positive finite spectral approximation with sharp order \(1/(K+1)\). A different approximation, replacing every \(z_e\) by \(\zeta z_e\), has the sharp slower logarithmic rate \((1-\zeta)\log(1/(1-\zeta))\). These statements hold over the true full radial rim and simultaneous anchor collisions, without a signed radial series interchange. The constants are coarse and do not change the numerical bracket.

Use \(\mathcal K\) for the original product of moving and moving--anchor chord powers with total weight 25, before the fixed-anchor factor \(1/8\). Denote by \(D_e\) the moving edge's chord length and \(z_e=1-D_e^2/4\in[0,1]\). The minimum spanning tree sectors, fixed-anchor separation, and normalized cap probability \(\Pr(|Y-Y_0|\le r)\le r^5\) for \(r\le1/4\) are as proved in the [full radial-rim theorem](K5_MIXED_CYCLE_FULL_RADIAL_RIM_AND_SPECTRAL_CONVERGENCE.md). The following argument retains how much volume the spanning tree assigns to a *selected* moving edge.

## A quadratic small-chord bound weighted by the full norm

Order each length-labeled spanning tree and assign each physical weight to the greatest-index edge on its tree path as before. Let \(\delta_j\) be the power-counting gap \(5j\) minus the sum of weights whose paths are contained in the prefix of \(j\) small tree edges. There are at most three small edges. For the original undamped weights, \(\delta_j\ge j\): an anchored component with \(k\) moving vertices has weights at most \(4,8,12\) for \(k=1,2,3\), and each free component has still larger gap per rank.

Fix a moving edge \(e\) and let \(r\) be the index of its largest tree-path edge. For all \(j\ge r\), the selected edge has both endpoints in one prefix component. Then:
* for \(j=1\) that component must be a free moving pair, so \(\delta_1\ge3\);
* for \(j=2\), \(\delta_2\ge2\), with equality possible only for the anchored 3+3+2 component at the first fixed anchor;
* for \(j=3\), \(\delta_3\ge3\).
Thus on the prefix range \(j\ge r\), every gap is at least two, and minimum two can occur at most once.

The dyadic annulus variables for small tree edges are \(n_1\ge\cdots\ge n_h\ge0\), increments \(m_j=n_j-n_{j+1}\). Their integrated majorant is a global prefactor times \(\prod_j2^{-\delta_jm_j}\). Since \(D_e\ge d_{f_r}>2^{-n_r}/8\), the event \(D_e\le t<1/4\) requires \(r\le h\) and \(n_r\ge M=\max(0,\lfloor\log_2[1/(8t)]\rfloor)\). Sum the geometric series with \(\sum_{j\ge r}m_j\ge M\). If every gap for \(j\ge r\) exceeds two, bound the event indicator by \(4^{\sum_{j\ge r}m_j-M}\) and sum the adjusted exponentials. If one gap equals two, sum that particular \(m_j\) first from its remaining threshold; its geometric sum is bounded by \((4/3)4^{-M}4^{\sum_{l\ge r,l\ne j}m_l}\). In both cases the total dyadic factor is at most \(8\cdot4^{-M}\), using \(h\le3\). The key is the absence of **two** gap-two terms, which would have introduced a logarithm into this sublevel estimate.

The tree and annulus prefactors can be bounded by \(2^{75}\) and the number of choices by \(2^{20}\), using original total exponent 25. Since \(4^{-M}\le256t^2\), this proves, for all \(t>0\),
\[
 \boxed{\ \int \mathcal K\,\mathbf1_{\{D_e\le t\}}\le 2^{106}\, t^2.\ }
\]
For \(t\ge1/4\) this also follows from the previous total norm bound \(\int\mathcal K<2^{100}\). This inequality includes the full original radial rim and integrates all sites and anchors.

## Undamped positive cutoff: sharp \(1/(K+1)\)

Let \(S_K\) be the exact original spherical integral with all three positive binomial series stopped at exponent \(K\), before any numerical approximation of the resulting finite charge contraction. For a moving edge with exponent \(a\in\{1/2,1\}\), its relative omitted tail satisfies
\[
 (1-z)^a\sum_{n>K}c_n^{(a)}z^n\le z^{K+1},
\]
because \(c_{n+K+1}^{(a)}\le c_n^{(a)}\). Telescoping products gives
\(0\le S-S_K\le \frac18\sum_e\int \mathcal K\, z_e^{K+1}\).
Since \(z_e^{K+1}\le e^{-(K+1)D_e^2/4}\), integrate the positive Laplace tail against the sublevel bound:
\[
 \int \mathcal K e^{-cD_e^2}
 =\int_0^\infty 2ct\,e^{-ct^2}\left(\int\mathcal K\,\mathbf1_{D_e\le t}\right)dt
 \le 2^{106}/c.
\]
Therefore
\[
 \boxed{\quad 0\le S-S_K\le \frac{2^{107}}{K+1}.\quad}
\]
For finite \(K\) the exact angular charge contraction contains finitely many site Fourier coefficients, each integrable over the true rim when weighted radially (bounded by the zeroth site coefficient). Hence **undamped** finite angular elimination is now a directly convergent complete approximation, without an auxiliary sequence of radii exclusions, and without interchanging a signed infinite series. This rate is far sharper than using a globally uniform positive damping error and then truncating it.

## Damping: logarithm is genuine

For \(\varepsilon=1-\zeta\), the relative loss of one factor is at most
\(\min(1,\varepsilon z_e/(1-z_e))\le\min(1,4\varepsilon/D_e^2)\).
Using the same sublevel bound, or splitting the chord range into \(D_e\le2\sqrt\varepsilon\) and dyadic shells above it, gives \(S-S_\zeta=O(\varepsilon[1+|\log\varepsilon|])\) globally. For an explicit bound with \(0<\varepsilon\le1/16\), the inner mass is \(\le4\cdot2^{106}\varepsilon\). On successive shells \(2^j(2\sqrt\varepsilon)<D_e\le2^{j+1}(2\sqrt\varepsilon)\) each contribution is at most \(16\cdot2^{106}\varepsilon\), and there are at most \(1+\tfrac12\log_2(1/\varepsilon)\) shells below chord length two. Multiply the sum over three edges by \(1/8\). For larger \(\varepsilon\), the total \(\int\mathcal K\) bound suffices.

Both rates are sharp in order, using a genuine positive physical region. Choose the two sites of anchor weight three at the first anchor, connected by a doubled-weight-two edge. In a tangent chart put these two sites on opposite fixed small directional balls at radius comparable to \(\ell\), away from each other by a distance comparable to \(\ell\); keep the third site in a fixed open ball away from that anchor and from the others. The relevant chord powers give \(\asymp\ell^{-8}\) on each two-site shell, and its volume is \(\asymp\ell^{10}\); all remaining factors are bounded above and below on the selected configurations. Taking a single shell with \(\ell\asymp K^{-1/2}\), the geometric weight-two tail fraction \(z_e^{K+1}\) is bounded below, proving \(S-S_K\ge c/K\). For damping use disjoint dyadic shells from a sufficiently large multiple of \(\sqrt\varepsilon\) up to a fixed small radius. On each one \(z_e\ge1/2\) and the corresponding relative loss \(x/(1+x)\), \(x=\varepsilon z_e/(1-z_e)\), is \(\ge c\varepsilon/\ell^2\). Each shell contributes \(\ge c'\varepsilon\), hence the logarithmic lower. The use of lower bounds on disjoint positive subsets makes both statements independent of cancellations in any spectral representation.

This is an end-to-end complete-domain convergence theorem with optimal orders, not a new close numerical bound: the explicit \(2^{107}\) is deliberately massive and only qualitative as a practical cutoff budget. The independent full numerical bracket is unchanged.
