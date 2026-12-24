# The canonical angular fold agrees with the previously joined older minimum

The new finite-to-deep angular atlas and the [older elliptic continuation](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/4b214cff63d635f4653ed0531a62e7a29c864e6c/explore/ht-frontiers/four_terminal_bridge/older_minimum_elliptic_tube_099615.md) describe the same ordinary physical real minimum component. The new result independently links the directly evaluated angular and deep Watson descriptions to this existing component; it does not produce an additional component or a first proof of the older endpoint theorem.

## Ordinary physical source identity

Both constructions use \(z=1/b,\ k=t/(1+t),\ q=(1+z)k\) and the same ordinary phase \(\xi\). Read the immutable old tube verifier up to, but excluding, the moment-transport function `transf`. This executes only its original exact symbolic physical source jets with the asserted rational source identity, not its long numerical fence. In the common variables \((x,z,k)\), compare its four signed \(U_j\) polynomial dictionaries coefficient by coefficient with the pinned angular input. All four agree, with exact term counts 107, 105, 85 and 56. No data fitting or finite point test is used.

The ordinary angular kernel, up to the unnormalized beta factor \(\pi\), is
\[
\int_0^1\frac{dx}{\pi\sqrt{x(1-x)}(1-qx)^{3/2}}\int_0^1 e^{\xi x s}
  \sum_{j=0}^3 U_j(x,z,k)(\xi s)^j\,ds .
\]
In the old verifier the power moments \(x^{i+n+m+l}\), the averaging denominator \(j+m+l+1\), and the unnormalized elliptic beta moments expand this same kernel. Its additional weight \(\exp(-\Lambda\xi)\) is strictly positive. Multiplying by that weight or the fixed positive normalization does not change the equations \(H=H_\xi=0\), nor the strict phase curvature sign at their common zero.

## Exact common zero

The new atlas certifies a unique ordinary fold in the full canonical wall-44 box at \(\eta=5868419/26100000\). Map that entire box, not only its center, by \(k=(1-\eta(1-z))/2\), evaluating the old affine-plus-polynomial centers at the **corresponding** \(K=(2k-k_a-k_b)/(k_b-k_a)\), where \(k_{a,b}=t_{a,b}/(1+t_{a,b})\) for \(t_a=.9935,t_b=.99615\). Exact rational interval Horner evaluation gives \(-1<K<1\), and deviations strictly below \(10^{-6}\) in \(z\) and \(10^{-4}\) in \(\xi\). The old proved fence radii are \(4\cdot10^{-6}\) and \(.025\), respectively. Its unique actual fold at each fixed physical \(t\) therefore includes the canonical root at its own physical \(t\). Nonsingularity and uniqueness identify the same real-analytic germ and hence the same connected component.

As a consequence, the earlier [quantified endpoint continuation and monotone pin projection](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/c6c584097745c975b23ac24d92acf9586d76db90/explore/ht-frontiers/four_terminal_bridge/older_minimum_global_ratio_monotonicity.md) applies to this component. It approaches the endpoint \(t\to1,\ z\to1,\ \xi\to-\infty\). The [older elliptic finite-part rail](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/c6c584097745c975b23ac24d92acf9586d76db90/explore/mixed-four-terminal/small-h-quantified-pin-inverse.md) also identifies the limit of the present \(\epsilon=\eta-1/6\). There \(\alpha=1-z\), \(D_{\mathrm{pin}}=\eta\), and \(0<F(\alpha,D_{\mathrm{pin}},\gamma)<\alpha/2\). In the small-\(\alpha\) limit the complementary elliptic parameter tends to zero and \(\gamma\to0\); the pinned polynomial becomes \(F(0,D_{\mathrm{pin}},0)=1-4D_{\mathrm{pin}}-12D_{\mathrm{pin}}^2\). Its only zero on the certified rail is \(D_{\mathrm{pin}}=1/6\). Thus this component approaches \(\epsilon\to0^+\) in the earlier endpoint chart. This conclusion uses the **older quantified endpoint theorem after the new exact matching**, not an extrapolation of the new finite angular atlas and not a direct uniform Watson-box continuation to \(\epsilon=0\).

The [local two/one/zero unfolding of the new finite strip](UNIFORM_LOCAL_UNFOLDING_ON_CANONICAL_NEGATIVE_FOLD.md) and the independent complete real-root census at the actual deep anchor remain separate, scoped results.

## Short exact replay

Run `python check_canonical_wall44_older_component_identity.py OLD_PUBLIC_VERIFIER SCALED_U CANONICAL_SEED_TABLE`. Use the immutable [old verifier](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/4b214cff63d635f4653ed0531a62e7a29c864e6c/explore/ht-frontiers/four_terminal_bridge/older_minimum_elliptic_tube_099615_replay.py), normalized to one trailing LF. The program authenticates all three inputs and emits only two exact success markers. The signed-source array and canonical table are not redistributed here.
