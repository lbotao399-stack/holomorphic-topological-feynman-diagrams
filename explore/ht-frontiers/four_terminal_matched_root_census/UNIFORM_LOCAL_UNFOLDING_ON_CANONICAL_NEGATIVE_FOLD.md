# Uniform local unfolding of the completed negative fold branch

Let \(I=[49/240,115921/500000]\) and write the [certified branch](CANONICAL_FINITE_TO_DEEP_NEGATIVE_FOLD_CONNECTION.md) as \((\delta_*(\eta),\xi_*(\eta))\), \(\eta\in I\). All partial derivatives below hold \(\eta\) fixed. On the branch \(H=H_\xi=0\), \(H_\delta=-D>0\), and \(H_{\xi\xi}>0\). The chart is real analytic near the compact branch, and the original physical normalization is positive. The ratio \(H_\delta/H_{\xi\xi}\) at a double zero is independent of that normalization.

Because \(H_{\xi\xi}>0\) on the branch, the implicit-function theorem gives the unique nearby critical phase \(\xi_c(\eta,\delta)\), with \(H_\xi(\eta,\delta,\xi_c)=0\) and \(\xi_c(\eta,\delta_*)=\xi_*\). Compactness and uniqueness on overlaps give one common, possibly small, parameter and phase neighborhood, including one-sided neighborhoods at the endpoints in \(\eta\). In particular \(H_{\xi\xi}\) stays positive there. If \(h(\eta,\delta)=H(\eta,\delta,\xi_c)\), then \(h(\eta,\delta_*)=0\) and \(h_\delta=H_\delta\) at the critical phase. Shrinking uniformly if needed, set
\[
 a(\eta,\delta)=\int_0^1 h_\delta\big(\eta,\delta_*+s(\delta-\delta_*)\big)\,ds>0,\qquad
 b(\eta,\delta,y)=\int_0^1(1-s)H_{\xi\xi}(\eta,\delta,\xi_c+sy)\,ds>0.
\]
The exact local identity with \(y=\xi-\xi_c\) is
\[
 H=a(\eta,\delta)(\delta-\delta_*)+b(\eta,\delta,y)y^2 .
\]
Consequently \(u=y\sqrt{b}\) and \(\sigma=a(\eta,\delta)(\delta-\delta_*)\) give the local normal form \(H=u^2+\sigma\). Both are valid local coordinates, with uniform inverse neighborhoods after shrinking by compactness: at the zero section \(u_y=\sqrt{H_{\xi\xi}/2}>0\), \(\sigma_\delta=H_\delta>0\), and the two continuous lower bounds are positive on \(I\). Equivalently one can choose a common small phase interval about \(\xi_c\) on which \(u\) is strictly increasing and its image contains a common neighborhood of zero, then shrink the \(\delta\)-width so that \(\sqrt{|\sigma|}\) lies in that image.

Thus for \(\delta<\delta_*\) there are exactly two nearby negative phase roots, both simple; at equality exactly one nearby root of multiplicity two; and for \(\delta>\delta_*\) no nearby root. These roots are negative because the full compact branch is bounded strictly below phase zero and the neighborhood can be shrunk uniformly. For \(r=\delta_*(\eta)-\delta>0\) the split is
\[
 \xi_\pm(\eta,\delta)
 =\xi_*(\eta)\ \pm
 \sqrt{\frac{2H_\delta}{H_{\xi\xi}}(\eta,\delta_*(\eta),\xi_*(\eta))}\,\sqrt r+O(r)
 =\xi_*(\eta)\ \pm
 \sqrt{\frac{-2D}{H_{\xi\xi}}(\eta,\delta_*(\eta),\xi_*(\eta))}\,\sqrt r+O(r).
\]
The displayed coefficient is strictly positive; the minus sign labels the lower phase. The error is uniform in \(\eta\): \(\xi_c-\xi_*=O(r)\), \(a=a_*+O(r)\), and the inverse of \(u=y\sqrt b\) has \(y=u/\sqrt{b_*}+O(u^2+r|u|)\), with derivatives bounded on a smaller compact tube. Since \(t=(1-\eta\delta)/(1+\eta\delta)\) is strictly decreasing in \(\delta\) at fixed \(\eta>0\), the pair exists on the higher-\(t\) side in that fixed-\(\eta\) slice. No explicit uniform width is claimed, nor any count outside this local tube, any all-real census, or any continuation to \(\epsilon=0\).
