# Explicit complex disk and Taylor remainder for the logarithmic coefficient

For the same protected ray let \(F(v)=A(v)+B(v)\log(1/v)\), as in the [convergent germ proof](CONVERGENT_LOG_GERM.md). The checker below gives holomorphy of \(B\) on a neighborhood of the closed disk \(|v|\le1/16\), together with \(|B(v)|<4\cdot10^{25}\) on that disk. This is **not** a bound or a disk of holomorphy for \(A\) or the full amplitude. In particular, it cannot determine the sign of \(F(1/33)\).

In the straightened coordinates use \(t=d\) as local residue variable and write \(r=t-b_0v\). The residue circle \(|t|=b_0/800\) and \(|v|\le1/16\) give \(|r|/b_0\le51/800\). With \(z_j=rs_j\), each \(s_j\ge0\) and \(\sum s_j=1\), the exact determinant bounds prove that the inverse maps the complex coordinate box \(|y_i|\le1/8\) strictly into itself and is uniformly contractive. The scaled per-coordinate errors satisfy \(E<.481\) and the derivative contribution \(G<.306\). The shear \(a-251d\) is within \(.57 a_*\) of \(a_*\); adding back \(251t\) increases the relative error by less than \(251/800\), so \(a\) is uniformly nonzero on the residue contours. Strict inequalities and compactness preserve the same branch in a neighborhood of the closed disk. Angular integration and the contour formula therefore give holomorphic \(B\).

The numerator bound retains its individual angular simplex factors; the resulting Dirichlet moments, inverse-Jacobian determinant bound and radius give \(|B|<4\cdot10^{25}\) exactly. Since \((1/33)/(1/16)=16/33\) and \(\log33<4\), Cauchy's bound on the Taylor series gives
\[
\left|\left(B(1/33)-\sum_{j=0}^{103}[v^j]B\,33^{-j}\right)\log33\right|<10^{-6}.
\]
This controls the discarded terms only; it does not assert that the degree-103 coefficients have been evaluated.

Replay the separately valid smaller \(1/22\) determinant disk and exact vertex-crossing calculations with `python check-sheared-determinants.py AFFINE_JSON`. Replay the sharper bound with `python check-angular-log-truncation.py AFFINE_JSON LAYER_MANIFEST_JSON` and the authenticated signed layers on standard input. The four exact negative-real determinant-crossing candidates from the vertex calculation are not claimed to be actual singularities of the angular-integrated \(B\).
