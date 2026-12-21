# Actual physical near-unity DN positivity from ratio two

In the same two physical labels and oriented compensated finite marker observable as [MIXED_EAR_DN_TUNED_PAIRED_PRIMITIVE_MODERATE.md](MIXED_EAR_DN_TUNED_PAIRED_PRIMITIVE_MODERATE.md), for \(\Delta\in[.99,1.01]\) and the entire exact tuner bracket \(a=-\gamma\in[.50,.68]\), the oriented density is strictly positive for all \(w\ge2\). In the new closed interval \(w\in[2,20/9]\), the physical margin is
\[
w^2 xF_{\rm DN}>(8/189)(3/1000)\Delta .
\]
The same holds on a positive compact near-unity old0 band at its common tuner for \(|x_1|\ge2\max x\). This is a finite-ratio statement and does not certify \(w=1\) or count zeros.

## New comparison: keep the exact radial complement of the mixed pin loss

Use \(\epsilon=1/w\in[9/20,1/2]\) and the previous paired primitive proof (including its reflected tanh ratio \(1+.18/\mu\)). The latter still holds: the first tanh evaluation is now at least \(\tanh(2/1.01)>.96\), while the second is \(<.77\), giving \(.19\times .99>.18\). Its exponent attenuation \(2(1-\epsilon\rho)/(1-\rho/\epsilon)\) is at least \(12/5\) because \(\rho\ge(33/67)^3\), \(\epsilon\le1/2\), and the same monotonicity argument applies. The bad primitive angular \(I\) uses \(\mu\le 1-3\theta\), \(\epsilon\le1/2\), and otherwise exactly the former rational bounds; its upper is .507230. Restrict the core's positive primitive to the central band \(\theta\in[1/3,2/3]\) as before, so no reflected favorable term is double counted.

For the adverse primitive, the common shape upper is \(\mathcal A_0+d_+\). The exact marginal supplies \(\mathcal A_0(b)=E[1-e^{-bXZ_1}]\), where \(X,Z_1\) are the independent positive laws in the earlier exact mixed native scale note. Integrate that entire nonnegative part in the Gamma radial variable before bounding: with \(\beta=1+\epsilon^2+(12/5)R\), the factor \(E_\lambda[\lambda^{3/2}e^{-(\beta-1)\lambda}\mathcal A_0(\lambda(1-R))]\) is exactly
\[
\frac1{\sqrt\pi}\,\left(\beta^{-2}-E_{X,Z_1}[\beta+(1-R)XZ_1]^{-2}\right).
\]
Thus the base term \(J_0\) in the paired moderate adverse sum is replaced by \(J_0-\mathcal C\), with
\[
J_0=\mathbb E_{R_0\sim{\rm Beta}(1,5)}(481/400+(12/5)R_0)^{-2},\quad
\mathcal C=\mathbb E_{R_0,X,Z_1}(5/4+(12/5)R_0+(1-R_0)XZ_1)^{-2}.
\]
The different constants are the two respective lower and upper radial rates in the entire interval. For a directed lower of \(\mathcal C\), use \(Z_1=(y/(1-y))^2\), transformed density \(4y^2/(\pi(y^2+(1-y)^2)^2)\), exact polynomial rectangle masses for \(X\) and \(R_0\), and 48 cells each in \(X,y,R_0\) (drop the last \(y\) cell only). The denominator upper uses \(\beta\) at upper rectangle \(R_0\) and \(1-R_0\) at lower \(R_0\). This yields \(\mathcal C>.146\) without discarding the dependence on \(R_0\); it is an auxiliary nonnegative radial-complement integral, not a factorization of the shape covariance.

The remaining \(d_+\) moments and radial bounds are as in the previous proof, with \(J_j=E_{\mathrm{Beta}(1,5+2j)}(481/400+(12/5)R_j)^{-2j-2}\), \((2\epsilon)^{2j}\le1\). Exact rational covariance moment comparisons now run through \(j=20\), with \(\mu_{P,20}<1/200\). In the \(j\ge21\) upper tail use \(J_j\le(400/481)^{2j+2}\). In the lower-shape tail \(d_-\) times positive ear, the geometric ratio is at most \(4/5\), and the radial rate is at least \(1/4\). This gives the tail \(\Delta/200\sum_{j\ge21}[8+23(j+1)](16/25)^j\), since the derivative coefficient is bounded by \(4\sqrt\pi<8\), and the primitive coefficient by \(40/\sqrt\pi<23\). The adverse replay strictly bounds the combined error by \((37/1000)\Delta\).

## Positive core

Keep the previous actual finite tanh positive-core construction, now using \(\epsilon\le1/2\) and the central primitive band above. Include the first already verified even shape difference: \(\mathcal A\ge\mathcal A_0+(13/200)h^2-d_-(h)\) since \(\mu_{E,1}-\mu_{P,1}=13/100\). Here \(h=2\epsilon b\ge(9/10)b\). Therefore add \((1053/20000)b^2\) to the positive shape lower on each core rectangle, using its lower \(b\) endpoint. Again use the correctly oriented \(F=1+a(1/2-\theta)\). The directed core gives \(>(40/1000)\Delta\); subtracting the two adverse parts closes the strict bound.

The two companion standalone Node.js replays require no files or packages. They use the same checked scalar arithmetic as the preceding proof and evaluate the finite physical widths, not a limit. Invoke each script with Node; its rational inequality guards must exit successfully.
