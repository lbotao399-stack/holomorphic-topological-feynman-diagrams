# Even-ray Darboux correction and a uniform angular-to-tube Taylor majorant

Canonical mixed \(K_5\), true moved angular deficit \(D(T,d)=e^{-T-d/2}(1-J)\). The claims below concern the angular kernel and its integration over a specified small physical collision tube only, not the full undamped period or the analyticity of the geometric radius dependence.

## 1. Explicit next even Darboux term for lower slopes

Fix \(0<\kappa<1/3\) and put \(d=\kappa T\), \(R_{\rm e}=4\pi/(1+\kappa)\), \(d_3=\kappa R_{\rm e}\in(0,\pi)\), \(B_3=2\pi-d_3\). Near the first genuine upper singularity of the even finite part, \(T=iR_{\rm e}\), use \(s=1-T/(iR_{\rm e})\). Its exact half-power germ is
\[
 \pi\sqrt{\sin(2\pi s)\sin(d_3+B_3s)}
   =H s^{1/2}\left(1+\frac{B_3\cot d_3}{2}s+O(s^2)\right),
 \qquad H=\pi\sqrt{2\pi\sin d_3}.
\]
Indeed the earlier continuation identifies the entire even germ with the real true \(D_{\rm sing}=i\pi P\) on the incoming imaginary segment at this second \(b=0\) point. On that segment the two separately continued sinh roots in \(P\) have product phase \(-i\); their squared product is the displayed product of sines. Equality on the segment determines the local analytic half-power factor.

By the conjugate lower endpoint, and the exact binomial coefficient transfer (or Hankel jump with remainder \(O(s^{5/2})\)), the nonzero even Taylor coefficients satisfy
\[
 [T^n]A_{\rm e}(T)
 =-\frac{H}{\sqrt\pi}\cos(n\pi/2)\,R_{\rm e}^{-n}n^{-3/2}
  \left[1+\frac{\frac38-\frac34B_3\cot d_3}{n}+O(n^{-2})\right]
 \quad(n\ {\rm even}).
\]
Odd coefficients vanish by definition. A slit radius strictly between \(R_{\rm e}\) and the next distinct parameter collision exists for every fixed slope in the open class, so the local jump error gives \(O(R_{\rm e}^{-n}n^{-7/2})\) and the outer contour is exponentially smaller. The \(3/8\) is the finite-\(n\) correction to the leading gamma ratio for exponent \(1/2\); the \(s^{3/2}\) term contributes the relative factor \(-3B_3\cot(d_3)/4\).
At \(\kappa=1/5\) this gives \(R_{\rm e}=10\pi/3\), \(H/\sqrt\pi=\pi\,3^{1/4}\), and correction \(3/8+\pi/\sqrt3\).

The relative \(1/n\) coefficient is unbounded toward \(\kappa=0\) and \(\kappa=1/3\), because \(\cot d_3\) diverges at the two shape transitions; the leading amplitude \(H\) also vanishes there. In particular this fixed-direction two-term Darboux expansion is not a uniform relative approximation over the tubes that contain the endpoint directions. The uniform small-collision estimate below uses the analytic integral representation instead, not the nearest singularities.

## 2. Uniform analytic angular bounds at physical collision

Fix any direction \(\kappa=d/T\in[0,1]\). For complex \(T\) in the disk \(|T|\le1/32\) put
\[
 b=1-e^{-(1+\kappa)T},\qquad
 \lambda=\frac{1-e^{-2\kappa T}}{1-e^{-(1+\kappa)T}},\qquad
 \lambda_0=\frac{2\kappa}{1+\kappa}.
\]
Use \(\lambda=0\) when \(\kappa=0\), and the continuous values at \(T=0\).
Write \(f(z)=(1-e^{-z})/z=\int_0^1e^{-tz}dt\). For \(|z|\le1/16\), \(|f(z)-1|<1/8\) and \(|f(z)|\le16/15\), by the elementary exponential geometric majorant. Therefore
\[
 |b|\le1/15,\quad
 |\lambda/\lambda_0-1|\le2/7\ (\lambda_0>0),\quad
 \Re\lambda\ge5\lambda_0/7,\quad |\lambda|\le4/3 .
\]
The earlier angular decomposition \(1-J=A(b,\lambda)+B(b,\lambda)\log(1/b)\) extends to these parameters; \(\Re\lambda\ge0\) fixes the inner square-root branch, and all series estimates below are absolute.

For an explicit bound, use the exact \(u\)-split at \(4b,1/2\), originally for real positive \(b\), and its analytic expression thereafter. On the inner rescaled piece \(u=bw,\ 0\le w\le4\), the absolute angular ratio \(|\sqrt{w(w+\lambda)}/(w+1)|\le1\) and \(|(1+bw)^{-3/2}|<2\); the contribution to \(A\) is therefore at most \(8/15\).
In the middle/far expansion the coefficients of
\(\sqrt{1+\lambda z}/(1+z)\) have magnitude \(\le2(4/3)^n\) at degree \(n\), by the absolutely summable square-root binomial coefficients, and those of \((1+u)^{-3/2}\) have magnitude \(\le k+1\) at degree \(k\).
These give the following direct endpoint-sum estimates (all prefactors include the integral's factor \(1/2\)):

- Far piece from \(1/2\) to infinity: at most \(16/37\), using the geometric ratio \(8/45\) and integral mass at most one after the factor \(1/2\).
- Middle nonlog upper-end terms: at most \(16/37\), by the same \(8/45\) ratio and \(\sum(k+1)2^{-k}=4\).
- Middle nonlog lower-end terms: at most \(30/121\), using
  \(2|b|/(1-4|b|)^2\); the evaluated endpoint power is
  \(b^n(4b)^{k-n+1}\), with integer denominator of absolute value at least one.
- Middle log's finite constant \(-\log8\) multiplies \(B\), whose absolute bound is
  \(\sum_{n\ge1}n(4/45)^n=180/1681<1/8\).

The four terms plus \(3(180/1681)\) sum to less than 2. Hence \(|A|<2\), \(|B|<1/8\) uniformly. This proves a common analytic majorant despite direction-endpoint changes of distant complex singularities.

In the moved decomposition
\[
 D(T,\kappa T)=\widetilde A_\kappa(T)+C_\kappa(T)\log(1/T)
\]
the moving exponential has modulus \(\le64/61\), and
\(|\log(T/b)|\le\log2+1/7<2\) from \(b/T=(1+\kappa)f((1+\kappa)T)\).
Consequently \(|\widetilde A_\kappa|<3\) and \(|C_\kappa|<1/6\) on the common complex disk. If both analytic functions are truncated after degree \(N\), Cauchy's estimate gives the pointwise physical remainder
\[
 \big|\text{angular error}\big|
 \le \left(3+\frac{\log(1/T)}6\right)
       \frac{(32T)^{N+1}}{1-32T}\qquad (0<T<1/32),
\]
with exact angular direction \(\kappa=d/T\), including both boundary directions. The coefficient functions in direction are continuous by dominated convergence in the split formulas.

## 3. Integration over a real collision tube

For the equal hyperbolic disks of radius \(\delta\le1/128\), actual physical \(T=h_{xy}+h_{xu}\le2\delta\), and their exact area is
\(A_\delta=2\pi(\cosh\delta-1)\). The true site-profile product is bounded by \(e^{7\delta}W_0(x)\) from the unit Busemann Lipschitz property and the sums of the moving-site exponents. The moving exponential is already part of \(D\), so it is not counted again. Here \(I_0=\int W_0 dA_x\) is the already established finite diagonal mass. The function
\(T^{N+1}(3+\log(1/T)/6)/(1-32T)\) increases on this interval: the derivative of the first product is positive and the reciprocal denominator increases. Hence the absolute error of integrating the first \(N\) angular Taylor terms, evaluated at the actual tube distances with their actual angular directions, is at most
\[
 128\sqrt\pi I_0 e^{7\delta} A_\delta^2
 \left(3+\frac{\log(1/(2\delta))}{6}\right)
        \frac{(64\delta)^{N+1}}{1-64\delta}.
\]
For unequal centered disks, replace \(2\delta\) throughout the pointwise part by the sum of both radii, \(A_\delta^2\) by their area product, and \(e^{7\delta}\) by \(e^{(7/2)(\delta_y+\delta_u)}\). The proof is uniform in aspect, in particular near collapse of either disk. This quantitatively permits termwise integration of the absolutely convergent angular expansion over these real small tubes; it does not separately expand the geometric distances and weights as functions of \(\delta\), or infer a global period enclosure.

