# A sharper full P+Q upper by retaining the axial Lorentzian

This is a full-domain bound for the positive mixed K5 primitive sum, not an exact evaluation of that sum. It strengthens K5_MIXED_CYCLE_FULL_TRANSVERSE_MIN_UPPER.md by retaining axial contrast when bounding the quartic angle, then integrating the resulting axial convolution exactly.

Let x,y denote the two axial positions, \(\rho,\sigma>0\) their transverse radii, \(z=x-y\), \(M=\max(\rho,\sigma)\), \(m=\min(\rho,\sigma)\). The angle radius endpoints satisfy \(A^2=z^2+(M-m)^2,\ B^2=z^2+(M+m)^2\), so \(A+B\ge 2\sqrt{M^2+z^2}\): after squaring, the needed square-root comparison follows from
\[
 (M^2+z^2+m^2)^2-4M^2m^2-(M^2+z^2-m^2)^2=4m^2z^2\ge0.
\]
The previous beta/AM–GM estimate \(F_s\le\pi(B-A)^2/8\), using \(s\ge B\), now becomes
\[
        F_s\le\frac{\pi}{2}\,m^2\frac{M^2}{M^2+z^2},
\]
by \(B^2-A^2=4\rho\sigma\). It applies to both perimeter terms with the same axial contrast. The extra factor is retained in the actual positive upper majorant.

## Exact conditional axial Lorentzian average

Write \(\phi_\rho(x)=1/[(x^2+\rho^2)((x-1)^2+\rho^2)]\), and \(A_\rho=2\pi/[\rho(1+4\rho^2)]\). The z-site axial weight with one squared anchor denominator can be symmetrized about 1/2, since \(\phi_\rho\) is symmetric and the retained Lorentzian is even in x−y. Its symmetrized weight is \(-\partial_\sigma\phi_\sigma/(4\sigma)\), of integral \(-A'_\sigma/(4\sigma)\).

For k≥0 the Fourier transform of \(\phi_\rho\), with sign \(e^{ikx}\), is
\[
 \widehat\phi_\rho(k)=A_\rho e^{-\rho k+ik/2}
       [\cos(k/2)+2\rho\sin(k/2)] .
\]
This follows directly by decomposing \(\phi_\rho\) into \((2x+1)/(x^2+\rho^2)\) and \((3-2x)/((x-1)^2+\rho^2)\), both divided by \(1+4\rho^2\), and using the Cauchy transform. The even difference kernel has transform \(\pi M e^{-M|k|}\). Put \(S=\rho+\sigma\), \(L=M+S\), \(\mathcal D=L(L^2+1)\), and \(\mathcal Q=2(L^2+SL+2\rho\sigma)+1\). Integrating the elementary product of the two trigonometric factors against \(e^{-Lk}\) gives the normalized axial expectation for two unsquared weights:
\[
 R=\frac{M\,\mathcal Q}{2\mathcal D}.
\]
To obtain the original squared weight, differentiate at **fixed M**, then set \(M=\max(\rho,\sigma)\):
\[
 R_\psi=R-\frac{\partial_\sigma R}{1/\sigma+8\sigma/(1+4\sigma^2)}
 =\frac{M\,T}{2\mathcal D^2\mathcal L},
\]
where
\[
 \mathcal L=1+12\sigma^2,\quad W=\sigma(1+4\sigma^2),\quad
 T=\mathcal Q\mathcal D\mathcal L
       -(\mathcal Q_\sigma\mathcal D-\mathcal Q\mathcal D_\sigma)W,
\quad
 \mathcal Q_\sigma=6L+2S+4\rho,\quad \mathcal D_\sigma=3L^2+1 .
\]
Differentiation belongs inside the absolutely convergent Fourier convolution for positive fixed radii; equivalently it follows by directly differentiating the two unsquared axial factors.

## Verified rational envelope and exact transverse corrections

For both radius orderings the rational axial expectation is bounded by its large-common-radius limit:
\[
 R_\psi\le R_\infty
  =\frac{M[3(L^2+SL+2\rho\sigma)L+2\sigma^2(L+3\rho)]}{3L^4}.
\]
This is not inferred from numerical monotonicity. Write \(\mathcal H=3(L^2+SL+2\rho\sigma)L+2\sigma^2(L+3\rho)\). The cleared polynomial
\(2\mathcal H\mathcal D^2\mathcal L-3L^4 T\)
has 22 nonzero nonnegative coefficients under \(\rho=X+Y,\sigma=X,M=X+Y\), and 24 under the swapped substitution. The exactly executable companion k5_mixed_cycle_lorentzian_upper_certificate.cjs verifies all coefficients via finite integer monomial arithmetic.

Set \(k=m/M\in[0,1]\). The same rational certificate gives
\[
 R_\infty\le
 \begin{cases}
 3/4-k^2/15,&\rho\ge\sigma,\\
 5/6-2k^2/13,&\sigma\ge\rho.
 \end{cases}
\]
For example the first cleared difference is \(k^2(108+216k-153k^2-96k^3-12k^4)\), positive after bounding the bracket below by \(108-45k\); the second is \(k^2(1062-60k-669k^2-288k^3-36k^4)\), with bracket at least 9. All denominators cleared are positive.

The previous transverse-min upper measure has masses \(\pi^{5/2}(\pi^2/4-1/2)\) and \(\pi^{5/2}/2\) in regions \(\rho\ge\sigma\) and \(\sigma\ge\rho\), respectively. Their \(k^2\)-weighted masses are, exactly,
\[
 \pi^{5/2}(\pi^2/2-9/2),\qquad
 \pi^{5/2}(49/18-\pi^2/4).
\]
For transparent elementary checks, first integrate ρ: the corresponding factors are
\[
 \int_\sigma^\infty\frac{\sigma^4}{\rho^2(1+4\rho^2)}\,d\rho
   =\sigma^3-\sigma^4(\pi-2\arctan2\sigma),\qquad
 \frac1{\sigma^2}\int_0^\sigma\frac{\rho^4}{1+4\rho^2}\,d\rho
   =\frac{\sigma}{12}-\frac1{16\sigma}+\frac{\arctan2\sigma}{32\sigma^2}.
\]
With \(x=2\sigma\), \(T_x=\pi/2-\arctan x\), the first normalized integral is
\(\int_0^\infty [1/(x^2(1+x^2))+2/(1+x^2)^2](x^3-x^4T_x)\,dx\).
An integration by parts on its T term uses primitive \(3x-4\arctan x+x/(1+x^2)\); the integrated boundary at infinity is 3, and the remaining integral is \(\pi^2/2-3/2\). The second normalized integral replaces the final bracket by \(x/3-1/x+\arctan(x)/x^2\). Integrating by parts on its arctangent term uses primitive \(-1/(3x^3)-1/x-2\arctan x-x/(1+x^2)\); with remaining primitive \(-11/[6(1+x^2)]+1/(3x^2)+(\arctan x)^2\), the combined endpoint limits are \(-\pi^2/4\) and \(-49/18\). The cancellations are taken before the endpoint limits.

Combining the two regions gives
\[
 \boxed{19<P+Q<
 \pi^{5/2}\left(\frac{601\pi^2}{3120}-\frac{361}{4680}\right)<32.}
\]
The middle expression is about 31.90847486; the final rational inequality follows from \(\pi<355/113,\sqrt\pi<177246/100000\) and is checked in the companion script. There is no omitted tail or integration of the full original mixed scalar. This improves the full certified width to below 13 without interval enumeration.
