# Optional positive wrapped-Cauchy refinement of the azimuth correlation

The canonical K5 positive cube has a further directed whole physical finite loss upper:
\[
 K=100:\ 2.683439711,\quad
 K=128:\ 2.121883396,\quad
 K=256:\ 1.101499090,\quad
 K=512:\ .574424166,\quad
 K=768:\ .396951891,\quad
 K=1000:\ .314201457 .
\]
Compared to the preceding Fourier peak proof, this is a minor additional bound on cells where the two heights are small or moderate; all cut, high-kappa, rim, and arithmetic conventions remain unchanged.

Let \(q=v(r)v(s)\) from the prior Fourier law. The difference density has *complex* Fourier coefficients of the form \(q^n c_{n\bmod4}\), with
\[
 c_0=1,\ c_2=0,\ c_1=(1+r)(1+s)/4,\ c_3=(1-r)(1-s)/4
\]
for nonnegative n (negative n is conjugate symmetry, not the same residue rule). The Gaussian angular attenuation \(e^{-X(1-\cos\phi)/2}\) has nonnegative Fourier coefficients: expand \(e^{(X/4)e^{i\phi}}e^{(X/4)e^{-i\phi}}\) in two positive power series. Hence it is an upper comparison to replace both odd coefficients by \(A\ge c_1\ge c_3\). In cells with \(A\le1/2\), the resulting density is the positive mixture of the usual circle Poisson densities of radius \(q\), shifted by \(0,\pi/2,\pi,3\pi/2\), with respective weights \((1+2A)/4,1/4,(1-2A)/4,1/4\). The exact inverse discrete Fourier transform gives these weights, and their positivity is the reason to omit this refinement when \(A>1/2\).

For a central arc \(|\phi|\le h\le\pi/2\), the zero-shifted law has mass at most one; the opposite-shifted Poisson factor is at most one throughout the arc (normalized against uniform circle measure), and either quarter-shifted factor is at most \(1/\cos h\). The latter upper follows from \((1-2q c+q^2)^2-(1-q^2)^2(1-c^2)=[2q-c(1+q^2)]^2\), with \(c=\cos(\phi-\pi/2)\) or its signed counterpart and \(|c|\le\sin h\). Thus the full mixture's central mass is at most
\[
 C=\min\!\left(1,\ \frac{1+2A}{4}
      +\frac{1-2A}{4}\frac h\pi+\frac{h}{2\pi\cos h}\right).
\]
Its Gaussian comparison is at most \(C+(1-C)\exp[-X(1-\cos h)/2]\). For interval evaluation take \(A=(1+r_{\rm hi})(1+s_{\rm hi})/4\) upper and rearrange the first two terms as \((1+h/\pi)/4 +(A/2)(1-h/\pi)\) so they are increasing in A. The checker takes the minimum with the previous exact cross-density peak bounds and evaluates \(h=\pi/8,\pi/6,\pi/4\) with algebraic cosine bounds. It never integrates a signed Fourier expansion directly.


[Directed replay](k5_mixed_cycle_wrapped_cauchy_azimuth_majorant.cjs).
