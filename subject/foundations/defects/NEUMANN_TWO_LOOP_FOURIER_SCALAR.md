# Elementary radial Fourier kernel and an independent check of its sign

For \(u>0\), write \(r=|A-u|\), \(t=A+u\), \(\alpha=\operatorname{sgn}(A-u)\), \(d=t^2-r^2=4Au>0\). Away from \(u=A\), the radial kernel in [the Fourier Ward identity](NEUMANN_TWO_LOOP_FOURIER_WARD.md) is elementary:
\[
k_A(u)=\frac23(1-\alpha)
+\frac2d\left[
\alpha t^2\left(1-\frac r{\sqrt d}\arctan\frac{\sqrt d}{r}\right)
-r^2\left(\frac t{\sqrt d}\operatorname{artanh}\frac{\sqrt d}{t}-1\right)
\right].
\]
Extend by oddness and set \(k_A(0)=0\). Its value at the isolated point \(u=A\) is immaterial to the Fourier integral; the defining radial integral there gives \(-1/3\).

For a derivation let \(f=(A-u)/\sqrt{(A-u)^2+s}\) and \(g=(A+u)/\sqrt{(A+u)^2+s}\). The radial integrand is \(-(f+g)^2(f'-g')\) with derivatives in s. Integrate the polynomial total-derivative part to obtain \(\frac23(1-\alpha)\) and two remaining scalar terms
\[
\alpha r t^2 I(r,t)-t r^2 I(t,r),\qquad
 I(r,t)=\int_0^\infty\frac{ds}{(s+r^2)^{3/2}(s+t^2)}.
\]
With \(z=\sqrt{s+r^2}\), this is \(2\int_r^\infty [z^2(z^2+t^2-r^2)]^{-1}dz\). The partial fractions give the arctangent for \(I(r,t)\) and the hyperbolic arctangent for \(I(t,r)\). This is independent of the Taylor expansion used to prove the \(u^{-2}\) tail.

The script compares the formula to nine direct radial quadratures, and estimates the scalar Fourier integral by using the explicitly known leading tail after \(u/A=80\). The printed scalar amplitudes are illustrative numerical values (the replaced tail is \(O(u^{-4})\)); they are not interval-certified. In particular the computed sign at \(pA=0.24\) is already negative, and the normalized small-\(pA\) ratio approaches the analytically proven \(-32\pi/105\).


## Large projected momentum

At \(u=A\) the two one-sided values of the scalar kernel are \(k_A(A^-)=2\) and \(k_A(A^+)=-2/3\), as follows directly from the elementary formula by \(r\downarrow0\). By oddness the jump at \(-A\) is also \(-8/3\). The function is smooth away from these points, including through u=0 by differentiating under the radial integral in a neighborhood where both endpoint distances are bounded below. At large |u| the same uniformly dominated expansion giving the \(u^{-2}\) tail can be differentiated, with derivative \(O(|u|^{-3})\). Approaching either jump from one side, the elementary expression has a constant limit, a bounded linear term, and terms of order \(r^2\log r\) and smoother; its ordinary derivative therefore remains locally bounded. The regular derivative is integrable.

Distributional integration by parts for \(k_1\), followed by the Riemann–Lebesgue lemma for its regular derivative, yields
\[
v\int_{\mathbb R}\sin(vu)k_1(u)\,du
= -\frac{16}{3}\cos v+o(1),\qquad v\to+\infty .
\]
The phase sign follows from \(\sin(vu)=-\partial_u\cos(vu)/v\), so each jump contributes its signed size times \(\cos v\). Hence the full normalized amplitude at \(v=|p|A\) is
\[
-\frac{4\pi}{3}\lambda_1\lambda_3\cos v+o(1).
\]
This is a property of the projected source dependence after both cutoff limits; the jumps are in the auxiliary scalar Fourier kernel, not a contact counterterm. The script also checks the oscillatory leading term by direct scalar quadrature for \(v=10,20,40,80,160\).

Run `python -B subject/foundations/defects/check_neumann_two_loop_fourier_scalar.py` to replay the controls.
