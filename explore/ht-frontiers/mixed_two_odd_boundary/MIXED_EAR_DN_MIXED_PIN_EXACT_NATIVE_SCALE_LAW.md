# Exact native mixed pin scale law and positive Wick-loss transform

This concerns the actual native mixed pin measure \(W_\chi(z)dz\,d\chi/M\) of the compensated equal-chord DN labels, with \(z=\tau/(4ce)\), not a synthetic model or a standalone all-ratio amplitude. Its normalized scale law is exactly
\[
z\ \stackrel{\rm law}=\ Z_0/X,\qquad
Z_0\sim\mathrm{BetaPrime}(1/2,1/2),\quad
X\sim(3/5)\mathrm{Beta}(1,4)+(2/5)\mathrm{Beta}(2,3),
\]
with independence in this representation. In particular \(X\) has density \((12/5)(1-u)^2(1+u)\) on \((0,1)\).

Use the earlier native four-Beta formula for \(\mathcal I_0(s)=\int W z^s\). Writing \(A=1/2-s\), its four \(i,l,h\) terms simplify by the gamma duplication formula as follows: after common factors, the term coefficients are \((A+1)/2,\ A,\ (A+1)/2,\ 1/2+s\), respectively for \((0,0,0),(1,0,0),(1,0,1),(1,1,0)\). Their sum is \(5/2-s\). Retaining the common factor gives
\[
\mathcal I_0(s)=\frac{\sqrt2}{8}(5/2-s)
 \frac{\Gamma(1/2+s)\Gamma(1/2-s)\Gamma(1-s)}{\Gamma(5-s)} .
\]
In particular \(\mathcal I_0(0)=M=5\pi/(192\sqrt2)\). Thus on the absolutely convergent strip \(|\Re s|<1/2\) the exact normalized Mellin transform is
\[
\frac{\mathcal I_0(s)}M =
\frac{1}{\cos(\pi s)}
\frac{24(1-2s/5)}{(1-s)(2-s)(3-s)(4-s)} .
\]
The first factor is \(\mathbb E Z_0^s\). The second is \(\mathbb E X^{-s}\): start from the Beta(1,4) density \(f=4(1-u)^3\) and apply \(f\mapsto f-\frac25(uf)'\) under the Mellin integral. This gives the stated positive mixture density and its mass 1. Mellin uniqueness follows simply by characteristic-function uniqueness for the real log coordinate on the imaginary axis.

In particular the scale density is
\[
p_z(z)=\frac{1}{\pi\sqrt z}\mathbb E_X\frac{\sqrt X}{1+zX}.
\]
Its small-\(z\) expansion matches \(m_0/M\) since \(\mathbb E\sqrt X=256/525\). Continuing the exact Mellin expression to \(s=-1\) also gives the prescribed finite part \(J/M=-7/25\), with the same subtract-at-zero convention as the archived Beta proof.

For \(b\ge0\), with \(\Phi(u)=(1-2u)e^{-u}\) and native pin loss \(L(b)=\int W[1-\Phi(b/z)]\), a further positive simplification is
\[
L(b)/M = \mathbb E_{X,Z_1}[1-e^{-bX Z_1}],\qquad Z_1\sim\mathrm{BetaPrime}(3/2,1/2).
\]
Indeed \(1/Z_0\) is equidistributed with \(Z_0\), and integration by parts in its density gives
\[
\int_0^\infty \frac{(1-2u q)e^{-uq}}{\pi\sqrt q(1+q)}\,dq
=\frac2\pi \int_0^\infty\frac{\sqrt q}{(1+q)^2} e^{-u q}\,dq .
\]
The boundary terms vanish even at \(u=0\). Thus a signed Wick factor averaged in the actual old native shape is a positive Laplace transform; \(L\) is strictly increasing and concave after normalization. Equivalently its complement is the beta average of \((1+2bX)e^{bX}\mathrm{erfc}\sqrt{bX}-2\sqrt{bX/\pi}\). This is a marginal scale law; it does not assert independence of the covariance mark \(V=P/\tau\) and \(z\) in the actual native joint law.
