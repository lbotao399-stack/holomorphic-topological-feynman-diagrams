# Hexagonal analytic tube and a fully effective uniform log-line zero bound

Put \(G(u,v)=F(e^u,e^v)\) for the complete phase-stripped fixed physical H=2 wheel fibre in reduced Euler units. It is holomorphic on the tube
\[
 |\Im u|<\pi/2,\qquad |\Im v|<\pi/2,\qquad |\Im(u+v)|<\pi/2 .
\]
Indeed the three complex normalized-star precursor coefficients \((ab,a,b)\) have positive real parts, as do \(T=a+b+ab\), \(1+a\), \(1+b\) and \(T+s^2\) for \(s\in[0,1]\). The two stars themselves have positive real parts at each interior real split point. Use the real-positive-centered principal powers and the exact positive angular resolvent representation (before splitting off the elementary angle); it is holomorphic without any internal branch choice. On compact subtubes all of these real parts are bounded below by a common positive multiple of their positive-centered values. The previously exact raw-monomial split margins then supply one integrable dominating function on each compact parameter neighborhood. Thus the hole-free tube result is for the *complete* split fibre; it is not an analytic extrapolation of finite signed boxes.

## Uniform one-dimensional strip growth

For an arbitrary real unit direction \(\nu\), consider the complex log-line \(z=z_0+t\nu\). In the strip \(|\Im t|<1\), the three relevant phases have modulus \(<\sqrt2<\pi/2\). Since \(\cos\sqrt2\ge7/45>1/8\) by the alternating cosine series, every positive-centered star, outer denominator, and positive \(s\)-resolvent stays in real part at least \(1/8\) of its positive value at \(\Re z\). The absolute magnitude of a sum with positive center coefficients is at most the centered magnitude itself. The exact unreduced angular prefactor has exponents \(5,l-k+5,5\ge0\), and its resolvent costs at most \(8^6\). Dividing out the physical common angular denominator costs at most \(8^8\). The two inverse stars cost at most \(8^{11}\). The raw shape monomials retain the same modulus. Thus total relative complex amplification is at most \(8^{25}=2^{75}\), termwise with respect to the positive-centered absolute monomial majorant.

For \(\Lambda=|\Re u|+|\Re v|\), the real-centered bound from the separate effective R-dependent Jensen note uses \(e^{26\Lambda}\) for the angular numerator, \(e^\Lambda\) for its inverse common factor, \(e^{28\Lambda}\) for the outer monomial, \(e^{11\Lambda}\) for the two inverse stars, and at most \(12\cdot 2^{11}\) for each raw unit normalized split integral. Its remaining angular constant is \(3^5 2^{15}\). Consequently, on the full complex log-line strip,
\[
 |G(z_0+t\nu)|\le 2^{120} L \exp\!\left(66(|\Re u|+|\Re v|)\right),
 \qquad L=\sum |\text{compact star-divided source coefficients}|.
\]
The offline exact source audit verifies \(L=549987264<2^{100}\) as well as the split margins; no analytic continuation from quadrature is used.

## A finite integer cap, using no unresolved effective radius

Use the explicit compact localization from the effective joint-small and weak-face packet, which puts every possible zero in the common log square \([-R,R]^2\) with \(R=70000\). If a log-line meets that square, pick its basepoint inside and orient it so one component of its unit direction is at least \(1/\sqrt2\). Put \(t_*=\sqrt2(R+\log 100)<10^5\). The corresponding positive outer rate is at least \(100\), hence the exact all-survivor large-rate theorem gives \(|G(z_0+t_*\nu)|>1/20000\). Every possible zero on that line lies at \(|t|\le2\sqrt2R<2\cdot10^5\).

The function \(g(t)=e^{-t^2}G(z_0+t\nu)\) on the strip is bounded by \(M=2^{120}L\,e^{132R+2501}\), and its anchor value exceeds \(\delta=e^{-t_*^2}/20000\) in magnitude. Indeed \(66\sqrt2|x|<100|x|\) and \(100|x|-x^2\le2500\); the imaginary Gaussian factor costs at most \(e\). The conformal map \(w=\tanh(\pi(t-t_*)/4)\) sends the strip to the disk and the anchor to zero; the real zero interval maps into \(|w|\le r=\tanh X\) with \(X=\pi(2\sqrt2R+t_*)/4<3\cdot10^5\). Jensen gives the number of zeros, even with their multiplicities, at most \(\log(M/\delta)/\log(1/r)\). Here \(\log(M/\delta)<2\cdot10^{10}\), and
\[
 \log(1/r)=\log\!\left[\frac{1+e^{-2X}}{1-e^{-2X}}\right]>2e^{-2X}>2e^{-600000}.
\]
Consequently the number of line zeros is strictly less than \(10^{10}e^{600000}<2^{1000000}\), using \(\log 2>2/3\). This absurdly generous first explicit cap is uniform over all slopes, offsets, and multiplicities; log-lines missing the square have no zeros. It says nothing about actual location or multiplicity and allows curved zero components and positive islands. In particular it is not a complete outer sign theorem.
