# Certified strict negative h³log sign for mode-zero and full moving spare tails

Canonical real fixed scalar 2244343341, ordinary xy/xu and half yu.
This bounds the exact subleading tail coefficients in
ht_mixed_K5_mode0_spare_full_h3_log_matching_20261221.md.
It does not change any fixed-period numerical endpoint, or give a
finite numerical asymptotic remainder. The additive analytic
term is not assigned a spare-height cutoff.

Let \(\mathcal L\) be the renormalized r-face K integral, and
\(\mathcal R\) the renormalized comparable C integral, as previously
defined. We verify
\[
 \mathcal L<.002343+89/120,\quad
 \mathcal R\le32/45-(27/80)\log2 .
\]
With \(D\) the already certified positive nonzero-mode coefficient,
this yields
\[
 \sqrt\pi\,\mathcal C_0<-\frac{6895277}{648000000}<0,\qquad
 \sqrt\pi\,(\mathcal C_0+D)<-\frac{427267117}{810000000000}<0 .
\]
The comparison uses only \(\log2>.69\), \(\sqrt\pi<1.773\),
\(D<.0057041\), and exact rational arithmetic.

## 1. Exact compact one-sided bound for the r-face

Recall \(b=s/r\), \(W(z)=(1+z^2)^{-3/2}\), Lorentz
\(p(w)=2/[\pi(1+w^2)^2]\), \(\int W=2\), and
\(T=b(1+z^2)e^{-d_b}\).
Write the positive terms of the r-face integrand as
\(\int W\int p(T+\sqrt Tj_0)\) before subtracting 4.
Over \(0<b<2\) integrate b db: the constant is exactly 8,
and the finite renormalization on [1,2] is
\((16/15)\log2\). No signed near-tail term is numerically
differenced from a fitted logarithm.

Positive compactification:
\(z=t/\sqrt{1-t^2}\) gives \(Wdz=dt\);
\(w=\omega/\sqrt{1-\omega^2}\) gives
\(p(w)dw=(2/\pi)\sqrt{1-\omega^2}d\omega\).
Use cutoffs \(|t|\le Z,\ |\omega|\le W_*\), and simultaneous
sign symmetry to integrate positive quadrants with
\(2\) times the sum of the two possible w signs.
Evaluate \(e^{-d_b}=2b/(V+\sqrt{((1-b)^2+x^2)((1+b)^2+x^2)})\)
where \(x=bz-w,\ V=1+b^2+x^2\), by bounded directed intervals
with physical clip [0,1]. Use \(0\le j_0(m)\le1-m/8-m^2/64\)
from its signed beta series, evaluated at the lower bound for
m to upper-bound \(j_0\). Product, sqrt and elementary bin bounds
are outward. The exact b bin mass and t width supply two
factors; the positive monotone omega density is bounded above
at each left endpoint. No unchecked transcendental operation
appears in the cell computation.

For z outside the compact cut, the bound
\(b^2(1+z^2)\le2(1+w^2)V\) gives \(T\le4(1+w^2)\).
Thus \(T+\sqrt Tj_0\le6(1+w^2)\), and its normalized
w mean is at most 12. The discarded z mass gives positive
charge \(48(1-Z)\) since \(\int_0^2 b db=2\).
For w outside its cut, the full z term is at most 4
pointwise in w by the exact decreasing-convolution/Cauchy
bound of the r-face proof; bound its two omitted compactified
omega densities by the value at \(W_*\). This gives the charge
\((32/\pi)(1-W_*)\sqrt{1-W_*^2}\).
Possible overlap is upper bounded, not subtracted.

Source ht_mixed_K5_mode0_spare_L_compact_sign_20261221.cpp
SHA e7b8a216e071ee6d133d9cdf5b7c8e6626003b634f976dc64a85240ee0bcbf7b.
Build g++ -O3 -std=c++17 -fno-fast-math, run 128 10 8.
EXIT0, dyadic \(Z=1-2^{-10},W_*=1-2^{-8}\).
Directed positive compact upper 7.2116878483148987,
z charge .046875000000000167, w charge .0035134244971902133.
Subtract exact 8 and add \((16/15)\log2\) using
\(\log2<.694000000000001\); output renormalized compact
upper .0023429394787886125 < .002343. The same source
with args 64 10 8 gives a strictly looser upper.
All compact terms are positive until the exact final constant.
Bounds on pi are the already verifying binary64 endpoints.

## 2. Analytic b≥2 r-face upper with manageable constant

Write \(\lambda=1/b\le1/2\), \(A(x)=1+x^2\), and
\(G_\lambda(x)=2/[A(x)+\lambda^2+
\sqrt{(A(x)+\lambda^2)^2-4\lambda^2}]\).
Then \(T=A(z)G_\lambda(z-\lambda w)\).
Let \(\mathcal A(\lambda)=K(b)/b\); we prove
\[
 \mathcal A(\lambda)\le -\frac{16}{15}\lambda^2
                  +\frac{13}{10}\lambda^3+\frac{11}{15}\lambda^4 .
\]
Hence \(K(b)+16/(15b)\le(13/10)b^{-2}+(11/15)b^{-3}\),
whose integral from 2 to infinity is \(89/120\).

**Shift-only part.** For either physical power \(p=1,1/2\),
replace \(G_\lambda(x)\) provisionally by \(G_0(x)=A(x)^{-1}\)
and j0 by one. Its shifted angular value is the same convolution
\(S(t)\) of \(A^{-1/2}\) and \(A^{-1}\), in opposite orders
for the two physical legs, at \(t=\lambda w\).
Use the Fourier convention with inverse factor \(1/(2\pi)\).
The real even representation is
\(S(t)=\int_0^\infty \cos(kt)\, 2e^{-k}K_0(k)\,dk\)
with \(K_0(k)=\int_0^\infty e^{-k\cosh u}du\).
For verification, the Fourier transform of \(A^{-1}\) is
\(\pi e^{-|k|}\) by the elementary Cauchy contour;
for \(A^{-1/2}\) insert its Gaussian-Laplace integral,
transform the Gaussian, and substitute \(t=(k/2)e^u\)
in \(\int_0^\infty t^{-1}e^{-t-k^2/(4t)}dt\), giving \(2K_0\).
Fubini here is justified by the resultant integrable
positive spectral weight, or by Gaussian cutoffs followed
by convergence. The normalized w Lorentz-square law has
characteristic function \((1+|k|)e^{-|k|}\); differentiate
\(\pi e^{-s|k|}/s\) for the Cauchy denominator \(s^2+w^2\)
at \(s=1\). Since
\(1-(1+x)e^{-x}=\int_0^x t e^{-t}dt\ge x^2/2-x^3/3\),
the deficit relative to S(0)=2 is bounded below by
\(\lambda^2 M_2/2-\lambda^3 M_3/3\) per order.
Moments of the positive spectral weight are
\(M_p=2p!\int_0^\infty(1+\cosh u)^{-p-1}du\);
substitute \(u=2v\) to get \(M_2=8/15,\ M_3=24/35\)
from the elementary sech integrals. The two combined
shift deficits are at least
\((8/15)\lambda^2-(16/35)\lambda^3\).

**Radial plus exact J0 part.** Rationalizing yields
\[
 G_0-G_\lambda\ge (1-\lambda^2)\lambda^2 x^2/A(x)^3,\qquad
 G_0^{1/2}-G_\lambda^{1/2}
      \ge (1-\lambda^2)\lambda^2 x^2/[2A(x)^{5/2}].
\]
For the first, write the difference of the radical and
\(A-\lambda^2\) as \(4\lambda^2 x^2\) divided by their sum,
whose denominator is ≤2A. The final denominator in the
resolvent difference is at most \(2A(A+\lambda^2)\).
For the second divide by \(\sqrt G_0+\sqrt G_\lambda\le2/\sqrt A\).
The additional half correction satisfies
\(1-j_0(m)\ge m/8\), \(m=\lambda^2 G_\lambda^2\).
Use \(G_\lambda\ge1/(A+\lambda^2)\) and Bernoulli to bound
the resulting integrand below by
\(\lambda^2(1-(5/2)\lambda^2)A^{-5/2}/8\) against
the remaining z factor \(A(z)^{-1}\).
All coefficients multiplying the three lower terms are
nonnegative for \(\lambda\le1/2\).

For each of the three lower radial integrals use
\(|\int g(z)(k(z-t)-k(z))dz|\le |t|\|g\|_\infty\|k'\|_1\),
and \(E|w|=2/\pi\); the z factors g here have sup≤1.
Their unshifted lower integrals, including the outside
coefficients 1,1/2,1/8, equal \(4/15,2/15,2/15\)
respectively by beta moments. The variation norms of
\(x^2/A^3,x^2/A^{5/2},A^{-5/2}\) are respectively
\(16/27,\ <4/5,\ 2\): the first two are even unimodal
bumps of heights \(4/27,\ <1/5\) on each half-line.
Hence the cubic coefficient in the combined deficit
lower estimate is bounded in magnitude by
\[
 16/35+(2/\pi)(16/27+2/5+1/4)<13/10 .
\]
Multiplying the radial prefactors loses at most the quartic
coefficient \(4/15+2/15+(5/2)(2/15)=11/15\);
the unused cross terms of this multiplication are positive
lower contributions and may be dropped. The lower
quadratic coefficient is the claimed \(8/15+8/15=16/15\).
This proves the explicit analytic tail upper.

## 3. Comparable finite part upper and final sign

Use the signed angular IBP identity with \(W''\ge-3W\)
from the comparable face. With \(U(z)=(1+z^2)^{-7/2}\)
and \(E=E_a(az-z')\), the derivative term and the negative
larger-site U term together are
\[
 -\tfrac1{36}\int E\,WW''-\int E\,WU
 \le -(8/15-1/12)\int E\,WW
 =-\tfrac9{20}\int E\,WW .
\]
This uses the same even decreasing covariance proof of
\(\int E WU\ge(8/15)\int E WW\). The remaining finite part
at a is \(a^{-1}\int UW'[1/(1+z'^2)-E/a]\), where the prime
on \(W'\) **in this line only** denotes the factor \(W(z')\),
not a derivative. To avoid any notation confusion equivalently
write the product as \(U(z)W(z')\).
Since \(E/a \ge [1+a^2+(az-z')^2]^{-1}\), Jensen in z under
normalized U, whose variance is 1/4, yields the angular
deficit upper
\[
 \int U(z)W(z')
   \left[(1+z'^2)^{-1}-E/a\right]
 \le a^2(5/4)\left(\int U\right)^2
 = (64/45)a^2 .
\]
Thus its a-integrated contribution including \(1/a\)
is ≤32/45.

For the negative term restrict both z,z' to [-1,1].
Their W masses are each \(\sqrt2\), and each conditional
variance is ≤1/3 because W is symmetric decreasing
(compare x² with the uniform probability on [0,1]
via the elementary reversed covariance identity).
Using \(E\ge a/[1+a^2+(az-z')^2]\) then Jensen,
\(\int E\,WW \ge (3/2)a/(1+a^2)\).
Integrating a gives ≥(3/4)log2, proving the stated upper
\(\mathcal R\le32/45-(27/80)\log2\).

Check the final arithmetic using
\(\mathcal L<2232029/3000000\),
\(\mathcal R<34433/72000\) (using \(\log2>.69\)).
In \(\sqrt\pi\,\mathcal C_0\) insert their prefactors
1/18 and 1/24, and subtract
\(4(4\log2-1)/135+8/405\).
The exact upper is the first rational at the top.
The full increment adds \(\sqrt\pi\,D <
(1.773)(.0057041)\), giving the second rational.
For the elementary bound \(\log2>.69\), the first two
positive terms of \(2\operatorname{atanh}(1/3)\) suffice;
the earlier tail-controlled series gives \(\log2<.694\).
This proves both signs without an assumption about
arithmetic independence, an undirected integral estimate,
or a convention-dependent period fit.
