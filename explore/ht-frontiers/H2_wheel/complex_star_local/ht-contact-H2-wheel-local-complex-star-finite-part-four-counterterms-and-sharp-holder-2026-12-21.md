# Local finite part at the verified complex wheel star pole: four powers and a sharp normal Hölder threshold

In a transverse complex split chart of the actual uncancelled wheel pole, use \(w=U\), a real coordinate \(t\) along the star-zero ray, and the fixed principal branch \(-\pi<\arg w<\pi\). The signed compact physical density, including a chosen local test and the coordinate Jacobian, is
\[
 w^{-11/2} A(w,\bar w,t)d^2w\,dt .
\]
The preceding exact rational-complex source witness guarantees a chart with smooth nonzero regular factor. This result is a **local finite-part prescription** at fixed branch, not existence of a whole-graph contour continuation.

Suppose that, uniformly on a compact \(t\)-interval, \(A\) is \(C^{3,\alpha}\) in the two real transverse coordinates, with \(\alpha>1/2\). Write its degree-three transverse jet as
\[
 \sum_{m+n\le3} f_{mn}(t)w^m\bar w^n
\]
and its remainder \(R=O(|w|^{3+\alpha})\). The latter is absolutely integrable after multiplication by \(w^{-11/2}d^2w\), because its radial exponent is \(\alpha-3/2>-1\).

## Four counterterm orders and profile independence

Use a radial profile \(\chi(r/(\varepsilon h(\phi,t)))\), where \(\chi=0\) near zero, \(\chi=1\) beyond a finite radius (and bounded), and the possibly anisotropic scale \(h\) is strictly positive and bounded above and below. The cutoff changes only a shrinking neighborhood of the already fixed star point; the branch-cut orientation is held fixed. For \(m+n\le3\), put \(\lambda=m+n-7/2<0\). A direct radial scaling on a fixed local disk \(r<\rho\) gives
\[
 \int_0^\rho r^{\lambda-1}\chi(r/(\varepsilon h))\,dr
 =(\varepsilon h)^\lambda\!\int_0^\infty s^{\lambda-1}\chi(s)\,ds+\frac{\rho^\lambda}{\lambda}
\]
for all sufficiently small \(\varepsilon\), uniformly in \(\phi,t\). The only divergent orders are therefore
\[
 \varepsilon^{-7/2},\quad\varepsilon^{-5/2},\quad
 \varepsilon^{-3/2},\quad\varepsilon^{-1/2}.
\]
Their coefficients are exactly the corresponding local Taylor jets times the angular \(e^{i(m-n-11/2)\phi}\) moment and the profile-dependent Mellin factor \(h^\lambda\int_0^\infty s^{\lambda-1}\chi(s)\,ds\). There is no logarithm for a smooth test jet. Subtract these four power terms. The finite part of the jet is the same for all of these \(\chi,h\), because the second term above is independent of both. For the remainder ordinary dominated convergence applies. Hence this procedure gives a genuine finite part invariant under bounded anisotropic radial rate profiles **with the same germ location and branch**; it does not sanction changing branches or arbitrary deformations of the full split or graph charts.

For a sharp isotropic cutoff, the angular factors are
\[
 \int_{-\pi}^{\pi}e^{i(m-n-11/2)\phi}d\phi
  =\frac{2(-1)^{m-n}}{m-n-11/2}.
\]
The leading constant reproduces \(-8/77\) times the nonzero localized zeroth ray germ.

## Sharpness at the half-Hölder endpoint

At the endpoint \(C^{3,1/2}\), \(A(w,\bar w,t)=|w|^{7/2}\psi(t)\) near the pole, for a smooth compactly supported nonzero ray factor, is a valid transverse test-amplitude model whose entire degree-three jet vanishes. It contributes
\[
 -\frac4{11}\left(\int\psi(t)\,dt\right)\log(1/\varepsilon)+O(1)
\]
under the principal sharp cutoff. Thus the four smooth power counterterms no longer suffice at the exact half-Hölder threshold. For the physical smooth nonzero regular amplitude, multiply by the same radial test and localize the ray so its corresponding zeroth integral is nonzero; the smooth factor's \(O(r)\) part is integrable and the logarithm remains. An endpoint Dini improvement \(R(r,t)=O(r^{7/2}\omega(r))\) with \(\int_0^\rho \omega(r)\,dr/r<\infty\) restores absolute control of the remainder. This is a sharp local regularity statement for the given verified complex split star, not an assertion about regulator independence of a global physical period.

## Smooth nonlinear radial defining functions and a finite-shift counterexample

The fixed-branch finite part also survives replacing \(r\) by a smooth nonlinear defining function \(s=\ell(r,\phi,t)\) on the polar blowup, with \(\ell(0,\phi,t)=0\), and with \(\partial_r\ell(0,\phi,t)\) positive, bounded away from zero and uniformly smooth on the compact angles and ray support. Use \(\chi(s/\varepsilon)\). For a sharp level cutoff the lower endpoint is
\[
 r_\varepsilon=\varepsilon g(\varepsilon,\phi,t),\qquad
 g(0,\phi,t)>0
\]
with \(g\) smooth by the implicit function theorem. The removed radial primitive is \(-\varepsilon^\lambda g(\varepsilon,\phi,t)^\lambda/\lambda\). Its Taylor expansion has only powers \(\lambda+j\), \(j\) a nonnegative integer. Since \(\lambda\) is a half-integer, no constant is created by this smooth change. Expanding up to \(j=3\) suffices for all the degrees here. For a bounded compact-transition profile, the difference from the sharp cutoff is supported at \(s\) comparable to \(\varepsilon\); writing \(r=s\,g(s,\phi,t)\) gives a smooth amplitude times \(s^{\lambda-1}\), with the same integer-step expansion and no constant. The absolutely integrable transverse remainder again converges directly. Thus the fixed-branch local finite part is invariant under these smooth nonlinear radial coordinate changes after subtracting their own four pole coefficients.

The smoothness/scale condition is not cosmetic. Replace a sharp radial threshold \(\varepsilon\) by \(\varepsilon(1+d\varepsilon^{7/2})\) with \(d\ne0\), and subtract the standard four divergent powers in the parameter \(\varepsilon\). The leading cutoff term on a nonzero zeroth ray germ \(c\) is \(-8c\,\varepsilon^{-7/2}/77\) times \(1-(7/2)d\varepsilon^{7/2}+O(\varepsilon^7)\). The fixed-\(\varepsilon\) finite part has shifted by \(4dc/11\), which is nonzero. Higher transverse jets contribute no such constant. If instead the counterterm is defined directly in the actual physical radius \(\varepsilon(1+d\varepsilon^{7/2})\), this shift is removed; the example specifies the convention being compared. It pinpoints how fractional cutoff reparametrizations, unlike smooth ones, can mix a power pole into a constant.
