# Second integrated strong-tail coefficient reduces to one signed finite scalar simplex master
For the normalized projected physical wheel,
\[
\int_0^\infty H(a,b)\,da=C\,b^{-2}+C_1\,b^{-5/2}+o(b^{-5/2}).
\]
The previously checked unsigned half-power remainder gives the same \(a\)-dominator after subtracting the leading coefficient. The new step is to identify the subleading pointwise term from each y-half and then integrate over all survivors. The simplex formula below does not assume branchwise positivity.

For e in Q use \(u=(m_x,m_y,m_z)\), \(v=(n_x,n_y,n_z)\), totals \(M,N\) and opposite-spoke indices \(k,l\). Treat the y→0 and y→1 halves by swapping \(u,v\), **keeping k,l fixed**. Write \(\eta=axz/(ax+z)\). In the bright half the true y layer contributes at b exponent \(5/2\) exactly when \(k+M+n_y=9\) and \(m_x+m_z\le4\). Its coefficient after scaling \(y=\eta Y/b\) contains \(B(6-m_y,9/2-m_x-m_z)\). If \(m_x+m_z=5\), the same equation instead describes a b³ bulk row with y exponent \(-1/2\); its order-\(5/2\) coefficient is the *subtracted* marginal layer, given by the same Beta expression with second parameter \(-1/2\). Indeed, for \(i=5-m_y\), \(U=i+1/2\) and \(d\ge0\),
\[
\int_0^\infty y^i\big[(y+d)^{-U}-y^{-U}\big]\,dy
=-2U B(i+1,1/2)\sqrt d
=B(i+1,-1/2)\sqrt d .
\]
Differentiate in d, use the absolutely convergent derivative integral, and integrate back from d=0. Non-marginal b³ bulk y exponents are at least \(+1/2\), hence their correction is \(o(b^{-1/2})\) under b³ scaling. Angular variation is \(O(1/b)\) uniformly. The other half is reflection. Complete dominating beta kernels and the uniform signed remainder control justify the pointwise endpoint extraction and then integrating over a.

More explicitly, for a marginal bulk half use the same shift scaling in the difference between its y weight and its b→∞ limit, keeping the companion factor near y=0. After scaling, the absolute difference of the shifted and unshifted powers is integrable at both ends by the displayed beta identity (before multiplying its sign). The difference from the companion shift is \(O(1/b)\) on the half and does not affect \(5/2\). For y away from zero the lower star is ordinary differentiable in its shift; for the non-marginal leading exponents the derivative against y is integrable since the limiting exponent is at least \(+1/2\). Thus there is no omitted \(5/2\) contribution from finite y, the companion, the physical prefactor, or the angle expansion.

Put \(\alpha=a/(1+a)\), \(X=\alpha x,\ Z=(1-\alpha)z,\ Y=\alpha-X,\ W=1-\alpha-Z\). These coordinates range over the nonnegative simplex \(X+Z+Y+W=1\), with ordinary three-volume (eliminate W). Set \(s=X+Z,\ r=Y+W\). For each eligible endpoint row define the rational coefficient
\[
c_e B(6-m_y,9/2-m_x-m_z)B(6-k,3/2+k)B(6-l,3/2+l).
\]
Multiply it by \(X^{m_z}Z^{m_x}Y^{5-n_x}W^{5-n_z}s^{m_y}r^N\), and sum both endpoint orientations. Call the resulting simplex polynomial P (degrees can be elevated by the simplex sum). Then
\[
 C_1=\frac18\int_{\Delta_3}\frac{\sqrt{XZ}\,P}{s^6 r^{21/2}(Z+W)}\,dX\,dZ\,dY .
\]
To see the last linear divisor, the combination of the one-rate normalization and the a→α Jacobian is \(\alpha(1-\alpha)^{3-k}\,d\alpha\); the y-layer x,z weight has residual \((1-\alpha)^{k-3}\) exactly because \(k+M+n_y=9\). The split rectangle substitution contributes \(1/[\alpha(1-\alpha)]\). Thus the net denominator \(1-\alpha=Z+W\) is **not** optional.

The exact source inventory has 1944 true layer endpoint terms (negative; multiplicities count half rows) and 564 marginal bulk subtractions (positive because the 816 source rows are negative). The elevated P has 486 terms, 246 positive, 240 negative, is divisible by \(s^2 r^8 W\), but not by \(Z+W\): the latter exact residue has 108 terms. The resulting reduced integrand has denominator \(s^4 r^{5/2}(Z+W)\) and a degree-nine divided numerator. Either source family alone is wrong for the total correction. No claimed elementary closed period follows from this reduction.

## First directed sign of the complete next coefficient
The actual signed \(C_1\) is strictly negative, with exact rational enclosure
\[
 -\frac{1757846810703733}{52349518657270209375}
 \;\le\;C_1/\pi\;\le\;
 -\frac{646927421760443}{52349518657270209375}<0.
\]
For the reduced degree-nine numerator \(\widetilde P=P/(s^2r^8)\), expand \(1/(Z+W)=\sum_{n\ge0}(X+Y)^n\) on the simplex interior. Keep six terms, \(n=0,\ldots,5\). For each reduced numerator monomial \(X^i Z^j Y^k W^l\) the separated moment of the remaining measure \(\sqrt{XZ}/(s^4r^{5/2})\) is
\[
 B(i+3/2,j+3/2) B(k+1,l+1) B(i+j-1,k+l-1/2),
\]
a rational multiple of \(\pi\); the same applies after inserting \(X^pY^{n-p}\). The absolute remainder is bounded by replacing coefficients of \(\widetilde P/W\) by their absolute values and inserting \((X+Y)^6\), because \(W/(Z+W)\le1\). All these moments converge (hard asserted in the replay). Divide the signed sum and error by the physical factor 8. The standalone replay regenerates the full source: `ht-contact-H2-wheel-integrated-strong-tail-second-coefficient-simplex-master-2026-12-21-replay.py`.

Consequently the whole reflected tail has
\[
 \int_{\max(a,b)\ge B}H\,da\,db=2C/B+(4/3)C_1 B^{-3/2}+o(B^{-3/2}).
\]
Its overlap contributes only \(O(B^{-2})\). Both leading terms are negative. The next section gives a closed form for \(C_1\); neither expansion proves full-domain negativity.

## Exact closure of the signed second coefficient
The scalar master is elementary after a different radial cut:
\[
 C_1=\pi\left[-\frac{25672414400848}{77435648915625}
               +\frac{822993987584}{1720792198125}\log2\right].
\]
This agrees with the independent directed six-term enclosure. The closed replay `ht-contact-H2-wheel-integrated-strong-tail-second-coefficient-simplex-master-2026-12-21-closed-replay.py` checks the exact two coefficients and compares it with that interval by positive-series rational bounds for \(\log2\), not a floating comparison.

For a monomial \(X^iZ^jY^kW^l\) of the reduced degree-nine polynomial, introduce \(u=X+Z,\ t=Z/u,\ w=W\), and then \(h=u+w,\ \xi=u/h\). The two ordinary Jacobians are \(u\) and \(h\). The original linear divisor becomes \(Z+W=h(\xi t+1-\xi)\). Crucially \(Y=1-h,\ Y+W=1-h\xi\); the \(t,h\) integrations are independent at fixed \(\xi\in[0,1]\). The moment is
\[
\int_0^1 \xi^{i+j-2}(1-\xi)^l
 \left[\int_0^1 \frac{t^{j+1}(1-t)^{i+1}}{\xi t+1-\xi}\frac{dt}{\sqrt{t(1-t)}}\right]
 \left[\int_0^1\frac{h^{i+j+l-2}(1-h)^k}{(1-h\xi)^{5/2}}\,dh\right]d\xi .
\]
Do polynomial division in \(t\) in the first bracket, then use rational multiples of \(\pi\) for ordinary arcsine moments and \(\pi/\sqrt{1-\xi}\) for the Stieltjes kernel. For the second bracket substitute \(v=1-h\xi\); only powers \(v^{m-5/2}\) remain between \(1-\xi\) and 1, so there is no radial logarithm. Finally put \(z=\sqrt{1-\xi}\): the entire integrand divided by \(\pi\) is rational in z. The exact summed rational denominator is a nonzero constant times \((1+z)^7\), with no endpoint poles. Integrating its polynomial and inverse powers over \(0\le z\le1\) gives the two coefficients displayed. This is a calculation of the complete integrated \(b^{-5/2}\) tail coefficient, but not the interior total integral.

Reusable scalar master: the same separation shows that every absolutely convergent monomial integral over \(\Delta_3\) with numerator \(X^{i+1/2}Z^{j+1/2}Y^kW^l\) and denominator \((X+Z)^p (Y+W)^{q+1/2}(Z+W)^m\), for nonnegative integer i,j,k,l and integer p,q,m with \(m\ge1\), lies in \(\pi(\mathbb Q+\mathbb Q\log2)\). Indeed the first bracket is still a polynomial divided by an integer kernel power; expand in the affine kernel and compute the inverse powers by differentiating its standard arcsine Stieltjes transform with respect to the shift before specialization. The h exponent remains an integer and must be nonnegative for absolute convergence in an interior angular patch near h=0. Thus its primitive is again a finite sum of half powers. After the last square-root substitution the only possible finite poles are \(z=0,1,-1\); the first two are removable by absolute integrability of the resulting rational integrand. The pole at -1 yields at most a rational multiple of \(\log2\). This theorem concerns precisely this scalar simplex denominator geometry, not arbitrary wheel slices or multivariate periods.
