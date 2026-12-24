# Reflected physical DN source: universal far coefficient and a negative band

Fix an actual nonnegative even compact smooth derivative marker, with anchored odd primitive, and positive-ray mass \(M=\int_0^\infty H\). For the same physical labels and common orientation use \(F_\theta=1+a(1/2-\theta)\); reflected source means \(a=-b<0\), \(0<b<2\). All scales of the marker are fixed as observation \(w\to\infty\). The physical amplitude has the universal leading far law
\[
\lim_{w\to\infty}w^2xF_H(w)=\frac{5M}{48\pi}\,J(b),
\]
where the dimensionless factor is strictly negative for \(71/125\le b\le3/4\), as certified below. The compact-support proof does not require the support to be near zero, or a special tuner. In particular this is not a formal reflection of the known positive-source large-ratio theorem.

## Derivation of the limit with the true Wick factor

In MIXED_EAR_DN_FINITE_RATIO_SEPARATED_KERNEL.md change shape and ear variables to \(b_{\rm shape}=\beta/w,\ L=u/w^2\) (the symbol \(b\) in this note denotes the reflected source magnitude, not the shape variable). The physical Wick argument is exactly \(\beta/z\). The original bare phase difference tends to zero at each fixed \(\beta\), while the total folded shape tends to
\[
S_\infty(\beta)=1-E_P\Phi(\beta/z)
=E[1-e^{-\beta XT}],
\quad p_X(X)=\tfrac{12}5(1-X)^2(1+X),\
T\sim{\rm BetaPrime}(3/2,1/2)
\]
with independent auxiliary \(X,T\), from the \(k=0\) exact pin law. The attenuation of the ear's negative ray tends to one because \(4wL=4u/w\); the radial damping tends to \(e^{-\beta-u}\).

Write \(d=\theta(1-\theta)\), \(k=\theta/(1-\theta)\). The two derivative branches have the same limiting shell, and the two primitive branches opposite ones. Compact-support dominated convolution gives
\[
wD_w(u/w^2)\to \frac{2M\sqrt u}{\sqrt\pi}\int_0^1 F_\theta^4 d^{-1/2}e^{-uk}\,d\theta,\qquad
\frac1wP_w(u/w^2)\to-2aM\int_0^1 F_\theta^3\operatorname{erf}\sqrt{uk}\,d\theta.
\]
These signs follow from the multipliers \((1-w)\bar h(\mu_+)+(1+w)e^{-4wL}\bar h(\mu_-)\) and the reflection-odd primitive; a change of the actual source sign changes the far comparison. After multiplying the whole amplitude by \(w^2\), its measure apart from the ear \(wD_w-[(\beta+u)/w]P_w\) is
\[
\frac{5}{96\sqrt\pi}\frac{\beta^4}{\sqrt u(\beta+u)^5}\,
\mathcal B_w(\beta/w)\,e^{-(1-1/w)^2(\beta+u)}\,d\beta\,du .
\]
For all \(w\ge2\), bound the smoothed derivative by \(C M\sqrt{u/d}/w\) and the primitive by \(M\). We have \(|\mathcal B_w(\beta/w)|\le C\min(1,\sqrt\beta)\) uniformly, from the exact Wick loss and the bare phase difference \(O(\beta)\) for \(\beta\le1\). The derivative part's absolute majorant then uses \(\beta^4/(\beta+u)^5\le1/\beta\), the factor \(\sqrt u\) cancels, and \(d^{-1/2}\) is angular-integrable. The primitive part uses \(\beta^4/(\beta+u)^4\le1\) and leaves \(u^{-1/2}\). Both carry the fixed \(e^{-(\beta+u)/4}\) damping. This proves absolute domination of the total signed expression, uniformly on the compact source interval.

## Bounded elementary coefficient

Use the positive Laplace representations of the inverse fourth and fifth powers of \(\beta+u\). For \(q=1+r\), the \(\beta\) integral equals \(24 q^{-5}\mathcal D(q^{-1/2})\), with
\[
\mathcal D(y)=\int_0^1p_X(X)\left[1-\frac{1+(69/64)y\sqrt X+(15/32)y^2X+(5/64)y^3X^{3/2}}{(1+y\sqrt X)^6}\right]dX .
\]
Indeed the rational fraction is \(E_T(1+y^2XT)^{-5}\): start with the exact \((1+y\sqrt X)^{-2}\) for power 1 and recur by \(R_{n+1}=R_n+rR_n'/(2n)\) with \(r=y\sqrt X\). These neutral scalar deficits are nonnegative and increasing in \(y\sqrt X\). The \(u\) integration in the derivative branch gives \(1/(q+k)\). For the primitive it gives \(2\arctan\sqrt{k/q}/\sqrt{\pi q}\) before its constant prefactors. Integrate the angular arctangent by parts with \(W(\theta)=\int_\theta^1 F_s^3 ds\), using its derivative \(\sqrt q/[2\sqrt d(q(1-\theta)+\theta)]\); the boundary terms vanish. Now set \(q=y^{-2}\). In the formulas below \(F_\theta=1+b(\theta-1/2)\), \(F_1=1+b/2\), and \(U_\theta=\tfrac14(F_\theta^3+F_\theta^2F_1+F_\theta F_1^2+F_1^3)=W(\theta)/(1-\theta)\). The normalized coefficient is
\[
J(b)=\int_0^1 2y(1-y^2)^3\mathcal D(y)\,dy
  \int_0^1\frac{1-\theta}{1-\theta+y^2\theta}
 \big[(1-y^2)F_\theta^4-4b y^2 U_\theta\big]\frac{d\theta}{\sqrt{\theta(1-\theta)}}.
\]
Every remaining integration is over a compact interval, with no omitted tail. The ratio multiplying the polynomial is bounded by one including the single indeterminate rectangle corner. All interchanges in the derivation can be taken separately for the originally positive derivative and absolute primitive contributions by the preceding domination.

For the directed replay use \(X=z^2\) and bin exact masses of \(\frac{24}5z(1-z^2)^2(1+z^2)\,dz\), bracketed by the rational antiderivative evaluated at bin endpoints with small directed allowance. The physical pin deficit can be written with all positive numerator coefficients, with no subtraction near zero. Increasing dependence on both \(y\) and \(z\) gives the correct product endpoint bounds. On two angular halves substitute \(\theta=t^2/(1+t^2)\) and \(\theta=1/(1+t^2)\), \(0\le t\le1\), with common absolute weight \(2/(1+t^2)\). The angular ratio is respectively \(1/(1+y^2 t^2)\) and \(t^2/(t^2+y^2)\). Subdivide \((y,t)\), putting the indeterminate box ratio in \([0,1]\); use outward elementary interval arithmetic. For the \(b\)-derivative differentiate only the source polynomial, with \(F'= \theta-1/2,\ F_1'=1/2\). The sum of \(y,z\) bin mass errors is covered by the allowance in the checker: the antiderivative uses fixed rational coefficients and fewer than ten binary64 operations on arguments in \([0,1]\), its errors total less than \(10^{-11}\) at the default 2048 bins; each bracket and each interval arithmetic primitive gets a further absolute \(5\cdot10^{-13}\) guard for bounded intermediate values. No unstable near-cancellation is used in the rational deficit. The negative complete upper at \(b=71/125\) and negative derivative upper on the closed contiguous \(b\)-panels in \([71/125,3/4]\) prove the claim throughout that band. Run `node MIXED_EAR_DN_REFLECTED_FAR_COEFFICIENT_REPLAY.js`.


## Application to the actual reflected near-origin equality source

The complete signed threshold-zero equality calculation at the sharper exact source value \(71/125=.568\) has normalized lower \(0.0006519526392>0.00065\). Run `node MIXED_EAR_DN_NEAR_ORIGIN_EQUALITY_SOURCE_LOWER568_REPLAY.js` for the strengthened 1152-pin-bin/1536-angular-bin replay (same native signed Laplace source algorithm as the .56 check, with the denser radial grid). Its active lower is .2698183905, mixed signed upper .2651627433, omitted mixed head cap .0032397552 and combined far tail cap .0007629395. The near shell continuity that transfers all equality-source signs is unchanged. Together with the independent upper at \(3/4\), this proves the actual unique near-origin equality magnitude lies in \((71/125,3/4)\) for sufficiently near-origin smooth markers, not just for a formal threshold-zero test.

Fix a marker in this sufficiently near-origin class and fix the physical reflected source \(a=-a_{\rm eq}\). There is no source retuning along \(w\). The above compact-marker far coefficient is strictly negative, and therefore the actual full amplitude is strictly negative at every sufficiently large \(w\) for this fixed profile. At equality the amplitude vanishes by the even physical source polynomial; the logarithmic term is \((5a/192)h(1)(1+a^2/4)(w-1)\log(1/|w-1|)\) and is strictly negative immediately above equality. Thus reflecting the source does **not** force an additional observation zero from an opposed positive far sign: that proposed far sign is false for this actual reflected equality-source class. No exclusion of extra nonlocal zeros is claimed. The same far coefficient remains negative for any fixed compact positive near/remote mixture at that signed source if one independently arranges an equality load, since the limit depends on total positive-ray mass only.


## Signed-source convention, full reflected phase diagram, and actual finite-width source root

**The far coefficient is not even in the source.** Before specializing \(a=-b\), the exact bracket in the general signed-source integrand is
\[
(1-y^2)F_a(\theta)^4+4a y^2U_a(\theta),\qquad F_a(\theta)=1+a(1/2-\theta).
\]
In particular a nonnegative source \(a\) gives a strictly positive leading coefficient, since both terms are nonnegative and the derivative term is strictly positive in the interior. The physical limiting primitive is \(P_w/w\to-2aM\int F_a^3\operatorname{erf}\sqrt{uk}\), so the minus sign in the physical ear \(D_w-tP_w\) gives this *plus signed \(a\)*. There is no physical reflection sending the far formula to an even polynomial. The public nonnegative-source actual far theorem is untouched; only the equality value was even in the earlier source-root theorem.

For the reflected bracket \(a=-b\), \(J'(b)<-.32\) on the entire formal closure \(0\le b\le2\). The complete interval replay MIXED_EAR_DN_REFLECTED_FAR_SOURCE_ZERO_REPLAY.js uses the identical positive angular/pin bins in the preceding proof and 20 closed source panels, each of length \(1/10\). Run `node MIXED_EAR_DN_REFLECTED_FAR_SOURCE_ZERO_REPLAY.js 320 320 512 slope`; the weakest slope upper is below \(-.32666\). Run the same script without arguments for the finer opposite-sign checks: \(J(281/500)>.0003479\) and \(J(567/1000)<-.00008944\). Both exits are zero. Thus there is a unique simple universal reflected far-source magnitude \(b_\infty\) in \((281/500,567/1000)\); source magnitudes below it have strictly positive far coefficient and those above have strictly negative far coefficient. The zero itself determines the leading coefficient only, not the actual sign as \(w\to\infty\) at exactly \(b=b_\infty\).

The separate [finite-width source theorem](MIXED_EAR_DN_REFLECTED_ACTUAL_FAR_SOURCE.md) proves the actual large-observation threshold and its rate. The separate [first-correction theorem](MIXED_EAR_DN_REFLECTED_FAR_FIRST_CORRECTION.md) locates its side of approach and signs the actual far amplitude at the limiting source.
