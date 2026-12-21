# Actual equality-value reduction for distant translated physical markers

Use the normalized translated marker and unique tuned source of [the translated-marker theorem](MIXED_EAR_DN_TRANSLATED_ODD_MARKER_TUNER_AND_PURE_EQUALITY_CUSP.md). Let \(S(b)=\mathcal B_1(b)\) be the exact covariance-weighted shape at observation ratio one in [the separated kernel](MIXED_EAR_DN_FINITE_RATIO_SEPARATED_KERNEL.md). Then
\[
\lim_{P\to\infty} P^2 xF_{\rm DN,P}(1)=\frac{35}{1024}\int_0^\infty S(b)\left(\frac1b-\frac43\right)db.
\]
This is about the full equality amplitude, unlike the pure cusp coefficient. The remaining single signed shape integral is not evaluated here.

Change \(L=z/P^2\) in the separated physical kernel at \(w=1\). For fixed interior angular split, write \(d=\theta(1-\theta)\), \(m=1-\theta\), and \(g=\sqrt{z/(\pi d)}e^{-z/d}\). Then \(P\bar H_{z/P^2}(\mu_\pm)\to2g\) because the two derivative bands each have unit mass, whereas \(P\bar h_{z/P^2}(\mu_\pm)\to2\mu_\pm g\) by the exact paired Gaussian threshold integral. The means are \(\mu_+=1\), \(\mu_-=2m-1\). The primitive plus term vanishes identically at equality. For \(P\ge4\) and all these means, the threshold rays after shifting by the mean have absolute coordinate at least \(P-2\), giving the common bound \(C\sqrt{z/d}e^{-z/(4d)}\) for the two scaled convolutions, with extra factor \(|\mu_\pm|\) for the primitive. On writing \(t=b+L\), the derivative factor \(b^4/(b+L)^5\le1/b\), and the primitive factor \(b^4/(b+L)^4\le1\). Since \(S(b)=O(\sqrt b)\) at zero by the pin-deficit law and \(S(b)=O(b^{-3/2})\) at infinity by the exact shape bound, both \(|S|/b\) and \(|S|\) are integrable. The scaled \(z\) bound integrates against \(z^{-1/2}dz\) to \(C\sqrt d\); the source is bounded uniformly since \(a_P\to2\). Hence dominated convergence holds jointly, including the two degenerate angular endpoints.

Set \(J_j=\int_0^1 m^j\sqrt{m(1-m)}dm=\mathrm B(j+3/2,3/2)\). Now \(\int_0^\infty z^{-1/2}g\,dz=\sqrt d/\sqrt\pi\), \(J_4=21\pi/1024\), and \(J_4/J_3=3/4\). Thus the angular derivative factor is \(2(16J_4)/\sqrt\pi\); the primitive factor is \(8(8)(2J_4-J_3)/\sqrt\pi\), which is \(4/3\) times the derivative factor. Combining the outer normalization \(5/(96\sqrt\pi)\) yields \(35/1024\).


## Removing the last Laplace variable

For the active shape let \(Q\sim\mathrm{Beta}(3/2,7/2)\) and its independent fair ray rate be \(r=4Q\) or \(4(1-Q)\). For the exact native mixed \((V,z)\), use its independent fair ray \(v=4V\) or \(4(1-V)\), and set \(u=1/z\), \(s=v+u\), retaining native correlation. The physical Wick multiplier is \(\Phi(b/z)=(1-2bu)e^{-bu}\) before the native average. Therefore the signed integral is exactly
\[
\mathbb E_{\rm mixed}\left[\log s+\frac4{3s}+\frac{2u}{s}-\frac{8u}{3s^2}\right]-\frac{41}{20}.
\]
For the inverse-\(b\) part use Frullani with \(e^{-rb}-e^{-sb}\); its absolute \(b\)-integral is \(|\log s-\log r|\) conditionally. Both log moments are finite: active Beta rates have finite log, mixed \(s\le4+u\) and \(s\ge v\), with strictly positive mixed inverse moments of \(V,1-V\) from the native shape proof and positive moments of \(u\) of order less than \(1/2\) from the exact marginal. The remaining terms use positive inverse powers and \(u\le s\), with \(E[1/s]\le E[1/v]<\infty\). Integration gives \(E(e^{-sb})\mapsto E[1/s]\) and \(bu e^{-sb}\mapsto E[u/s^2]\). The active constants are \(E[\log r]=9/20\) and \(E[1/r]=6/5\), from the half-integer Beta derivatives. This makes the residual equality-value sign a single explicit, log-plus-rational expectation over the true mixed shape, with no radial scan.


## Fixed finite ratio and a positive sequential large-ratio limit

The same joint convergence is valid at each fixed \(w>0\); the only changes are that the means are \(m\pm w(1-m)\), which remain bounded for fixed \(w\), and the shape is \(S_w(b)=\mathcal B_w(b)\). For \(w\ne1\), the explicit radial exponential suffices at infinity; the pin deficit remains \(O(\sqrt b)\) at zero. The primitive scaled angle is \(4[(1-w)\mu_++(1+w)\mu_-]F_\theta^3g=8[m-w^2(1-m)]F_\theta^3g\). Consequently its ratio to the derivative angular factor is \(2(1-w^2/3)\), and
\[
G(w):=\lim_{P\to\infty}P^2xF_{\rm DN,P}(w)
=\frac{35}{1024}\int_0^\infty S_w(b)e^{-(w-1)^2b/w}
\left[\frac1b-\frac2w+\frac{2w}3\right]db .
\]
As \(w\to\infty\), put \(b=\beta/w\). Then \(S_w(\beta/w)\to1-E\Phi(\beta/z)\) by bounded convergence, and the last differential becomes \((1/\beta+2/3-2/w^2)d\beta\). For \(w\ge2\) the radial exponential is bounded by \(e^{-\beta/4}\). At \(\beta\le1\), using the exact pin deficit \(1-E\Phi(\beta/z)=O(\sqrt\beta)\), \(|\Phi|\le1\), and the paired phase rates in \([0,4]\), gives the uniform \(O(\sqrt\beta)\) bound on \(S_w(\beta/w)\); elsewhere an absolute bound 2 suffices. Hence
\[
\lim_{w\to\infty}G(w)=\frac{35}{1024}\int_0^\infty e^{-\beta}
(1-E\Phi(\beta/z))(1/\beta+2/3)d\beta>0.
\]
Strictness holds since \(\Phi(q)<1\) for \(q>0\). Thus for every sufficiently large **fixed** finite \(w\), the actual translated-marker value at its exact tuner is positive for all sufficiently large \(P\) (threshold may depend on \(w\)). This does not interchange the two limits, or assert a sign at \(w=1\).


See the [rigorous positive equality certificate](MIXED_EAR_DN_REMOTE_EQUALITY_VALUE_POSITIVE.md) and the [separate positive slope margin](MIXED_EAR_DN_REMOTE_EQUALITY_CUSP_LINEAR_DRIFT.md) for directed conclusions at equality itself.

## Opposite sequential endpoint: exact positive small-ratio coefficient

For the limiting fixed-ratio response \(G(w)\) above one also has
\[
G(w)=\frac{21}{10240}w^2+O(w^3)\qquad(w\downarrow0).
\]
Put \(b=w\beta\). The exact \(e^{-2b}\) in the shape combines with the radial factor to give \(e^{-(1+w^2)\beta}\), and the paired cosh arguments in the active and mixed laws are \(2w\beta c\), with \(|c|\le1\); the Wick argument is \(w^2\beta/z\). Let \(X\) denote the exact auxiliary pin-marginal variable on \((0,1)\), for which \(E[X]=7/25\) from its polynomial density. The erfcx expansion in the exact pin law gives \(1-E\Phi(w^2\beta/z)=k w\sqrt\beta-3E[X]w^2\beta+O(w^3\beta^{3/2})\). The bound holds for all \(\beta\): for \(w^2\beta\le1\) use Taylor at its square root and \(0<X<1\); for \(w^2\beta\ge1\) use \(|\Phi|\le1\) and the larger power. The covariance excess from the two cosh terms at order \(w^2\) is \(2w^2\beta^2(E_E c^2-E_P c^2)\). The extra mixed product between \(\Phi-1\) and the cosh correction is at most \(C w^3\beta^{5/2}e^{2w\beta}\): \(1-\Phi\ge0\), its expectation is bounded by \(C w\sqrt\beta\), and the cosh correction is bounded uniformly in the actual correlated shape. The Taylor cosh error separately is \(O(w^4\beta^4e^{2w\beta})\). All errors integrate with order \(O(w^3)\) for \(0<w\le1/4\), even after the \(1/\beta\) factor. Replacing \(e^{-w^2\beta}\) by 1 and dropping the \(2w^2/3\) correction in the bracket also change the full expression by \(O(w^3)\).

Now \(E_E c^2=3/10\); the exact mixed replay gives \(E_PV=11/25,\ E_PV^2=93/400\), so \(E_P c^2=17/100\). The order-\(w\) integral vanishes exactly because \(\Gamma(1/2)=2\Gamma(3/2)\). The order-\(w^2\) integral is \(3(7/25)-6(13/100)=3/50\), using elementary Gamma values against \(e^{-\beta}(1/\beta-2)\). Multiplication by \(35/1024\) yields \(21/10240\). Thus every sufficiently small **fixed** positive \(w\) also has positive exact translated-marker response for sufficiently large \(P\). The statement is sequential and does not claim \(w\to0\) at fixed \(P\) can be exchanged with the translated limit, or contradict the negative tuned small-ratio result for centered tanh.


## Fixed translated markers: genuine positive tuned quadratic

The previous coefficient can be obtained directly, without exchanging the limits. Keep the native \(t,R\) law, put \(b_0=t(1-R),L=tR\), and set \(\delta_c=E_Ec^2-E_Pc^2=13/100\). Before peeling the shape phase and after folding the fair active ray, the normalized integrand uses the old shape difference
\[
\mathcal S(w,b_0)=E_E\cosh(2wb_0 c)-E_P[\Phi(w^2b_0/z)\cosh(2wb_0c)].
\]
The remaining radial exponential is \(e^{-t(1+w^2)}\), and the ear factor is the average of \(e^{2\tau wL}[F_\theta^4\bar H_L(m+\tau w\theta)-2at(1-\tau w)F_\theta^3\bar h_L(m+\tau w\theta)]\) over fair \(\tau\) and uniform \(\theta\). The ear factor is even in \(w\), since replacing \(w\) by \(-w\) relabels the fair ray. For each fixed smooth translated marker, its first variation thus vanishes exactly and its error about zero is bounded by \(C_P w^2(1+t)^3 e^{2wL}\) for \(w\ge0\) sufficiently small by two differentiations; \(h,H,H',H''\) are bounded. The shape has the uniform expansion estimated above with \(\beta=b_0\): \(k w\sqrt{b_0}+w^2(-3E[X]b_0+2\delta_c b_0^2)+O(w^3\mathrm{poly}(b_0,\sqrt{b_0})e^{2wb_0})\). Since \(b_0+L=t\), the errors are integrable against the original \(e^{-t}\) for \(w\le1/4\). Consequently the exact directional quadratic coefficient \(Q_P\) at the unique tuner is
\[
Q_P=\frac5{96\sqrt\pi}\int_0^\infty\!\int_0^\infty
\frac{b_0^4 e^{-b_0-L}}{\sqrt L(b_0+L)^5}(-3E[X]b_0+2\delta_c b_0^2)
\int_0^1[F_\theta^4\bar H_L(m)-2a_P(b_0+L)F_\theta^3\bar h_L(m)]d\theta\,dL\,db_0 .
\]
Now take \(P\to\infty\) directly in this coefficient, using the same \(L=z/P^2\) bounds. The additional factor \((-3E[X]b_0+2\delta_c b_0^2)e^{-b_0}\) is integrable against both \(1/b_0\) and \(1\); hence the convergence is joint. The limiting angular ratio of primitive to derivative is exactly 2 at \(a=2\), since \(\mu=m\) in the pin. Thus \(P^2Q_P\to (35/1024)\int e^{-b_0}(-3E[X]b_0+2\delta_c b_0^2)(1/b_0-2)db_0=21/10240>0\). It follows that every sufficiently distant translated marker has **strictly positive actual** response at its exact tuner on a sufficiently small punctured interval \(0<w<w_0(P)\). This differs from the proven negative quadratic for every centered finite tanh scale, and does not need uniformity in \(w_0(P)\).


## Exact elimination of the independent old Beta coordinate in the residual equality moment

In the native shape write \(Y=1-T\sim\mathrm{Beta}(7/2,3/2)\) independent of the remaining four old conductances, \(V=YU\), \(u=YA\), \(A=1/Z>0\), as in [the exact radial master](MIXED_EAR_DN_EQUAL_RATIO_EXACT_RADIAL_MASTER_AND_SIGN_OBSTRUCTION.md). For the first ray, \(s=Y\lambda\), \(\lambda=4U+A\). Its conditional Frullani expectation is explicitly
\[
\log\lambda+\big(46/15-25/12-2\log2\big)+\frac{2A}{\lambda}
+\frac85\left(\frac4{3\lambda}-\frac{8A}{3\lambda^2}\right),
\]
using \(E\log Y=\psi(7/2)-\psi(5)\), \(E(1/Y)=8/5\).
For the second ray, \(s=4+DY\), \(D=A-4U>-4\). At nonzero \(D\) the exact conditional expectation is
\[
E\log(4+DY)+\frac{2A}{D}
+\left(\frac43-\frac{32A}{3D}\right)E(4+DY)^{-1}
+\frac{32A}{3D}E(4+DY)^{-2}.
\]
At \(D=0\) use the original expectation, giving \(\log4+1/3+7A/30\), with \(E Y=7/10\). All three expectations in the displayed nonzero branch are elementary: set \(m=4+D/2,n=D/2\), \(q=n/(m+\sqrt{m^2-n^2})\) and expand the arcsine Fourier series of \(\log(m+n\cos\theta)\), which has constant coefficient \(\log[(m+\sqrt{m^2-n^2})/2]\) and \(j\)-th cosine coefficient \(2(-1)^{j-1}q^j/j\). The Beta-versus-arcsine weight is the degree-four polynomial \((128/5)(1-Y)Y^3\), \(Y=(1+\cos\theta)/2\), so only its first four Fourier modes enter. The reciprocal and reciprocal-square expectations are its first and negative second \(m\) derivatives at fixed \(n\) under the compact positive rate. This exactly removes the independent Beta coordinate with no approximation and with \(U,A\) remaining correlated. The conditional quotient at \(D=0\) is an implementation issue only; no sign enclosure of the remaining outer expectation is claimed.


## Broad remote derivative bands and one universal ratio

The distant-band mechanism does not require a fixed-size translating bump. Let \(\rho\ge0\) be any smooth probability density supported in a fixed compact interval \([c,C]\subset(0,\infty)\), take the even derivative \(H_P(p)=P^{-1}\rho(|p|/P)\), and let \(h_P\) be its bounded odd primitive. Write \(M_j=\int_c^C \rho(s)s^{-j}ds\). The passive kernel from the translated-marker proof yields, uniformly in \(a\in[0,2]\), \(40C_{H_P}(a)=\lambda(a)M_2P^{-2}-\kappa(a)M_3P^{-3}+O(P^{-4})\), with the same source-derivative error. The collar argument therefore proves the exact unique physical tuner \(a_P=2-(30/7)(M_3/M_2)P^{-1}+O(P^{-2})\); no cusp logarithm at equality since \(h_P(1)=0\) for \(Pc>1\). In the proof of the even coefficient, pairing thresholds gives the same elementary rational kernel with \(ps\) replaced by thresholds \(Ps\); multiplying by \(P^2\) and using the compact positive lower edge gives the coefficient \(7M_2/96\). For the quadratic and each fixed finite ratio, replace \(g\) throughout by \(\sqrt{z/(\pi d)}\int\rho(s)e^{-s^2z/d}ds\). Its integral with \(z^{-1/2}\) is \(M_2\sqrt d/\sqrt\pi\), and the earlier bounds still hold with \(c^2/4\) in the radial Gaussian exponent (for \(P>2\max|\mu_\pm|/c\)). Thus the limiting fixed-ratio response is \(M_2G(w)\), and the actual tuned near-zero quadratic satisfies \(P^2Q_P\to21M_2/10240\). In particular the universal limiting ratio of the even equality cusp coefficient to the tuned near-zero quadratic is \(320/9\), independent of the bounded remote band shape. This result covers bands whose absolute widths grow proportionally to their distance, not just translations of a fixed narrow bump.


## Explicit distance onset for fixed-size translating bumps

For the original fixed-size bump family, \(P\ge10^6\) already suffices for \(Q_P>0\), with no assumptions on the bump except the stated probability, support and smoothness. The following intentionally loose estimates provide an analytic certificate.

In the passive kernel proof use \(\mathcal B={\rm B}(1/2,11/2)>1/2\), \(d\le1/4\), \(p\ge4\), \(s\ge p-1\), and \((p-1)^{-4}\le(4/3)^4p^{-4}\). The \(f_0\) remainder after its two terms is at most \(2\nu d^{3/2}/(\mathcal B s^4)\), by the stated \(2/A\) bound. The \(f_1\) remainder after its first term is at most \(\nu d^{3/2}/(\mathcal B s^4)\), since the discarded weight \(1-(1-r)_+^\nu\le\nu r\) on the whole positive ray and \(\int_0^\infty r(1+Ar)^{-5/2}dr=4/(3A^2)\). For the leading \(s^{-2}\) terms use paired Taylor with \(|(s^{-2})''|\le6/(p-1)^4\); for the \(s^{-3}\) term use \(|(s^{-3})'|\le3/(p-1)^4\). Using \(F^4\le16,\ 2aF^3\le32\) and interval length \(2m\le2\), the five error caps, in the order \(f_0\) remainder, \(f_1\) remainder, derivative-pair shift, primitive symmetric shift, subleading derivative shift, are respectively \(231,231,304,304,384\) times \(p^{-4}\). In particular
\[
|K_a(p)-\lambda(a)p^{-2}+\kappa(a)p^{-3}|\le1600 p^{-4}.
\]
Since \(\kappa(a)\le 80/3<27\) and \(\lambda(a)\ge(2-a)/2\) for \(0\le a\le2\), every precise root at \(P-1\ge1600\) obeys \(0<2-a_P\le56/(P-1)\). Existence and uniqueness for this explicit range can also be made direct: at \(a=2\), the leading coefficient vanishes and the kernel is negative since \(\kappa(2)>1\); outside the collar \(2-a<56/(P-1)\) it is positive. Inside the collar \(\lambda'(a)\le-3/8\) identically on \([0,2]\) (differentiate the displayed cubic), \(|\kappa'|\le(10/6)16<27\), and the same 1600 remainder cap holds after one \(a\) derivative, since \(|(F^4)'|\le16\) and \(|(2aF^3)'|\le40\); enlarging the derivative cap to 2000 covers this last factor. For \(P-1\ge1600\), the normalized derivative is strictly negative by these bounds.

For the scaled \(Q_P\) integral first replace the translated convolutions by their limiting forms \(2g\), \(2mg\). The normalized threshold coordinates \(v/P\) lie in \([1-2/P,1+2/P]\); hence their squared values differ from one by at most \(5/P\) and are at least \(1/4\). The bound \(|e^{-(v/P)^2 z/d}-e^{-z/d}|\le(5/P)(z/d)e^{-z/(4d)}\) integrated against \(z^{-1/2}\sqrt{z/(\pi d)}dz\) costs at most \(160\sqrt d/(\sqrt\pi P)\le80/P\) for either scaled convolution, including the two rays and \(|m|\le1\). Write \(W(b)=|-3E[X]b+2\delta_c b^2|\le b+b^2\). The scaled derivative integrand is bounded by \(W(b)e^{-b}/b\) and the primitive by \(W(b)e^{-b}\), apart from their angular factors. The convolution replacements thus cost at most \((16\cdot80\cdot2+32\cdot80\cdot3)/P=10240/P\) before the common outside normalization.

Next replace \(a_P\) by 2, with \(|(F^4)'|\le16\), \(|(2aF^3)'|\le40\), and the scaled limiting convolution mass at most 1. This costs at most \(152\cdot56/(P-1)<9000/P\) for \(P\ge1601\). Finally remove the \(e^{-L}\) and the two radial ratio factors \((1+L/b)^{-5},(1+L/b)^{-4}\). Their combined deficit is bounded by \(\sqrt L(1+3/\sqrt b)\), since \(1-(1+y)^{-j}\le\min(1,jy)\). After \(L=z/P^2\) the ideal scaled convolution \(z^{1/2}\) moment against \(z^{-1/2}dz\) is at most 1 (indeed at most \(d\)). The two \(b\)-integrals with the additional \(1+3/\sqrt b\) are below 20 each by elementary Gamma values. This costs at most \(960/P\) before normalization. In total
\[
\left|P^2Q_P-\frac{21}{10240}\right|<\frac{22000}{30P},
\]
using \(5/(96\sqrt\pi)<1/30\). The displayed conservative distance \(P\ge10^6\) leaves a positive margin exceeding \(10^{-3}\) in \(P^2Q_P\). This does not explicitly quantify the observation-ratio width \(w_0(P)\).


## A conservative uniform punctured observation interval

The quadratic can be converted to an actual sign with explicit width: for every fixed-size remote bump in this note, \(P\ge10^6\) and \(0<w\le10^{-13}\) imply positive actual uniquely tuned response. The small interval is not claimed sharp.

Here are uniform bounds that avoid any derivative norm of the chosen bump. Put \(b=b_0\), \(\alpha=L/d\), and \(W=\sqrt\alpha e^{-\alpha P^2/16}\). For \(0\le w\le1/4\), \(|m+\tau w\theta|\le1\), so every shifted threshold in either support band has absolute value at least \(P-2\ge P/2\). The Gaussian density and its first two mean derivatives then give \(|\bar H|,|\partial_\mu\bar H|,|\partial_\mu^2\bar H|\le 2W,4W,20W\), respectively. Indeed factor the Gaussian as \(e^{-\alpha P^2/16}\) times exponential remnants absorbing the powers in the differentiated Gaussian, and use \(\sqrt\alpha e^{-\alpha P^2/16}\le4/P\), \(\alpha e^{-\alpha P^2/16}\le16/P^2\), both at most one. Pairing primitive thresholds gives \(|\bar h|\le2W\), and \(\partial_\mu\bar h=\bar H\), \(\partial_\mu^2\bar h=\partial_\mu\bar H\). Before its \(e^{2\tau wL}\), the ear and its first two derivatives are thus bounded by \(W\) times \(32+80t,\ 64+144t,\ 320+288t\). With the phase retained, the second derivative is bounded by \(2000(1+t)^3 e^{2wL}W\). The fair-ray ear is even, so its difference from zero costs at most \(1000w^2(1+t)^3 e^{2wL}W\).

The absolute error in the shape after its linear and quadratic terms is bounded by
\[
w^3e^{2wb}(50b^{3/2}+112b^{5/2}+b^4).
\]
For this, the pin deficit at \(x=w\sqrt b\) is \(kx-3E[X]x^2\) with error \(50x^3\) for all \(x\ge0\). On \(0\le x\le1\), the erfcx factor \(e(x)\) satisfies \(e'=2xe-2/\sqrt\pi\), and the bounds \(|e|,|e'|,|e''|,|e'''|\le1,4,10,36\) give third derivative at most 276 for \((1+2x^2)e(x)-2x/\sqrt\pi\). On \(x\ge1\), use \(|\Phi|\le1\) and the displayed polynomial itself. The deficit is also at most \(56x\). The mixed cross term with \(\cosh-1\) is bounded by \(112w^3 b^{5/2}e^{2wb}\) since \(1-\Phi\ge0\); the two cosh Taylor errors cost at most \((4/3)w^4b^4 e^{2wb}\). No independence of Wick and covariance is needed.

To get a portable total bound, the low-order shape is at most \(w(3\sqrt b+3b+4b^2)\). Use \(1-e^{-w^2t}\le w^2t\), the ear bound above, \(t=b+L\), and combine \(e^{-t}e^{2w(b+L)}\le e^{-t/2}\). The pointwise radial factor \(b^4/(b+L)^5\le 1/b\). Leave \(e^{-t/4}\) for integration and absorb \((1+t)^3e^{-t/4}\le2000\). The \(L\) integration against \(W/\sqrt L\) is at most \(16\sqrt d/P^2\le8/P^2\). With \(e^{-b/4}db/b\), the shape error polynomial integrates to less than 7000, and the low-order polynomial less than 90, by elementary Gamma values. The total physical remainder constant is therefore less than
\[
\frac{8\cdot2000}{30}\big(80\cdot7000+(1000+80)\cdot90\big)<10^9.
\]
In particular \(|xF_P(w)-w^2Q_P|\le 10^9w^3/P^2\) at the exact tuner, and the already proved \(Q_P>10^{-3}/P^2\) gives the stated interval. The numerical constants are analytic rational/conservative bounds, not a sampled width certificate.
