# Physical DN near-unity sign from ratio \(20/9\), by pairing the adverse primitive

For the two actual competing DN labels and the same ungated compensated source and orientation as [MIXED_EAR_DN_TUNED_MODERATE_RATIO_POSITIVE.md](MIXED_EAR_DN_TUNED_MODERATE_RATIO_POSITIVE.md), the oriented physical folded density is strictly positive whenever \(w=|x_1/x|\ge20/9,\ .99\le\Delta=B/x\le1.01,\ 1/2\le a=-\gamma\le17/25\). In particular this applies at the exact physical tuner. In the new portion \(20/9\le w\le3\), the normalized lower margin is
\[
w^2 x F_{\rm DN}>(8/189)\,(6/1000)\Delta .
\]
For a common integrated tuner on a positive compact old0 band in the same marker-scale bracket, positivity holds when \(|x_1|\ge(20/9)\max x\). Combined with [MIXED_EAR_DN_TUNED_NEAR_UNITY_ENLARGED_NEGATIVE_WINDOW.md](MIXED_EAR_DN_TUNED_NEAR_UNITY_ENLARGED_NEGATIVE_WINDOW.md) this brackets a true sign transition; it does not count zeros and does not cover \(w=1\).

## Physical signed primitive pair

Use the common finite transfer of the corrected earlier moderate theorem, with \(\epsilon=1/w\in[1/3,9/20]\), \(m=1-\theta\), \(x_e=2\lambda R\epsilon\), and \(F=1+a(1/2-\theta)\). Under \(\theta\leftrightarrow1-\theta\), the Gaussian physical variance \(\sigma_{\rm phys}^2=w^2\theta(1-\theta)/(\lambda R)\) is unchanged. The negative primitive can only come from the \(\tau=-\) ray at \(\theta<\epsilon/(1+\epsilon)\), with bad physical mean \(\mu=1-(w+1)\theta>0\). At that θ pair the other three primitive terms are favorable. The reflected \(\tau=-\) mean, taken with its favorable sign, is \(\nu=w-(w+1)\theta=\mu+w-1\); the reflected \(\tau=+\) mean is at least this value, and the unreflected \(\tau=+\) mean is at least \(\mu\).

For any centered symmetric Gaussian fluctuation the averaged primitive for means \(0<\mu\le\nu\) satisfies
\[
\overline h(\nu)/\overline h(\mu)\ge \tanh(\nu/\Delta)/\tanh(\mu/\Delta).
\]
Indeed its symmetrized form at mean \(p\), for a fluctuation with \(\tanh^2\) value \(Z\), is \(\Delta A_p(1-Z)/(1-A_p^2Z)\), \(A_p=\tanh(p/\Delta)\). After division by \(A_p\) this expression is increasing in \(p\), and the averaging preserves it. The last ratio is at least \(\kappa=1+(18/100)/\mu\) for the two reflected terms: \(\tanh((\mu+w-1)/\Delta)-\tanh(\mu/\Delta)\) decreases in \(\mu\ge0\), so its lower is at least \(\tanh((20/9)/(101/100))-\tanh(100/99)>.97-.77=.20\); also \(\tanh(\mu/\Delta)\le\mu/\Delta\) and \(\Delta\ge.99\). The elementary .97/.77 endpoint inequalities follow from the exponential Taylor bounds (e.g. \(e^{440/101}>197/3\) and \(e^{200/99}<177/23\)) with strict slack.

Put \(\mathfrak f=1+a(1/2-\theta)\), \(\mathfrak g=1-a(1/2-\theta)\). Pair by summing, not averaging, the two θ integrands on the lower-half interval. The negative part of the paired net primitive has upper
\[
a\lambda\, \overline h(\mu)\,[A e^{-x_e}-D e^{x_e}]_+,\qquad
A=(1+\epsilon)(\mathfrak f^3-\kappa\mathfrak g^3),\quad
D=(1-\epsilon)(\mathfrak f^3+\kappa\mathfrak g^3).
\]
If \(A-D\le0\), this vanishes. Otherwise \(D_0=A-D=2\epsilon\mathfrak f^3-2\kappa\mathfrak g^3>0\). Using \(e^{2x_e}\ge1+2x_e\) and \((1-v)_+\le e^{-v}\), the bracket is at most \(D_0e^{-x_e(1+2D/D_0)}\le D_0e^{-(5/2)\lambda R}\). In fact for \(\rho=\kappa(\mathfrak g/\mathfrak f)^3\), the coefficient of \(\lambda R\) in the first exponent is \(2(1-\epsilon\rho)/(1-\rho/\epsilon)\), increasing in \(\rho<\epsilon\) and decreasing in \(\epsilon\); \(\rho\ge(33/67)^3,\epsilon\le9/20\) gives a strict lower \(5/2\) by direct rational arithmetic. This reflection argument is not applied to the positive core's derivative term. For the primitive part of the core retain only the separate central band \(\theta\in[9/29,20/29]\), where each ray primitive is favorable. Thus no positive term in an adverse pairing is counted a second time.

## Directed errors and positive core

Use \(\overline h(\mu)/\Delta\le (2/\sqrt\pi)\sqrt{\lambda R}\,[\epsilon-(1+\epsilon)\theta]/\sqrt{\theta(1-\theta)}\); it follows by logistic smoothing of the sign function and the resulting slope bound on its Gaussian convolution. The θ integral of the right-hand angular factor times \(D_0^+\) is at most \(I<.375263\), directed by .56-range, 512-cell upper rectangles after \(q=\sqrt\theta\). In the numerator take \(a=17/25,\epsilon=9/20\) to maximize \(D_0\) and the bad mean; take \(\mu\le1-(29/9)\theta\) for the reflected ratio. The resulting \(D_0^+\) and \([\epsilon-(1+\epsilon)\theta]_+\) are nonincreasing in this θ range, and \(1/\sqrt{1-\theta}\) is increasing. This gives exactly the endpoint guard in the directed replay, with no regularity assumption at the clip.

Use the same \(\mathcal A\) one-sided moment bounds as the previous theorem, now through degree 26. The exact native rational moments give \(\mu_{E,j}>\mu_{P,j}\) for \(1\le j\le13\), and \(\mu_{P,13}<1/200\). When bounding the negative primitive use \(\mathcal A\le1+d_+\). The radial integral keeps \(1+\epsilon^2\ge10/9\) and the new attenuation \((5/2)R\), yielding the same Beta average and Gamma factorial weights as previously but with
\[
J_j=\mathbb E_{R_j\sim{\rm Beta}(1,5+2j)}
 (10/9+(5/2)R_j)^{-(2j+2)},\quad (2\epsilon)^{2j}\le(81/100)^j .
\]
For the terms \(j\ge14\), use \(J_j\le(9/10)^{2j+2}\), \((2j+1)/(5+2j)\le1\), and \(\mu_{+,j}\le77/200\); this is a finite geometric sum. The adverse primitive is bounded by \((2a/\pi)\Delta I S\), where S is the preceding moderate theorem's Beta sum with these updated weights, bounded by .215023 in replay.

For the lower shape error \(d_-\) times the positive ear part use the previous cap \(e^{2\lambda R\epsilon}\Delta(4/\sigma+5\lambda)\). If the positive part is computed after pairing, it is still at most the sum of the original positive parts. The radial rate end powers are bounded by \((1-\epsilon)^{-2}\) and \((1-\epsilon)^{-3}\), and the factored geometric ratio \(2\epsilon(1-R)/(1+\epsilon^2-2\epsilon R)\le360/481\). With \(\mathbb E\sqrt R<1/4\), the Gamma bounds in the previous proof give the two constants 6 and \(18(j+1)\) (using \(\epsilon\le9/20\)). Thus its total is at most \(\Delta/200\) times \(\sum_{j\ge14}[6+18(j+1)](360/481)^{2j}\). The replay gives both adverse contributions strictly less than \((36/1000)\Delta\).

For the positive core use the previous four-bin approximate-identity lower bound for the actual tanh derivative and signed primitive, with the corrected physical \(F=1+a(1/2-\theta)\). Keep \(\epsilon\le9/20\), restrict positive primitive to the central band specified above, and apply the same directed positive-domain integration. The exact lower exceeds \((42/1000)\Delta\) in the core replay. The normalized factors and finite-\(\epsilon\) damping are unchanged. These two strict comparisons imply the claimed margin, and the earlier corrected theorem covers \(w\ge3\).

The two companion standalone Node scripts `_CORE_REPLAY.js` and `_ADVERSE_REPLAY.js` use the same directed scalar arithmetic, exponential tables, checked square roots and native Beta moment fractions as the previously corrected core. They need no input files or packages. All proofs use the original physical finite ratio, not a regulator or altered marker.
