# Explicit finite observation-width collars from the native equality finite part

Fix the original reflected source a=−1, compensated DN Gaussian, \(s=|w-1|\), \(\sigma=\operatorname{sgn}(w-1)\), and normalized \(\mathcal A=(96\sqrt\pi/5)xF_H\). The already audited \(C_\sigma\) and \(k=cH_1K_0\) are unchanged. The following analytic estimate is uniform on \(0<s\le1/10\):
\[
\left|\mathcal A'(1+\sigma s)+2k\log(1/s)-C_\sigma\right|
\le 500000\,s(1+\log(1/s)).
\]
This gives explicit actual slope \( \mathcal A'<0\) and log-subtracted slope \( \mathcal A'+2k\log(1/s)>0\) on \(0<s\le3\cdot10^{-8}\) on each side. It also gives actual response \(\mathcal A(w)<0\) throughout \(|w-1|\le3\cdot10^{-5}\) using the independent equality value guard. These are local collars, not a uniqueness proof or sign around w=.9. All bounds below are deliberately conservative and analytic.

## Pointwise ingredients on .9≤w≤1.1

Use the exact subtracted residual \(g_w=f_w-\mathbf1_{b\ge1}f_w^{\rm principal}\) from MIXED_EAR_DN_GAUSSIAN_J_FINITE_CONSTANTS_AND_CUBE_ROOT_RATE.md. Write \(v=b/w\), \(W=e^{-s²L}\), \(K_P=(1+wL/b)^{-4}\) and \(K_D=v^{-1}(1+wL/b)^{-5}\). Let \(E(w,b)\) denote the actual ear after subtracting the plateau and the unsmoothed signed plus part, and \(R_w=\mathcal B_w-cb^{-3/2}\). Below primes are fixed-native-b derivatives. Use \(|W'|\le\sqrt L,\ |W''|\le4L\), and \(|(\delta W)'|\le1,\ |(\delta W)''|\le5\sqrt L\) where \(\delta=w-1\); these follow directly from \(t e^{-t^2}\le.43\), \(t^3e^{-t^2}\le.42\), \(|1-2t^2|e^{-t^2}\le1\). The rational kernels obey derivative ratio bounds \((5,25)\) for \(K_P\) and \((7,50)\) for \(K_D\). For \(K_P-1\) the value/derivative/second derivative are bounded by \(5L/b,4L/b,23L/b\), using \(t(1+t)^{-6}\le1\).

For b≥1 the following bounds hold:
\[
|R_w|,|R'_w|,|R''_w|\le (5,4,30)b^{-9/4},\quad
|U|,|U'|,|U''|\le(33,210\sqrt b,1800b),
\]
\[
|E|\le29 b^{-1/2}+12s,\qquad |E'|\le185,\qquad |E''|\le1405\sqrt b .
\]
For 0<b<1, use \((|\mathcal B|,|\mathcal B'|,|\mathcal B''|)\le(2,1,7)\) and \((|U|,|U'|,|U''|)\le(33,210,1800)b^{-1/2}\).

For transparency, the constants can be reproduced from the following positive moment budgets, without a Gaussian sign assumption.

* Actual shape: retain the fixed fair rates. The improved mixed envelope \(3b^{-9/4}+1.2b^{-5/2}\) is in MIXED_EAR_DN_GAUSSIAN_RENORMALIZED_J_SECOND_TAIL.md; the active error is <.425 b^−5/2. Width derivatives bring only \(z\Phi'(z)/w\) and \(z²\Phi''(z)/w²\), with sup bounds .61 and \(5(4/e²)+2(27/e³)<5.45\) before the w factors. Thus the displayed width derivatives preserve the same mixed rate law; for b<1 use the probability bound instead of its rate tail.
* Gaussian derivative ear: angular \(F^4\le6\). The value/first/second divided by \(\sqrt L\) are bounded by \((6,12,30)L^{-1/2}\) before \(W,K_D\), using \(|H|,|H'|\le1, |H''|\le2\) and true damped minus phase. Then relative kernel factors give Dflat \( \le6 v^{-1/2}\), derivative \(\le54 v^{-1/2}+1.5\), second derivative \(\le498 v^{-1/2}+27+4\sqrt v\). Here \(\int K_D L^{-1/2}dL<v^{-1/2}\), \(\int K_D dL=1/4\), \(\int K_D L^{1/2}dL<.13\sqrt v\).
* Minus primitive: before \(W,K_P\), use bounds \((12,28,88)e^{-1.8L}L^{-1/2}\). To obtain these keep half of \(e^{-4wL}\); the first two phase derivative factors with the other half are bounded by 1 and 3, and \((1+w)\le3\), \(F^3\le4\), \(|h|,|h'|,|h''|\le1\). Integrate using \(\int L^{-1/2} e^{-1.8L}<1.4\), \(\int e^{-1.8L}<.56\), and the moments with powers 1/2,1,3/2 bounded by .4,.31,.31. Whole minus value, derivative, second derivative are <18,131,1100. For its difference from plateau use \(K_P-1\) and its differentiated L/b bounds above; corresponding budgets are \(22/b,100/b,600/b\). E.g. second derivative expense is bounded by \((5·88+8·28+23·12)(.4)+2(5·28+4·12)(.31)+4·5·12(.31)<600\), divided by b.
* Original signed plus: keep its factor \(-\delta W\). The value costs ≤\(4\sqrt\pi<8\); derivative ≤\(7\sqrt v\); second derivative ≤\(20 v/3+62.4\sqrt v\) by the bounds on \((\delta W)'\), \((\delta W)''\) and the \(K_P\) moments. For the \(\mu_+\)-smoothing difference use \(\eta(L)=\min(1,1/(8L))\) and \(1-\sqrt{L/(L+d)}\le\eta\). Its value, first, second mean derivative are bounded by \(2\eta,3\eta,5\eta\). This uses \(|\mu_+|\le1.1\), bounded Gaussian first two derivatives, and the original smoothed h with no change of variance. Since \(\int L^{-1/2}\eta<1.5\), \(\int K_P\eta \le\int K_P L^{-1/2}<\sqrt v\), the plus smoothing value, first and second derivative cost \(12s,20,250\sqrt b\) for b≥1. Summing the exact components gives the E budgets.

## Integrated log-Lipschitz bound (controlled instead of a guessed onset)

Set \(a_b=w^{-1}e^{-\alpha b}\), \(\alpha=\delta²/w\), \(q=e^{-.9s²b}\). Its zeroth/first/second derivative bounds are respectively \(2q,(2+4sb)q,(3+8sb+4b+11s²b²)q\) by \(|\alpha'|\le3s,|\alpha''|<3\). For b≥1 the exact remaining density is \(a_b[R_wU+cb^{-3/2}E]\).
* The integral of the second derivative of the first piece is below \(170000\) uniformly. For example \(qsb\le\sqrt b\), \(qs²b²\le b\), and the three product-rule groups are bounded by \((4290+14184+23340)b^{-5/4}\) with previous constants.
* For the second piece \(c<.5\), the E'' term costs \(1405 I\) with \(I=\int_1^\infty q\,db/b\). The cross term costs below 2130 by \(\int b^{-3/2}\le2\) and \(s\int b^{-1/2}q\le\sqrt{\pi/.9}<1.87\). In the E term expand \(29b^{-1/2}+12s\): the first part costs <\(221+70I\) from \(s²\int q\le1/.9\), while the second costs <130 from \(s^3\int b^{1/2}q=\Gamma(3/2)/.9^{3/2}<1.04\). Thus the whole E piece is \(<2500+1475I\) and \(I\le2\log(1/s)+2\) by splitting at \(s^{-2}\).
* For b<1 there is no subtraction density. Direct product bounds give \(|g''|<11300 b^{-1/2}\), hence <22600 integrated.

Consequently \(\int|\partial_w^2g_w|\le250000+4000\log(1/s)\) on the punctured collar. The equality derivative of g is the already justified J by uniform first-derivative residual tails; continuity plus integration of this absolutely integrable second derivative in w implies
\[
\left|\int\partial_wg_w\,db-J\right|\le s[254000+4000\log(1/s)].
\]
Legitimacy of differentiation at each nonzero s follows by exponential damping, and the endpoint statement uses dominated first-derivative convergence, not \(g''\) at equality.

Restore the two exact principal derivatives. For Q1, \(|Q_1-2|\le 2\sqrt\pi\rho,\ |Q_{1,\rho}+2\sqrt\pi|\le4\rho\), \(\rho=s/\sqrt w\), \(|\rho'|\le1.2,\ |\rho'-\sigma|<1.2s\). The coefficient \(cU_0^-(w)/w\) and its first two derivatives are bounded by 11,90,900 by the same plateau moment bounds. Product differentiation shows its local slope correction after the constant is <3000s. For Q2, with \(\gamma+m<1\), the exact scalar bounds in the uniform tail subtraction note give \(|Q_2|\le4s(1+\log(1/s))\) and \(|Q_2'-\sigma K_0[-2\log(1/s)-\gamma-m-2]|\le10s(1+\log(1/s))\); here \(|\log \rho-\log s|\le .6s\), \(|\rho'-\sigma|<1.2s\) and the differentiated scalar remainder is ≤4ρ². The coefficient \(cH_+(w)/w\) and first derivative are ≤.7 and 1.6, as \(\int F^3=5/4\). Its scalar correction after the constant is <\(25s(1+\log(1/s))\). These errors are jointly within the displayed \(500000 s(1+\log(1/s))\).

## Consequences and scope

For \(s\le3\cdot10^{-8}\), monotonicity of \(s(1+\log(1/s))\) and \(\log(1/(3\cdot10^{-8}))<18\) bound the error by .285. Use \(C_- >.326,\ C_+>1.687\) for the log-subtracted signs; for the unremoved slopes use \(C_\sigma<2.579\), \(2k>.818\), and \(\log(1/s)>17\). These signs are for actual finite widths on both sides, but are not a practical derivative-sign claim on the whole previous root bracket.

After integrating the slope error, the value remainder is at most \(250000s²(\log(1/s)+3/2)\) in the expansion \(\mathcal A(1+\sigma s)-\mathcal A(1)=\sigma[-2ks\log(1/s)+(C_\sigma-2k)s]+\text{remainder}\). At \(s\le3\cdot10^{-5}\) use log at the endpoint <11 and monotonicity of both weighted log terms: variation is strictly below
\[
.828(3\cdot10^{-5})(11)+3.407(3\cdot10^{-5})
+250000(3\cdot10^{-5})^2(11+1.5)<.003188.
\]
The independent verified equality value guard \(\mathcal A(1)<-.003396\) (MIXED_EAR_DN_GAUSSIAN_BOUNDED_ROOT_SIGNS.md eqone) then proves strict negativity on this larger equality collar; it excludes observation roots there only, without counting roots outside.

## Sharper separated error constants and stronger explicit collars

There is no need to merge the constant and logarithmic budgets. Retain the same proof with exact addition: integrated \(g''\) is bounded by \(167256+22600+5450+2950\log(1/s)=195306+2950\log(1/s)\). Integration in w increases the constant by 2950, and restoring the scalar principal contributions costs at most \(3000s+25s(1+\log(1/s))\). Therefore the strengthened explicit inequality is
\[
|\mathcal A'(1+\sigma s)+2k\log(1/s)-C_\sigma|\le s[205000+3500\log(1/s)].
\]
On \(0<s\le1.2\cdot10^{-6}\) the right side is <.3048, using \(\log(1/(1.2\cdot10^{-6}))<14\) and monotonicity. Hence the *actual* log-subtracted derivative is positive and the actual unremoved derivative negative throughout both explicit collars \(0<s\le1.2\cdot10^{-6}\), since the latter logarithm exceeds 13.

The integrated value remainder is bounded by
\[
s^2[102500+1750(\log(1/s)+1/2)].
\]
Use \(|C_\sigma-2k|<1.761\) directly from the audited C and k intervals (instead of summing unrelated positive magnitudes). For \(s\le1.3\cdot10^{-4}\), the logarithm at the endpoint is <9 and all powered log bounds increase to this endpoint, so the full value variation is less than
\[
.828(1.3\cdot10^{-4})(9)+1.761(1.3\cdot10^{-4})
+(1.3\cdot10^{-4})^2[102500+1750(9+1/2)]<.003211.
\]
Thus the equality value guard \(\mathcal A(1)<-.003396\) actually excludes all roots on \(|w-1|\le1.3\cdot10^{-4}\). These replace the looser numerical collars above; they do not certify monotonicity outside the indicated derivative collar or count any roots.

## Distinct one-sided numerical thresholds

Do not require the error to be smaller than the finite constant when proving the unremoved derivative is negative: the diverging negative logarithm supplies additional margin. The same sharpened inequality gives \(\mathcal A'<0\) on the **left** for \(0<s\le2.9\cdot10^{-5}\) (endpoint \(\log(1/s)\in(10.4,10.5)\), so upper \(1.218-.818(10.4)+(2.9\cdot10^{-5})(205000+3500(10.5))<0\)). On the **right** it gives \(\mathcal A'<0\) for \(0<s\le2.4\cdot10^{-5}\) (endpoint log in (10.6,10.7), use \(C_+<2.579\)). These endpoint comparisons extend inwards since the logarithmic negative magnitude increases while \(s[205000+3500\log(1/s)]\) decreases. For positive log-subtracted derivative, the prior left radius \(1.2\cdot10^{-6}\) remains valid, while on the right \(C_+>1.687\) gives radius \(6\cdot10^{-6}\) (endpoint log<13, error <1.503).

The value-negative radius \(1.3\cdot10^{-4}\) remains larger than these derivative radii. Consequently the independent positive lower endpoint \(\mathcal A(.900003)>0\) from MIXED_EAR_DN_GAUSSIAN_MINUS_ONE_LOWER_ENDPOINT_COLLAR.md and continuity now give at least one fixed-a=−1 root in \((.900003,.99987)\), with no roots in the equality neighborhood \([.99987,1.00013]\). This does not count roots in the open bracket and does not use endpoint monotonicity to claim uniqueness.

The optional adjacent MIXED_EAR_DN_GAUSSIAN_J_EXPLICIT_LOG_LIPSCHITZ_COLLAR_ARITHMETIC_REPLAY.js checks all four final slope radii and the value collar with rational atanh log brackets. Single nice 19 run returned “four slope guards and value collar PASS 0.003203764041”, the last value a truncated display of the verified variation upper, not an observation amplitude.
Independent cold replay checked all four endpoint arithmetic guards, the value collar, and the actual same-source physical observations at w=.9 (strict positive lower .0370823) and w=1 (strict negative upper −.0033968). The lower witness is the reflected-minus-one observation replay, not the w=1 tuned-source check.
